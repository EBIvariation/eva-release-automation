"""Read what has been published in a release folder on the FTP: the list of paths and the declared RS counts."""
import glob
import os
import re

from publish_release_to_ftp.publish_release_files_to_ftp import by_species_folder_name
from release_comparison.compare import all_categories

assembly_readme_file = 'README_rs_ids_counts.txt'
unmapped_readme_file = 'README_unmapped_rs_ids_count.txt'
unmapped_assembly = 'Unmapped'
# ex: 9606_GCA_000001405.15_current_ids.vcf.gz
release_file_pattern = re.compile(r'^(\d+)_(GC[AF]_\d+\.\d+)_(.+?)_ids\.')
# ex: homo_sapiens_unmapped_ids.txt.gz
unmapped_file_pattern = re.compile(r'^(.+)_unmapped_ids\.')


def list_release_paths(release_folder):
    """
    Return the set of paths, relative to release_folder, of all files and symlinks (including symlinks to folders,
    which are not followed).
    """
    paths = set()
    for root, dirs, files in os.walk(release_folder, followlinks=False):
        rel_root = os.path.relpath(root, release_folder)
        for name in files + [d for d in dirs if os.path.islink(os.path.join(root, d))]:
            paths.add(os.path.normpath(os.path.join(rel_root, name)))
    return paths


def _read_count_lines(readme_path):
    with open(readme_path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            sp_line = line.rstrip('\n').split('\t')
            if len(sp_line) >= 2 and sp_line[1].strip().isdigit():
                yield sp_line[0].strip(), int(sp_line[1])


def parse_rs_counts_readme(readme_path):
    """
    Parse an assembly level README_rs_ids_counts.txt.
    Returns (taxonomy, assembly, {category: count}); taxonomy and assembly are None if no line could be parsed.
    Only the categories in all_categories are kept (older releases also have merged_deprecated).
    """
    taxonomy = assembly = None
    counts = {}
    for filename, count in _read_count_lines(readme_path):
        match = release_file_pattern.match(filename)
        if match:
            taxonomy, assembly, category = int(match.group(1)), match.group(2), match.group(3)
            if category not in all_categories:
                continue
            counts[category] = counts.get(category, 0) + count
    return taxonomy, assembly, counts


def parse_unmapped_readme(readme_path):
    """Parse a species level README_unmapped_rs_ids_count.txt. Returns the total unmapped count."""
    return sum(count for filename, count in _read_count_lines(readme_path) if unmapped_file_pattern.match(filename))


def get_readme_counts(release_folder):
    """
    Collect the counts declared in the README files of a release.
    Returns
      counts: {(taxonomy, assembly): {category: count}} where unmapped counts use the assembly 'Unmapped'
      species_folders: {(taxonomy, assembly): species_folder}
    The taxonomy of the unmapped counts is taken from the other assemblies of the same species folder, or is None
    when the species only has unmapped data.
    """
    counts = {}
    species_folders = {}
    species_root = os.path.join(release_folder, by_species_folder_name)
    for species_dir in sorted(glob.glob(os.path.join(species_root, '*'))):
        if not os.path.isdir(species_dir) or os.path.islink(species_dir):
            continue
        species_folder = os.path.basename(species_dir)
        species_taxonomies = set()
        for assembly_dir in sorted(glob.glob(os.path.join(species_dir, 'GC[AF]_*'))):
            readme = os.path.join(assembly_dir, assembly_readme_file)
            if os.path.islink(assembly_dir) or not os.path.isfile(readme):
                continue
            taxonomy, assembly, assembly_counts = parse_rs_counts_readme(readme)
            if taxonomy is None:
                continue
            species_taxonomies.add(taxonomy)
            counts[(taxonomy, assembly)] = assembly_counts
            species_folders[(taxonomy, assembly)] = species_folder
        unmapped_readme = os.path.join(species_dir, unmapped_readme_file)
        if os.path.isfile(unmapped_readme):
            taxonomy = species_taxonomies.pop() if len(species_taxonomies) == 1 else None
            key = (taxonomy, unmapped_assembly) if taxonomy is not None else (species_folder, unmapped_assembly)
            counts[key] = {'unmapped': parse_unmapped_readme(unmapped_readme)}
            species_folders[key] = species_folder
    return counts, species_folders
