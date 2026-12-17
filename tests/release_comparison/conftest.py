import gzip
import os

import pytest

DATA_SUFFIXES = {
    'current': 'vcf.gz',
    'merged': 'vcf.gz',
    'deprecated': 'txt.gz',
    'merged_deprecated': 'txt.gz',
}


def write_file(path, content=''):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if path.endswith('.gz'):
        with gzip.open(path, 'wt') as f:
            f.write(content)
    else:
        with open(path, 'w') as f:
            f.write(content)


def add_assembly(release_folder, species, taxonomy, assembly, counts, readme_links=True, assembly_name=None):
    """Create a published assembly folder with data files, README counts and links, like the publish script."""
    folder = os.path.join(release_folder, 'by_species', species, assembly)
    readme_lines = ['# Unique RS ID counts']
    for category, suffix in DATA_SUFFIXES.items():
        filename = f'{taxonomy}_{assembly}_{category}_ids.{suffix}'
        count = counts.get(category, 0)
        # header only when the count is 0
        write_file(os.path.join(folder, filename), '#header\n' + ''.join(f'rs{i}\n' for i in range(count)))
        if suffix == 'vcf.gz':
            write_file(os.path.join(folder, filename + '.csi'), 'index')
        readme_lines.append(f'{filename}\t{count}')
    write_file(os.path.join(folder, 'README_rs_ids_counts.txt'), '\n'.join(readme_lines) + '\n')
    write_file(os.path.join(folder, 'md5checksums.txt'), 'md5')
    if readme_links:
        for readme in ('README_release_general_info.txt', 'README_release_known_issues.txt'):
            os.symlink(os.path.join('..', '..', '..', readme), os.path.join(folder, readme))
    by_assembly = os.path.join(release_folder, 'by_assembly', assembly)
    os.makedirs(by_assembly, exist_ok=True)
    os.symlink(os.path.join('..', '..', 'by_species', species, assembly), os.path.join(by_assembly, species))
    if assembly_name:
        os.symlink(assembly, os.path.join(release_folder, 'by_species', species, assembly_name))


def add_unmapped(release_folder, species, count):
    folder = os.path.join(release_folder, 'by_species', species)
    filename = f'{species}_unmapped_ids.txt.gz'
    write_file(os.path.join(folder, filename), ''.join(f'rs{i}\n' for i in range(count)))
    write_file(os.path.join(folder, 'md5checksums.txt'), 'md5')
    write_file(os.path.join(folder, 'README_unmapped_rs_ids_count.txt'), f'# Unique RS ID counts\n{filename}\t{count}\n')


@pytest.fixture
def ftp_base(tmp_path):
    """
    Two releases:
      homo_sapiens: present in both, merged count decreases, README links missing in 10
                    (merged_deprecated files, as in older releases, decrease but are ignored)
      pisum_sativum: empty files in release 9, skipped (not republished) in release 10
      bos_indicus_x_bos_taurus: unmapped only, missing from release 10
      zea_mays: new in release 10
    """
    base = str(tmp_path / 'ftp')
    r9 = os.path.join(base, 'release_9')
    r10 = os.path.join(base, 'release_10')
    for release in (r9, r10):
        for readme in ('README_release_general_info.txt', 'README_release_known_issues.txt'):
            write_file(os.path.join(release, readme), 'readme')
    add_assembly(r9, 'homo_sapiens', 9606, 'GCA_000001405.15',
                 {'current': 100, 'merged': 10, 'deprecated': 5, 'merged_deprecated': 2}, assembly_name='GRCh38.p14')
    add_unmapped(r9, 'homo_sapiens', 7)
    add_assembly(r9, 'pisum_sativum', 3888, 'GCA_900700895.2', {}, assembly_name='Pisum_sativum_v1a')
    add_unmapped(r9, 'bos_indicus_x_bos_taurus', 4)

    add_assembly(r10, 'homo_sapiens', 9606, 'GCA_000001405.15',
                 {'current': 120, 'merged': 8, 'deprecated': 5, 'merged_deprecated': 1}, readme_links=False,
                 assembly_name='GRCh38.p14')
    add_unmapped(r10, 'homo_sapiens', 9)
    add_assembly(r10, 'zea_mays', 4577, 'GCA_902167145.1', {'current': 50})
    return base
