"""Comparison logic between two releases. Functions take plain dicts/sets and return rows, so they can be tested
without the FTP or the database."""
import glob
import os
import re
from collections import defaultdict

from publish_release_to_ftp.publish_release_files_to_ftp import by_assembly_folder_name, by_species_folder_name, \
    file_has_data, release_text_file_categories, release_vcf_file_categories

EXPECTED = 'EXPECTED'
MISSING = 'MISSING'

NEW = 'NEW'
REMOVED = 'REMOVED'
INCREASE = 'INCREASE'
DECREASE = 'DECREASE'
UNCHANGED = 'UNCHANGED'

# All RS categories, named as in the release file names and in eva_stats rs_type (column is <category>_rs)
# merged_deprecated and multimap are not reported: they are not produced by the release anymore
all_categories = ('current', 'merged', 'deprecated', 'unmapped')
# Files of these categories may still exist in older releases: they are not reported as missing
retired_category_file_pattern = re.compile(r'_(merged_deprecated|multimap)_ids\.')
# Categories expected never to decrease between releases: a decrease is reported as a discrepancy
default_flagged_categories = ('current', 'merged', 'deprecated')


def is_assembly_accession(name):
    return name.startswith(('GCA_', 'GCF_'))


def assembly_data_files_empty(assembly_folder):
    """
    Same rule as publish_release_to_ftp.publish_release_files_to_ftp.all_release_data_files_empty, which makes the
    publication skip an assembly: every data file exists and has no data line.
    """
    assembly_accession = os.path.basename(assembly_folder)
    suffixes = [f'{category}.vcf.gz' for category in release_vcf_file_categories] + \
               [f'{category}.txt.gz' for category in release_text_file_categories]
    for suffix in suffixes:
        data_files = glob.glob(os.path.join(assembly_folder, f'*_{assembly_accession}_{suffix}'))
        if not data_files or any(file_has_data(data_file) for data_file in data_files):
            return False
    return True


def _describe_path(path_parts):
    """Short description of what a release path is, to help reading the list of missing files."""
    filename = path_parts[-1]
    if path_parts[0] == by_assembly_folder_name:
        return 'by_assembly link to species folder'
    if len(path_parts) == 3:
        if '_unmapped_ids' in filename or filename in ('md5checksums.txt', 'README_unmapped_rs_ids_count.txt'):
            return 'species level unmapped data'
        return 'assembly name link'
    if len(path_parts) == 4:
        if filename.startswith('README_release_'):
            return 'link to release level README'
        return 'assembly data'
    return 'release level file'


def classify_missing_paths(previous_release_folder, missing_paths):
    """
    Classify the paths present in the previous release but absent from the current one.
    Files of retired categories (merged_deprecated, multimap) are ignored.
    A path is EXPECTED when it belongs to an assembly whose data files are all empty in the previous release:
    the publication skips those assemblies on purpose. Everything else is MISSING.
    Returns a list of (status, path, description) sorted by path.
    """
    empty_cache = {}

    def is_empty_assembly(species_folder, assembly_accession):
        key = (species_folder, assembly_accession)
        if key not in empty_cache:
            assembly_folder = os.path.join(previous_release_folder, by_species_folder_name, species_folder,
                                           assembly_accession)
            empty_cache[key] = os.path.isdir(assembly_folder) and assembly_data_files_empty(assembly_folder)
        return empty_cache[key]

    rows = []
    for path in sorted(missing_paths):
        if retired_category_file_pattern.search(os.path.basename(path)):
            continue
        parts = path.split(os.sep)
        description = _describe_path(parts)
        status = MISSING
        if parts[0] == by_species_folder_name and len(parts) >= 4 and is_assembly_accession(parts[2]):
            if is_empty_assembly(parts[1], parts[2]):
                status = EXPECTED
        elif parts[0] == by_assembly_folder_name and len(parts) == 3:
            # by_assembly/<assembly>/<species> link
            if is_empty_assembly(parts[2], parts[1]):
                status = EXPECTED
        elif parts[0] == by_species_folder_name and len(parts) == 3:
            # Assembly name link ex: by_species/zea_mays/Zm-B73-REFERENCE-NAM-5.0 -> GCA_902167145.1
            link = os.path.join(previous_release_folder, path)
            if os.path.islink(link):
                target = os.path.basename(os.path.normpath(os.readlink(link)))
                if is_assembly_accession(target) and is_empty_assembly(parts[1], target):
                    status = EXPECTED
        if status == EXPECTED:
            description += ': all data files empty in previous release'
        rows.append((status, path, description))
    return rows


def compare_counts(previous_counts, current_counts, flagged_categories=default_flagged_categories):
    """
    Compare two sets of counts shaped as {key: {category: count}}.
    Returns a list of dicts with key, category, previous, current, diff, change and discrepancy.
    previous/current is None when the key does not exist in that release.
    A discrepancy is a decrease, or a removal of a non zero count, in one of the flagged categories.
    """
    rows = []
    for key in sorted(set(previous_counts) | set(current_counts), key=str):
        prev = previous_counts.get(key)
        curr = current_counts.get(key)
        categories = set((prev or {}).keys()) | set((curr or {}).keys())
        for category in sorted(categories, key=_category_order):
            prev_count = None if prev is None else (prev.get(category) or 0)
            curr_count = None if curr is None else (curr.get(category) or 0)
            diff = (curr_count or 0) - (prev_count or 0)
            if prev is None:
                change = NEW
            elif curr is None:
                change = REMOVED
            elif diff < 0:
                change = DECREASE
            elif diff > 0:
                change = INCREASE
            else:
                change = UNCHANGED
            discrepancy = change in (DECREASE, REMOVED) and category in flagged_categories and diff < 0
            rows.append({'key': key, 'category': category, 'previous': prev_count, 'current': curr_count,
                         'diff': diff, 'change': change, 'discrepancy': discrepancy})
    return rows


def _category_order(category):
    return (all_categories.index(category) if category in all_categories else len(all_categories), category)


def cross_check(readme_counts, db_counts):
    """
    Compare the counts declared in the README files with the database counts for the same release.
    Only the categories present in the README are compared. Keys present only in the database are reported if they
    have a non zero count. Returns a list of dicts with key, category, readme, db and diff (readme - db).
    """
    rows = []
    for key in sorted(set(readme_counts) | set(db_counts), key=str):
        readme = readme_counts.get(key)
        db = db_counts.get(key)
        if readme is None:
            categories = [c for c, count in db.items() if count]
        else:
            categories = list(readme)
        for category in sorted(categories, key=_category_order):
            readme_count = None if readme is None else readme.get(category, 0)
            db_count = None if db is None else (db.get(category) or 0)
            if readme_count != db_count:
                rows.append({'key': key, 'category': category, 'readme': readme_count, 'db': db_count,
                             'diff': (readme_count or 0) - (db_count or 0)})
    return rows


def aggregate_counts(counts, key_function):
    """Sum {key: {category: count}} into {key_function(key): {category: count}}."""
    aggregated = defaultdict(lambda: defaultdict(int))
    for key, key_counts in counts.items():
        aggregated_counts = aggregated[key_function(key)]
        for category, count in key_counts.items():
            aggregated_counts[category] += count or 0
    return {key: dict(value) for key, value in aggregated.items()}


def summarise_highlights(previous_counts, current_counts, top_n=20, category='current'):
    """
    Highlights for the release announcement from counts shaped as {key: {category: count}}:
      new: keys only in the current release, with their count in `category`, largest first
      removed: keys only in the previous release
      top_increases: (key, previous, current, diff) for the top_n largest increases of `category`
      totals: {category: (previous total, current total)}
    """
    new = sorted(((key, current_counts[key].get(category) or 0) for key in set(current_counts) - set(previous_counts)),
                 key=lambda x: (-x[1], str(x[0])))
    removed = sorted(set(previous_counts) - set(current_counts), key=str)
    increases = []
    for key in set(current_counts) & set(previous_counts):
        prev = previous_counts[key].get(category) or 0
        curr = current_counts[key].get(category) or 0
        if curr > prev:
            increases.append((key, prev, curr, curr - prev))
    increases.sort(key=lambda x: (-x[3], str(x[0])))
    totals = {}
    for cat in sorted({c for counts in (previous_counts, current_counts) for v in counts.values() for c in v},
                      key=_category_order):
        totals[cat] = (sum(v.get(cat) or 0 for v in previous_counts.values()),
                       sum(v.get(cat) or 0 for v in current_counts.values()))
    return {'new': new, 'removed': removed, 'top_increases': increases[:top_n], 'totals': totals}
