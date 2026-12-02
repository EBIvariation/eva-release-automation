import os

from release_comparison.compare import EXPECTED, MISSING, DECREASE, INCREASE, NEW, REMOVED, UNCHANGED, \
    classify_missing_paths, compare_counts, cross_check, summarise_highlights, aggregate_counts
from release_comparison.ftp_inventory import list_release_paths


def _classify(ftp_base):
    r9 = os.path.join(ftp_base, 'release_9')
    r10 = os.path.join(ftp_base, 'release_10')
    rows = classify_missing_paths(r9, list_release_paths(r9) - list_release_paths(r10))
    return {path: status for status, path, _ in rows}


def test_classify_missing_paths(ftp_base):
    statuses = _classify(ftp_base)
    # Assembly with only empty files in the previous release: skipped on purpose, with its links
    pisum = [p for p in statuses if 'pisum_sativum' in p]
    assert 'by_species/pisum_sativum/GCA_900700895.2/3888_GCA_900700895.2_current_ids.vcf.gz' in pisum
    assert 'by_species/pisum_sativum/Pisum_sativum_v1a' in pisum
    assert 'by_assembly/GCA_900700895.2/pisum_sativum' in pisum
    assert all(statuses[p] == EXPECTED for p in pisum)
    # Real gaps
    assert statuses['by_species/homo_sapiens/GCA_000001405.15/README_release_general_info.txt'] == MISSING
    assert statuses['by_species/bos_indicus_x_bos_taurus/bos_indicus_x_bos_taurus_unmapped_ids.txt.gz'] == MISSING
    assert statuses['by_species/bos_indicus_x_bos_taurus/README_unmapped_rs_ids_count.txt'] == MISSING
    # Files of retired categories are not reported
    assert not any('merged_deprecated' in p for p in statuses)
    # Present in both releases
    assert not any('zea_mays' in p for p in statuses)
    assert 'by_species/homo_sapiens/GCA_000001405.15/9606_GCA_000001405.15_current_ids.vcf.gz' not in statuses


def test_classify_missing_paths_descriptions(ftp_base):
    r9 = os.path.join(ftp_base, 'release_9')
    rows = classify_missing_paths(r9, {
        'by_species/homo_sapiens/GCA_000001405.15/README_release_known_issues.txt',
        'by_species/bos_indicus_x_bos_taurus/md5checksums.txt',
    })
    descriptions = {path: description for _, path, description in rows}
    assert descriptions['by_species/homo_sapiens/GCA_000001405.15/README_release_known_issues.txt'] == \
        'link to release level README'
    assert descriptions['by_species/bos_indicus_x_bos_taurus/md5checksums.txt'] == 'species level unmapped data'


def test_compare_counts_flags():
    previous = {('a',): {'current': 10, 'merged': 5, 'unmapped': 3, 'deprecated': 2},
                ('removed',): {'current': 4, 'unmapped': 1},
                ('removed_empty',): {'current': 0}}
    current = {('a',): {'current': 12, 'merged': 4, 'unmapped': 1, 'deprecated': 2},
               ('new',): {'current': 7}}
    rows = {(r['key'], r['category']): r for r in compare_counts(previous, current)}

    assert rows[(('a',), 'current')]['change'] == INCREASE and not rows[(('a',), 'current')]['discrepancy']
    assert rows[(('a',), 'merged')]['change'] == DECREASE and rows[(('a',), 'merged')]['discrepancy']
    # unmapped is not a flagged category
    assert rows[(('a',), 'unmapped')]['change'] == DECREASE and not rows[(('a',), 'unmapped')]['discrepancy']
    assert rows[(('a',), 'deprecated')]['change'] == UNCHANGED
    assert rows[(('new',), 'current')]['change'] == NEW and rows[(('new',), 'current')]['previous'] is None
    removed = rows[(('removed',), 'current')]
    assert removed['change'] == REMOVED and removed['discrepancy'] and removed['diff'] == -4
    assert not rows[(('removed',), 'unmapped')]['discrepancy']
    assert not rows[(('removed_empty',), 'current')]['discrepancy']


def test_compare_counts_custom_flagged_categories():
    rows = compare_counts({('a',): {'unmapped': 3}}, {('a',): {'unmapped': 1}}, flagged_categories=('unmapped',))
    assert rows[0]['discrepancy']


def test_cross_check():
    readme = {(1, 'GCA_1.1'): {'current': 10, 'merged': 2},
              (1, 'GCA_2.1'): {'current': 5}}
    db = {(1, 'GCA_1.1'): {'current': 10, 'merged': 3, 'unmapped': 4},
          (2, 'GCA_3.1'): {'current': 8, 'merged': 0}}
    rows = {(r['key'], r['category']): r for r in cross_check(readme, db)}
    # only categories present in the README are compared
    assert set(rows) == {((1, 'GCA_1.1'), 'merged'), ((1, 'GCA_2.1'), 'current'), ((2, 'GCA_3.1'), 'current')}
    assert rows[((1, 'GCA_1.1'), 'merged')]['diff'] == -1
    assert rows[((1, 'GCA_2.1'), 'current')]['db'] is None
    assert rows[((2, 'GCA_3.1'), 'current')]['readme'] is None


def test_summarise_highlights():
    previous = {'a': {'current': 10, 'merged': 1}, 'b': {'current': 5}, 'gone': {'current': 3}}
    current = {'a': {'current': 30, 'merged': 2}, 'b': {'current': 6}, 'c': {'current': 100}, 'd': {'current': 1}}
    highlights = summarise_highlights(previous, current, top_n=1)
    assert highlights['new'] == [('c', 100), ('d', 1)]
    assert highlights['removed'] == ['gone']
    assert highlights['top_increases'] == [('a', 10, 30, 20)]
    assert highlights['totals'] == {'current': (18, 137), 'merged': (1, 2)}


def test_aggregate_counts():
    counts = {(1, 'GCA_1.1'): {'current': 1}, (1, 'GCA_2.1'): {'current': 2, 'merged': 1}, (2, 'GCA_3.1'): {}}
    assert aggregate_counts(counts, lambda key: key[0]) == {1: {'current': 3, 'merged': 1}, 2: {}}
