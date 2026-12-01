import csv
import os
from unittest.mock import MagicMock, patch

from release_comparison.compare_releases import compare_releases
from release_comparison.report import write_report


def _read_tsv(path):
    with open(path) as f:
        return list(csv.reader(f, delimiter='\t'))


def test_compare_releases_skip_db(ftp_base, tmp_path):
    results = compare_releases(10, 9, ftp_base, skip_db=True)
    report = write_report(str(tmp_path / 'out'), 10, 9, results)

    content = open(report).read()
    assert content.startswith('# Release 10 compared with release 9')
    assert '| Database checks | skipped |' in content
    assert '**bos_indicus_x_bos_taurus**' in content
    assert '`by_species/homo_sapiens/GCA_000001405.15/README_release_general_info.txt`' in content
    # merged decreased (flagged), merged_deprecated decreased (not flagged)
    assert '| 9606 | GCA_000001405.15 | merged | 10 | 8 | -2 | DECREASE |' in content
    assert '| 9606 | GCA_000001405.15 | merged_deprecated |' not in content
    # announcement: zea_mays is a new species
    assert '| zea_mays (4577) | 50 |' in content

    missing = _read_tsv(str(tmp_path / 'out' / 'missing_files.tsv'))
    assert missing[0] == ['status', 'path', 'description']
    statuses = {row[1]: row[0] for row in missing[1:]}
    assert statuses['by_species/pisum_sativum/Pisum_sativum_v1a'] == 'EXPECTED'
    assert statuses['by_species/bos_indicus_x_bos_taurus/md5checksums.txt'] == 'MISSING'

    changes = _read_tsv(str(tmp_path / 'out' / 'readme_count_changes.tsv'))
    assert changes[0][:3] == ['species_folder', 'taxonomy', 'assembly']
    assert ['homo_sapiens', '9606', 'GCA_000001405.15', 'merged', '10', '8', '-2', 'DECREASE', 'yes'] in changes
    assert not os.path.exists(tmp_path / 'out' / 'readme_vs_db.tsv')


def _db_counts(per_release):
    def get_counts(db_conn, release_version):
        return per_release.get(release_version, ({}, {}))
    return get_counts


def test_compare_releases_with_db(ftp_base, tmp_path):
    module = 'release_comparison.compare_releases'
    taxonomy = {
        9: ({(9606,): {'current': 100, 'unmapped': 7}, (9913,): {'unmapped': 4}},
            {(9606,): 'homo_sapiens', (9913,): 'bos_indicus_x_bos_taurus'}),
        10: ({(9606,): {'current': 90, 'unmapped': 9}, (4577,): {'current': 50}},
             {(9606,): 'homo_sapiens', (4577,): 'zea_mays'}),
    }
    taxonomy_assembly = {
        10: ({(9606, 'GCA_000001405.15'): {'current': 120, 'merged': 8, 'deprecated': 5, 'merged_deprecated': 1},
              (4577, 'GCA_902167145.1'): {'current': 49}}, {}),
    }
    with patch(f'{module}.get_metadata_connection_handle', return_value=MagicMock()), \
            patch(f'{module}.db_counts.get_taxonomy_counts', side_effect=_db_counts(taxonomy)), \
            patch(f'{module}.db_counts.get_assembly_counts', side_effect=_db_counts({})), \
            patch(f'{module}.db_counts.get_taxonomy_assembly_counts', side_effect=_db_counts(taxonomy_assembly)), \
            patch(f'{module}.db_counts.get_rs_type_totals',
                  side_effect=lambda conn, release: {('all',): {'current': release * 10}}):
        results = compare_releases(10, 9, ftp_base, 'settings.xml', 'test')

    # README key of the unmapped only species resolved with the taxonomy from the database
    assert results['species_folders'][(9913, 'Unmapped')] == 'bos_indicus_x_bos_taurus'
    taxonomy_rows = {(r['key'], r['category']): r for r in results['db_changes']['taxonomy']}
    assert taxonomy_rows[((9606,), 'current')]['discrepancy']
    assert not taxonomy_rows[((9913,), 'unmapped')]['discrepancy']  # unmapped is not flagged
    mismatches = {(r['key'], r['category']): r for r in results['readme_vs_db']}
    assert set(mismatches) == {((4577, 'GCA_902167145.1'), 'current')}
    assert results['rs_type_totals'] == {'current': (90, 100)}

    report = open(write_report(str(tmp_path / 'out'), 10, 9, results)).read()
    assert '### Decreases in database counts per taxonomy (1)' in report
    assert '### README counts different from database counts for release 10 (1)' in report
    assert '### Distinct RS per type (database)' in report
    assert '| homo_sapiens (9606) | 100 | 90 |' not in report  # decreases are not highlights
    assert os.path.exists(tmp_path / 'out' / 'db_taxonomy_assembly_changes.tsv')
