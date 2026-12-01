import os

from release_comparison.ftp_inventory import get_readme_counts, list_release_paths, parse_rs_counts_readme


def test_list_release_paths_includes_files_and_symlinks(ftp_base):
    paths = list_release_paths(os.path.join(ftp_base, 'release_9'))
    assert 'README_release_known_issues.txt' in paths
    assert 'by_species/homo_sapiens/GCA_000001405.15/9606_GCA_000001405.15_current_ids.vcf.gz' in paths
    # symlinks to files and to folders are listed but not followed
    assert 'by_species/homo_sapiens/GCA_000001405.15/README_release_general_info.txt' in paths
    assert 'by_species/homo_sapiens/GRCh38.p14' in paths
    assert 'by_assembly/GCA_000001405.15/homo_sapiens' in paths
    assert not any(p.startswith('by_species/homo_sapiens/GRCh38.p14/') for p in paths)
    assert not any(p.startswith('by_assembly/GCA_000001405.15/homo_sapiens/') for p in paths)


def test_parse_rs_counts_readme(ftp_base):
    readme = os.path.join(ftp_base, 'release_9', 'by_species', 'homo_sapiens', 'GCA_000001405.15',
                          'README_rs_ids_counts.txt')
    assert parse_rs_counts_readme(readme) == (
        9606, 'GCA_000001405.15', {'current': 100, 'merged': 10, 'deprecated': 5, 'merged_deprecated': 2})


def test_get_readme_counts(ftp_base):
    counts, folders = get_readme_counts(os.path.join(ftp_base, 'release_9'))
    assert counts[(9606, 'GCA_000001405.15')]['current'] == 100
    assert counts[(9606, 'Unmapped')] == {'unmapped': 7}
    assert counts[(3888, 'GCA_900700895.2')] == {'current': 0, 'merged': 0, 'deprecated': 0, 'merged_deprecated': 0}
    # Unmapped only species: the taxonomy cannot be found in the files
    assert counts[('bos_indicus_x_bos_taurus', 'Unmapped')] == {'unmapped': 4}
    assert folders[(9606, 'GCA_000001405.15')] == 'homo_sapiens'
    assert folders[('bos_indicus_x_bos_taurus', 'Unmapped')] == 'bos_indicus_x_bos_taurus'
