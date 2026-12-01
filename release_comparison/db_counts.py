"""Read the RS counts stored in the eva_stats tables (populated by gather_clustering_counts.gather_release_counts)."""
from ebi_eva_internal_pyutils.pg_utils import get_all_results_for_query

from gather_clustering_counts.release_count_models import RSCount, RSCountCategory, RSCountPerAssembly, \
    RSCountPerTaxonomy, RSCountPerTaxonomyAssembly
from release_comparison.compare import all_categories

stats_schema = 'eva_stats'
taxonomy_table = f'{stats_schema}.{RSCountPerTaxonomy.__tablename__}'
assembly_table = f'{stats_schema}.{RSCountPerAssembly.__tablename__}'
taxonomy_assembly_table = f'{stats_schema}.{RSCountPerTaxonomyAssembly.__tablename__}'
count_category_table = f'{stats_schema}.{RSCountCategory.__tablename__}'
count_table = f'{stats_schema}.{RSCount.__tablename__}'


def _get_counts(db_conn, table, key_columns, release_version):
    """
    Returns
      counts: {key: {category: count}} with key a tuple of key_columns values
      release_folders: {key: release_folder}
    """
    count_columns = [f'{category}_rs' for category in all_categories]
    query = (f"select {', '.join(key_columns)}, release_folder, {', '.join(count_columns)} "
             f"from {table} where release_version={int(release_version)}")
    counts = {}
    release_folders = {}
    for row in get_all_results_for_query(db_conn, query):
        key = tuple(row[:len(key_columns)])
        release_folders[key] = row[len(key_columns)]
        counts[key] = {category: row[len(key_columns) + 1 + i] or 0 for i, category in enumerate(all_categories)}
    return counts, release_folders


def get_taxonomy_counts(db_conn, release_version):
    """Counts per taxonomy, keyed by (taxonomy_id,)."""
    return _get_counts(db_conn, taxonomy_table, ['taxonomy_id'], release_version)


def get_assembly_counts(db_conn, release_version):
    """Counts per assembly, keyed by (assembly_accession,)."""
    return _get_counts(db_conn, assembly_table, ['assembly_accession'], release_version)


def get_taxonomy_assembly_counts(db_conn, release_version):
    """Counts per taxonomy and assembly, keyed by (taxonomy_id, assembly_accession)."""
    return _get_counts(db_conn, taxonomy_assembly_table, ['taxonomy_id', 'assembly_accession'], release_version)


def get_rs_type_totals(db_conn, release_version):
    """
    Total number of RS per type for a release, keyed by ('all',) to match the shape of the other counts.
    Each count group is counted once even when it is shared by several taxonomies/assemblies.
    """
    query = (f"select rs_type, sum(count) from ("
             f"select cc.rs_type, cc.rs_count_id, min(c.count) as count "
             f"from {count_category_table} cc join {count_table} c on c.rs_count_id=cc.rs_count_id "
             f"where cc.release_version={int(release_version)} "
             f"group by cc.rs_type, cc.rs_count_id) as subq "
             f"group by rs_type")
    totals = {rs_type: int(total) for rs_type, total in get_all_results_for_query(db_conn, query)}
    return {('all',): totals} if totals else {}
