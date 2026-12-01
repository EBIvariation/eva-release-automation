"""Read the RS counts stored in the eva_stats tables (populated by gather_clustering_counts.gather_release_counts)."""
from sqlalchemy import func, select

from gather_clustering_counts.release_count_models import RSCount, RSCountCategory, RSCountPerAssembly, \
    RSCountPerTaxonomy, RSCountPerTaxonomyAssembly
from release_comparison.compare import all_categories


def _get_counts(session, model, key_columns, release_version):
    """
    Returns
      counts: {key: {category: count}} with key a tuple of the key_columns values
      release_folders: {key: release_folder}
    """
    count_columns = [getattr(model, f'{category}_rs') for category in all_categories]
    query = (select(*key_columns, model.release_folder, *count_columns)
             .where(model.release_version == release_version))
    counts = {}
    release_folders = {}
    for row in session.execute(query):
        key = tuple(row[:len(key_columns)])
        release_folders[key] = row[len(key_columns)]
        counts[key] = {category: row[len(key_columns) + 1 + i] or 0 for i, category in enumerate(all_categories)}
    return counts, release_folders


def get_taxonomy_counts(session, release_version):
    """Counts per taxonomy, keyed by (taxonomy_id,)."""
    return _get_counts(session, RSCountPerTaxonomy, [RSCountPerTaxonomy.taxonomy_id], release_version)


def get_assembly_counts(session, release_version):
    """Counts per assembly, keyed by (assembly_accession,)."""
    return _get_counts(session, RSCountPerAssembly, [RSCountPerAssembly.assembly_accession], release_version)


def get_taxonomy_assembly_counts(session, release_version):
    """Counts per taxonomy and assembly, keyed by (taxonomy_id, assembly_accession)."""
    return _get_counts(session, RSCountPerTaxonomyAssembly,
                       [RSCountPerTaxonomyAssembly.taxonomy_id, RSCountPerTaxonomyAssembly.assembly_accession],
                       release_version)


def get_rs_type_totals(session, release_version):
    """
    Total number of RS per type for a release, keyed by ('all',) to match the shape of the other counts.
    Each count group is counted once even when it is shared by several taxonomies/assemblies.
    """
    count_per_group = (
        select(RSCountCategory.rs_type, RSCountCategory.rs_count_id, func.min(RSCount.count).label('count'))
        .join(RSCount, RSCount.rs_count_id == RSCountCategory.rs_count_id)
        .where(RSCountCategory.release_version == release_version)
        .group_by(RSCountCategory.rs_type, RSCountCategory.rs_count_id)
        .subquery()
    )
    query = select(count_per_group.c.rs_type, func.sum(count_per_group.c.count)).group_by(count_per_group.c.rs_type)
    totals = {rs_type: int(total) for rs_type, total in session.execute(query)}
    return {('all',): totals} if totals else {}
