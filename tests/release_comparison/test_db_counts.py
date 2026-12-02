"""These tests need the postgres database used in CI (localhost:5432, see .github/workflows/tests.yml)."""
import os

import pytest
from sqlalchemy import delete
from sqlalchemy.orm import Session

from gather_clustering_counts.release_count_models import RSCount, RSCountCategory, RSCountPerAssembly, \
    RSCountPerTaxonomy, RSCountPerTaxonomyAssembly, create_count_tables, create_sql_alchemy_engine_for_profile
from release_comparison import db_counts

private_config_xml_file = os.path.join(os.path.dirname(__file__), '..', 'gather_clustering_counts', 'resources',
                                       'config_xml_file.xml')
config_profile = 'localhost'


@pytest.fixture
def session():
    engine = create_sql_alchemy_engine_for_profile(config_profile, private_config_xml_file)
    try:
        create_count_tables(engine)
    except Exception as e:
        pytest.skip(f'Postgres database not available: {e}')
    with Session(engine) as session:
        for model in (RSCountCategory, RSCount, RSCountPerTaxonomyAssembly, RSCountPerAssembly, RSCountPerTaxonomy):
            session.execute(delete(model))
        for release, current in ((9, 100), (10, 120)):
            session.add(RSCountPerTaxonomy(taxonomy_id=9606, release_version=release, release_folder='homo_sapiens',
                                           current_rs=current, merged_rs=5))
            session.add(RSCountPerAssembly(assembly_accession='GCA_000001405.15', release_version=release,
                                           release_folder='homo_sapiens', current_rs=current))
            session.add(RSCountPerTaxonomyAssembly(taxonomy_id=9606, assembly_accession='GCA_000001405.15',
                                                   release_version=release, release_folder='homo_sapiens',
                                                   current_rs=current))
            # One count shared by two taxonomies: counted once in the totals
            rs_count = RSCount(count=current, group_description=f'release {release} shared')
            session.add(rs_count)
            session.flush()
            for taxonomy in (9606, 9598):
                session.add(RSCountCategory(assembly_accession='GCA_000001405.15', taxonomy_id=taxonomy,
                                            rs_type='current', release_version=release,
                                            rs_count_id=rs_count.rs_count_id))
        session.add(RSCountPerTaxonomy(taxonomy_id=4577, release_version=10, release_folder='zea_mays',
                                       current_rs=50))
        session.commit()
        yield session


def test_get_taxonomy_counts(session):
    counts, folders = db_counts.get_taxonomy_counts(session, 10)
    assert counts[(9606,)]['current'] == 120
    assert counts[(9606,)]['merged'] == 5
    assert counts[(9606,)]['unmapped'] == 0
    assert counts[(4577,)]['current'] == 50
    assert folders == {(9606,): 'homo_sapiens', (4577,): 'zea_mays'}
    counts_9, _ = db_counts.get_taxonomy_counts(session, 9)
    assert set(counts_9) == {(9606,)}


def test_get_assembly_and_taxonomy_assembly_counts(session):
    counts, _ = db_counts.get_assembly_counts(session, 9)
    assert counts == {('GCA_000001405.15',): {'current': 100, 'merged': 0, 'deprecated': 0, 'unmapped': 0}}
    counts, _ = db_counts.get_taxonomy_assembly_counts(session, 10)
    assert counts[(9606, 'GCA_000001405.15')]['current'] == 120


def test_get_rs_type_totals(session):
    assert db_counts.get_rs_type_totals(session, 9) == {('all',): {'current': 100}}
    assert db_counts.get_rs_type_totals(session, 10) == {('all',): {'current': 120}}
    assert db_counts.get_rs_type_totals(session, 11) == {}
