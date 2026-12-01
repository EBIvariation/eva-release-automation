"""These tests need the postgres database used in CI (localhost:5432, see .github/workflows/tests.yml)."""
import os
from urllib.parse import urlsplit

import pytest
from ebi_eva_internal_pyutils.config_utils import get_metadata_creds_for_profile
from ebi_eva_internal_pyutils.metadata_utils import get_metadata_connection_handle
from ebi_eva_internal_pyutils.pg_utils import execute_query
from sqlalchemy.orm import Session

from gather_clustering_counts.release_count_models import RSCount, RSCountCategory, RSCountPerAssembly, \
    RSCountPerTaxonomy, RSCountPerTaxonomyAssembly, get_sql_alchemy_engine
from release_comparison import db_counts

private_config_xml_file = os.path.join(os.path.dirname(__file__), '..', 'gather_clustering_counts', 'resources',
                                       'config_xml_file.xml')
config_profile = 'localhost'


@pytest.fixture
def db_conn():
    try:
        pg_url, pg_user, pg_pass = get_metadata_creds_for_profile(config_profile, private_config_xml_file)
        # Same parsing as gather_clustering_counts.gather_release_counts.ReleaseCounter.sqlalchemy_engine
        dbtype, host_url, port_and_db = urlsplit(pg_url).path.split(':')
        port, db = port_and_db.split('/')
        engine = get_sql_alchemy_engine(dbtype, pg_user, pg_pass, host_url.split('/')[-1], db, port)
    except Exception as e:
        pytest.skip(f'Postgres database not available: {e}')
    with get_metadata_connection_handle(config_profile, private_config_xml_file) as conn:
        for table in (RSCountCategory, RSCount, RSCountPerTaxonomyAssembly, RSCountPerAssembly, RSCountPerTaxonomy):
            execute_query(conn, f'DELETE FROM eva_stats.{table.__tablename__}')
        with Session(engine) as session:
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
        yield conn


def test_get_taxonomy_counts(db_conn):
    counts, folders = db_counts.get_taxonomy_counts(db_conn, 10)
    assert counts[(9606,)]['current'] == 120
    assert counts[(9606,)]['merged'] == 5
    assert counts[(9606,)]['unmapped'] == 0
    assert counts[(4577,)]['current'] == 50
    assert folders == {(9606,): 'homo_sapiens', (4577,): 'zea_mays'}
    counts_9, _ = db_counts.get_taxonomy_counts(db_conn, 9)
    assert set(counts_9) == {(9606,)}


def test_get_assembly_and_taxonomy_assembly_counts(db_conn):
    counts, _ = db_counts.get_assembly_counts(db_conn, 9)
    assert counts == {('GCA_000001405.15',): {'current': 100, 'multimap': 0, 'merged': 0, 'deprecated': 0,
                                               'merged_deprecated': 0, 'unmapped': 0}}
    counts, _ = db_counts.get_taxonomy_assembly_counts(db_conn, 10)
    assert counts[(9606, 'GCA_000001405.15')]['current'] == 120


def test_get_rs_type_totals(db_conn):
    assert db_counts.get_rs_type_totals(db_conn, 9) == {('all',): {'current': 100}}
    assert db_counts.get_rs_type_totals(db_conn, 10) == {('all',): {'current': 120}}
    assert db_counts.get_rs_type_totals(db_conn, 11) == {}
