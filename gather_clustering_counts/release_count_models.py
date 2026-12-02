from urllib.parse import urlsplit

from ebi_eva_internal_pyutils.config_utils import get_metadata_creds_for_profile
from sqlalchemy import MetaData, Column, Integer, String, ForeignKey, UniqueConstraint, BigInteger, TEXT, create_engine, \
    URL, schema, ARRAY
from sqlalchemy.orm import declarative_base, mapped_column, relationship

metadata = MetaData(schema="eva_stats")
Base = declarative_base(metadata=metadata)


class RSCountCategory(Base):
    """
    Table that provide the metadata associated with a number of RS id
    """
    __tablename__ = 'release_rs_count_category'

    count_category_id = Column(Integer, primary_key=True, autoincrement=True)
    assembly_accession = Column(String)
    taxonomy_id = Column(Integer)
    rs_type = Column(String)
    release_version = Column(Integer)
    rs_count_id = mapped_column(ForeignKey("release_rs_count.rs_count_id"))
    rs_count = relationship("RSCount", back_populates="count_categories")
    __table_args__ = (
        UniqueConstraint('assembly_accession', 'taxonomy_id', 'rs_type', 'release_version', 'rs_count_id',
                         name='uix_1'),
    )
    schema = 'eva_stats'


class RSCount(Base):
    """
    Table that provide the count associated with each category
    """
    __tablename__ = 'release_rs_count'
    rs_count_id = Column(Integer, primary_key=True, autoincrement=True)
    count = Column(BigInteger)
    group_description = Column(TEXT, unique=True)
    count_categories = relationship("RSCountCategory", back_populates="rs_count")
    schema = 'eva_stats'


class RSCountPerTaxonomy(Base):
    """
    Table that provide the aggregated count per taxonomy
    """
    __tablename__ = 'release_rs_count_per_taxonomy'

    taxonomy_id = Column(Integer, primary_key=True)
    release_version = Column(Integer, primary_key=True)
    release_folder = Column(String)
    assembly_accessions = Column(ARRAY(String))
    current_rs = Column(BigInteger, default=0)
    multimap_rs = Column(BigInteger, default=0)
    merged_rs = Column(BigInteger, default=0)
    deprecated_rs = Column(BigInteger, default=0)
    merged_deprecated_rs = Column(BigInteger, default=0)
    unmapped_rs = Column(BigInteger, default=0)
    new_current_rs = Column(BigInteger, default=0)
    new_multimap_rs = Column(BigInteger, default=0)
    new_merged_rs = Column(BigInteger, default=0)
    new_deprecated_rs = Column(BigInteger, default=0)
    new_merged_deprecated_rs = Column(BigInteger, default=0)
    new_unmapped_rs = Column(BigInteger, default=0)
    schema = 'eva_stats'


class RSCountPerAssembly(Base):
    """
    Table that provide the aggregated count per assembly
    """
    __tablename__ = 'release_rs_count_per_assembly'

    assembly_accession = Column(String, primary_key=True)
    release_version = Column(Integer, primary_key=True)
    release_folder = Column(String)
    taxonomy_ids = Column(ARRAY(Integer))
    current_rs = Column(BigInteger, default=0)
    multimap_rs = Column(BigInteger, default=0)
    merged_rs = Column(BigInteger, default=0)
    deprecated_rs = Column(BigInteger, default=0)
    merged_deprecated_rs = Column(BigInteger, default=0)
    unmapped_rs = Column(BigInteger, default=0)
    new_current_rs = Column(BigInteger, default=0)
    new_multimap_rs = Column(BigInteger, default=0)
    new_merged_rs = Column(BigInteger, default=0)
    new_deprecated_rs = Column(BigInteger, default=0)
    new_merged_deprecated_rs = Column(BigInteger, default=0)
    new_unmapped_rs = Column(BigInteger, default=0)
    schema = 'eva_stats'


class RSCountPerTaxonomyAssembly(Base):
    """
    Table that provide the aggregated count per taxonomy and  assembly
    """
    __tablename__ = 'release_rs_count_per_taxonomy_assembly'

    taxonomy_id = Column(Integer, primary_key=True)
    assembly_accession = Column(String, primary_key=True)
    release_version = Column(Integer, primary_key=True)
    release_folder = Column(String)
    current_rs = Column(BigInteger, default=0)
    multimap_rs = Column(BigInteger, default=0)
    merged_rs = Column(BigInteger, default=0)
    deprecated_rs = Column(BigInteger, default=0)
    merged_deprecated_rs = Column(BigInteger, default=0)
    unmapped_rs = Column(BigInteger, default=0)
    new_current_rs = Column(BigInteger, default=0)
    new_multimap_rs = Column(BigInteger, default=0)
    new_merged_rs = Column(BigInteger, default=0)
    new_deprecated_rs = Column(BigInteger, default=0)
    new_merged_deprecated_rs = Column(BigInteger, default=0)
    new_unmapped_rs = Column(BigInteger, default=0)
    schema = 'eva_stats'


def create_sql_alchemy_engine(dbtype, username, password, host_url, database, port):
    """Create an engine without touching the database schema."""
    return create_engine(URL.create(
        dbtype + '+psycopg2',
        username=username,
        password=password,
        host=host_url.split('/')[-1],
        database=database,
        port=port
    ))


def create_sql_alchemy_engine_for_profile(config_profile, private_config_xml_file):
    """Create an engine for the metadata database of a profile in the maven settings file, without touching the
    database schema."""
    pg_url, pg_user, pg_pass = get_metadata_creds_for_profile(config_profile, private_config_xml_file)
    # ex: jdbc:postgresql://host:port/db
    dbtype, host_url, port_and_db = urlsplit(pg_url).path.split(':')
    port, db = port_and_db.split('/')
    return create_sql_alchemy_engine(dbtype, pg_user, pg_pass, host_url.split('/')[-1], db, port)


def create_count_tables(engine):
    """Create the eva_stats schema and count tables if they do not exist."""
    with engine.begin() as conn:
        conn.execute(schema.CreateSchema(RSCount.schema, if_not_exists=True))
    RSCount.__table__.create(bind=engine, checkfirst=True)
    RSCountCategory.__table__.create(bind=engine, checkfirst=True)
    RSCountPerAssembly.__table__.create(bind=engine, checkfirst=True)
    RSCountPerTaxonomy.__table__.create(bind=engine, checkfirst=True)
    RSCountPerTaxonomyAssembly.__table__.create(bind=engine, checkfirst=True)


def get_sql_alchemy_engine(dbtype, username, password, host_url, database, port):
    """Create an engine and the count tables if they do not exist."""
    engine = create_sql_alchemy_engine(dbtype, username, password, host_url, database, port)
    create_count_tables(engine)
    return engine
