"""
Compare a release with the previous one to find discrepancies (files missing from the FTP, decreasing counts,
README counts not matching the database) and highlights to use in the release announcement.
Writes TSV files and a Markdown report in the output directory. It does not modify the FTP or the database.
"""
import os
from argparse import ArgumentParser

from ebi_eva_common_pyutils.config import cfg
from ebi_eva_common_pyutils.logger import logging_config
from sqlalchemy.orm import Session

from gather_clustering_counts.release_count_models import create_sql_alchemy_engine_for_profile
from release_automation.release_config import load_config
from release_comparison import db_counts
from release_comparison.compare import MISSING, aggregate_counts, classify_missing_paths, compare_counts, \
    cross_check, default_flagged_categories, summarise_highlights
from release_comparison.ftp_inventory import get_readme_counts, list_release_paths, unmapped_assembly
from release_comparison.report import write_report

logger = logging_config.get_logger(__name__)


def _resolve_unmapped_taxonomy(readme_counts, species_folders, folder_to_taxonomy):
    """Species with only unmapped data are keyed by species folder: use the database to find their taxonomy."""
    for key in [k for k in readme_counts if isinstance(k[0], str) and k[0] in folder_to_taxonomy]:
        new_key = (folder_to_taxonomy[key[0]], key[1])
        readme_counts[new_key] = readme_counts.pop(key)
        species_folders[new_key] = species_folders.pop(key)


def open_db_session(config_profile, private_config_xml_file):
    """Read-only use: the engine does not create the eva_stats tables."""
    return Session(create_sql_alchemy_engine_for_profile(config_profile, private_config_xml_file))


def _db_counts_for_cross_check(taxonomy_assembly_counts, taxonomy_counts):
    """Taxonomy/assembly counts plus the unmapped counts, which are stored per taxonomy."""
    counts = dict(taxonomy_assembly_counts)
    for (taxonomy,), tax_counts in taxonomy_counts.items():
        key = (taxonomy, unmapped_assembly)
        if key not in counts and tax_counts.get('unmapped'):
            counts[key] = {'unmapped': tax_counts['unmapped']}
    return counts


def compare_releases(release_version, previous_release_version, ftp_release_base_folder,
                     private_config_xml_file=None, config_profile=None, top_n=20,
                     flagged_categories=default_flagged_categories, skip_db=False):
    current_folder = os.path.join(ftp_release_base_folder, f'release_{release_version}')
    previous_folder = os.path.join(ftp_release_base_folder, f'release_{previous_release_version}')
    for folder in (current_folder, previous_folder):
        if not os.path.isdir(folder):
            raise FileNotFoundError(f'Release folder {folder} does not exist')

    logger.info(f'Listing files in {previous_folder} and {current_folder}')
    missing_paths = list_release_paths(previous_folder) - list_release_paths(current_folder)
    missing_files = classify_missing_paths(previous_folder, missing_paths)

    logger.info('Reading README counts')
    prev_readme, prev_folders = get_readme_counts(previous_folder)
    curr_readme, curr_folders = get_readme_counts(current_folder)

    db_changes = readme_vs_db = None
    db_highlights = {}
    if not skip_db:
        logger.info(f'Reading counts from the database with profile {config_profile}')
        with open_db_session(config_profile, private_config_xml_file) as session:
            per_level = {
                'taxonomy': db_counts.get_taxonomy_counts,
                'assembly': db_counts.get_assembly_counts,
                'taxonomy_assembly': db_counts.get_taxonomy_assembly_counts,
            }
            db_prev, db_curr, db_folders = {}, {}, {}
            for level, get_counts in per_level.items():
                db_prev[level], prev_level_folders = get_counts(session, previous_release_version)
                db_curr[level], db_folders[level] = get_counts(session, release_version)
                db_folders[level] = {**prev_level_folders, **db_folders[level]}
            db_prev['rs_type_totals'] = db_counts.get_rs_type_totals(session, previous_release_version)
            db_curr['rs_type_totals'] = db_counts.get_rs_type_totals(session, release_version)

        folder_to_taxonomy = {folder: key[0] for key, folder in db_folders['taxonomy'].items()}
        for readme, folders in ((prev_readme, prev_folders), (curr_readme, curr_folders)):
            _resolve_unmapped_taxonomy(readme, folders, folder_to_taxonomy)
        db_changes = {level: compare_counts(db_prev[level], db_curr[level], flagged_categories)
                      for level in db_prev}
        readme_vs_db = cross_check(curr_readme, _db_counts_for_cross_check(db_curr['taxonomy_assembly'],
                                                                           db_curr['taxonomy']))
        taxonomy_folders = db_folders['taxonomy']
        db_highlights = {
            'Species (database)': (
                summarise_highlights(db_prev['taxonomy'], db_curr['taxonomy'], top_n),
                ['species'], lambda key: f'{taxonomy_folders.get(key, "")} ({key[0]})'),
            'Assemblies (database)': (
                summarise_highlights(db_prev['assembly'], db_curr['assembly'], top_n),
                ['assembly'], lambda key: key[0]),
        }

    readme_changes = compare_counts(prev_readme, curr_readme, flagged_categories)

    # Highlights from the published README counts, per species and per assembly
    species_folders = {**prev_folders, **curr_folders}
    taxonomy_folder = {key[0]: folder for key, folder in species_folders.items()}
    per_taxonomy = (aggregate_counts(prev_readme, lambda key: key[0]),
                    aggregate_counts(curr_readme, lambda key: key[0]))
    without_unmapped = [{k: v for k, v in counts.items() if k[1] != unmapped_assembly}
                        for counts in (prev_readme, curr_readme)]
    highlights = {
        'Species (published README counts)': (
            summarise_highlights(*per_taxonomy, top_n), ['species'],
            lambda key: f'{taxonomy_folder.get(key, "")} ({key})'),
        'Assemblies (published README counts)': (
            summarise_highlights(*without_unmapped, top_n), ['species', 'assembly'],
            lambda key: f'{species_folders.get(key, "")} | {key[1]}'),
        **db_highlights,
    }

    results = {
        'missing_files': missing_files,
        'readme_changes': readme_changes,
        'species_folders': species_folders,
        'db_changes': db_changes,
        'readme_vs_db': readme_vs_db,
        'highlights': highlights,
        'flagged_categories': flagged_categories,
    }
    if db_changes is not None:
        results['rs_type_totals'] = summarise_highlights(db_prev['rs_type_totals'],
                                                         db_curr['rs_type_totals'])['totals']
    return results


def main():
    parser = ArgumentParser(description='Compare a release with the previous one: published files, README counts '
                                        'and database counts. Writes a Markdown report and TSV files.')
    parser.add_argument('--release-version', type=int, required=True)
    parser.add_argument('--previous-release-version', type=int,
                        help='Release to compare with (default: release-version - 1)')
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--ftp-release-base-folder',
                        help='Folder containing the release_<N> folders (default: from the release config)')
    parser.add_argument('--private-config-xml-file', help='Default: maven settings_file from the release config')
    parser.add_argument('--config-profile', help='Default: maven environment from the release config')
    parser.add_argument('--top-n', type=int, default=20, help='Number of largest increases to list (default: 20)')
    parser.add_argument('--flagged-categories', nargs='+', default=list(default_flagged_categories),
                        help='RS categories for which a decrease is a discrepancy '
                             f'(default: {" ".join(default_flagged_categories)})')
    parser.add_argument('--skip-db', action='store_true', help='Only compare the files published on the FTP')
    args = parser.parse_args()

    load_config()
    logging_config.add_stdout_handler()
    previous_release_version = args.previous_release_version or args.release_version - 1
    results = compare_releases(
        release_version=args.release_version,
        previous_release_version=previous_release_version,
        ftp_release_base_folder=args.ftp_release_base_folder or cfg.query('release', 'public_ftp_release_base_folder'),
        private_config_xml_file=args.private_config_xml_file or cfg.query('maven', 'settings_file'),
        config_profile=args.config_profile or cfg.query('maven', 'environment'),
        top_n=args.top_n,
        flagged_categories=tuple(args.flagged_categories),
        skip_db=args.skip_db,
    )
    report_path = write_report(args.output_dir, args.release_version, previous_release_version, results)
    nb_missing = sum(1 for row in results['missing_files'] if row[0] == MISSING)
    nb_decreases = sum(r['discrepancy'] for r in results['readme_changes'])
    logger.info(f'{nb_missing} missing files, {nb_decreases} decreases in README counts. Report: {report_path}')


if __name__ == '__main__':
    main()
