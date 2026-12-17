"""Write the comparison results as TSV files and a Markdown report."""
import csv
import os
from collections import defaultdict

from release_comparison.compare import EXPECTED, MISSING

# Maximum number of rows shown in one Markdown table, the TSV files always have all rows
max_markdown_rows = 100

missing_files_tsv = 'missing_files.tsv'
readme_changes_tsv = 'readme_count_changes.tsv'
readme_vs_db_tsv = 'readme_vs_db.tsv'
db_changes_tsv = {
    'taxonomy': 'db_taxonomy_changes.tsv',
    'assembly': 'db_assembly_changes.tsv',
    'taxonomy_assembly': 'db_taxonomy_assembly_changes.tsv',
    'rs_type_totals': 'db_rs_type_totals.tsv',
}
key_headers = {
    'readme': ['taxonomy', 'assembly'],
    'taxonomy': ['taxonomy'],
    'assembly': ['assembly'],
    'taxonomy_assembly': ['taxonomy', 'assembly'],
    'rs_type_totals': ['scope'],
}


def _fmt(value):
    if value is None:
        return '-'
    if isinstance(value, int):
        return f'{value:,}'
    return str(value)


def _fmt_diff(value):
    return f'{value:+,}' if isinstance(value, int) else _fmt(value)


def _key_values(key):
    return list(key) if isinstance(key, tuple) else [key]


def write_tsv(path, header, rows):
    with open(path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def _count_change_rows(rows):
    return [_key_values(r['key']) + [r['category'], r['previous'], r['current'], r['diff'], r['change'],
                                     'yes' if r['discrepancy'] else 'no'] for r in rows]


def _markdown_table(header, rows, tsv_name=None):
    if not rows:
        return '_None._\n'
    lines = ['| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
    for row in rows[:max_markdown_rows]:
        lines.append('| ' + ' | '.join(str(cell).replace('|', '\\|') for cell in row) + ' |')
    if len(rows) > max_markdown_rows:
        lines.append('')
        lines.append(f'_{len(rows) - max_markdown_rows} more rows'
                     + (f' in `{tsv_name}`' if tsv_name else '') + '._')
    return '\n'.join(lines) + '\n'


def _discrepancy_table(rows, key_header, tsv_name):
    discrepancies = [r for r in rows if r['discrepancy']]
    discrepancies.sort(key=lambda r: r['diff'])
    return _markdown_table(
        key_header + ['category', 'previous', 'current', 'diff', 'change'],
        [[str(v) for v in _key_values(r['key'])] + [r['category'], _fmt(r['previous']), _fmt(r['current']),
                                                      _fmt_diff(r['diff']), r['change']] for r in discrepancies],
        tsv_name)


def _totals_table(totals):
    return _markdown_table(
        ['category', 'previous', 'current', 'diff'],
        [[category, _fmt(prev), _fmt(curr), _fmt_diff(curr - prev)] for category, (prev, curr) in totals.items()])


def _highlights_section(title, highlights, key_header, key_label=None):
    key_label = key_label or (lambda key: ', '.join(str(v) for v in _key_values(key)))
    out = [f'### {title}\n', '**Totals**\n', _totals_table(highlights['totals']),
           f'\n**New ({len(highlights["new"])})**\n',
           _markdown_table(key_header + ['current RS'], [[key_label(k), _fmt(c)] for k, c in highlights['new']]),
           f'\n**Largest increases in current RS (top {len(highlights["top_increases"])})**\n',
           _markdown_table(key_header + ['previous', 'current', 'diff'],
                           [[key_label(k), _fmt(p), _fmt(c), _fmt_diff(d)]
                            for k, p, c, d in highlights['top_increases']])]
    if highlights['removed']:
        out += [f'\n**No longer present ({len(highlights["removed"])})**\n',
                _markdown_table(key_header, [[key_label(k)] for k in highlights['removed']])]
    return '\n'.join(out)


def write_report(output_dir, release_version, previous_release_version, results):
    """
    Write all TSV files and the Markdown report. `results` is the dict built by compare_releases.compare_releases.
    Returns the path to the Markdown report.
    """
    os.makedirs(output_dir, exist_ok=True)
    missing_files = results['missing_files']
    readme_changes = results['readme_changes']
    folders = results['species_folders']
    db_changes = results.get('db_changes')
    readme_vs_db = results.get('readme_vs_db')

    # TSV files
    write_tsv(os.path.join(output_dir, missing_files_tsv), ['status', 'path', 'description'], missing_files)
    readme_header = ['species_folder'] + key_headers['readme'] + ['category', f'release_{previous_release_version}',
                                                                   f'release_{release_version}', 'diff', 'change',
                                                                   'discrepancy']
    write_tsv(os.path.join(output_dir, readme_changes_tsv), readme_header,
              [[folders.get(change['key'], '')] + row
               for change, row in zip(readme_changes, _count_change_rows(readme_changes))])
    if db_changes is not None:
        for level, rows in db_changes.items():
            write_tsv(os.path.join(output_dir, db_changes_tsv[level]),
                      key_headers[level] + ['category', f'release_{previous_release_version}',
                                            f'release_{release_version}', 'diff', 'change', 'discrepancy'],
                      _count_change_rows(rows))
    if readme_vs_db is not None:
        write_tsv(os.path.join(output_dir, readme_vs_db_tsv),
                  key_headers['readme'] + ['category', 'readme', 'db', 'diff (readme - db)'],
                  [_key_values(r['key']) + [r['category'], r['readme'], r['db'], r['diff']] for r in readme_vs_db])

    # Markdown report
    missing = [r for r in missing_files if r[0] == MISSING]
    expected = [r for r in missing_files if r[0] == EXPECTED]
    readme_discrepancies = [r for r in readme_changes if r['discrepancy']]
    md = [f'# Release {release_version} compared with release {previous_release_version}\n',
          '## Summary\n',
          _markdown_table(['check', 'issues'], [
              [f'Files in release {previous_release_version} missing from release {release_version}', len(missing)],
              ['Files not republished on purpose (empty assemblies)', len(expected)],
              ['Decreases in README counts', len(readme_discrepancies)],
          ] + ([[f'Decreases in database counts ({level.replace("_", "/")})',
                 sum(r['discrepancy'] for r in rows)]
                for level, rows in db_changes.items() if level != 'rs_type_totals']
               if db_changes is not None else [['Database checks', 'skipped']])
            + ([['README counts different from database counts', len(readme_vs_db)]]
               if readme_vs_db is not None else [])),
          f'\nDecreases are flagged for the categories: {", ".join(results["flagged_categories"])}.\n',
          '## Discrepancies\n',
          f'### Missing files ({len(missing)})\n']
    by_species = defaultdict(list)
    for status, path, description in missing:
        parts = path.split(os.sep)
        by_species[parts[1] if len(parts) > 2 else parts[0]].append((path, description))
    if not missing:
        md.append('_None._\n')
    for group in sorted(by_species):
        md.append(f'**{group}**\n')
        md.append(_markdown_table(['path', 'description'], [[f'`{p}`', d] for p, d in by_species[group]],
                                  missing_files_tsv))
    md += [f'\n### Decreases in README_rs_ids_counts.txt ({len(readme_discrepancies)})\n',
           _discrepancy_table(readme_changes, key_headers['readme'], readme_changes_tsv)]
    if db_changes is not None:
        for level, rows in db_changes.items():
            if level == 'rs_type_totals':
                continue
            md += [f'\n### Decreases in database counts per {level.replace("_", "/")} '
                   f'({sum(r["discrepancy"] for r in rows)})\n',
                   _discrepancy_table(rows, key_headers[level], db_changes_tsv[level])]
    if readme_vs_db is not None:
        md += [f'\n### README counts different from database counts for release {release_version} '
               f'({len(readme_vs_db)})\n',
               _markdown_table(key_headers['readme'] + ['category', 'readme', 'db', 'diff (readme - db)'],
                               [[str(v) for v in _key_values(r['key'])] + [r['category'], _fmt(r['readme']),
                                                                             _fmt(r['db']), _fmt_diff(r['diff'])]
                                for r in readme_vs_db], readme_vs_db_tsv)]
    md += [f'\n### Not republished on purpose ({len(expected)})\n',
           'These assemblies had only empty data files in the previous release, so the publication skips them.\n',
           _markdown_table(['path', 'description'], [[f'`{p}`', d] for _, p, d in expected], missing_files_tsv),
           '\n## Highlights for the announcement\n']
    if results.get('rs_type_totals'):
        md += ['### Distinct RS per type (database)\n', _totals_table(results['rs_type_totals'])]
    for title, (highlights, key_header, key_label) in results['highlights'].items():
        md.append(_highlights_section(title, highlights, key_header, key_label))
    report_path = os.path.join(output_dir, f'release_{release_version}_comparison.md')
    with open(report_path, 'w') as f:
        f.write('\n'.join(md))
    return report_path
