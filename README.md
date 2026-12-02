# eva-release-automation
Automation code for the EVA RS Release

## Pre-requisites
Install release automation python module and dependencies:
```bash
pip install -e /path/to/eva-accession/eva-accession-release-automation
```


## Usage
The release automation script `run_release_for_species.py` has the following parameters:
* **common-release-properties-file:** Path to yaml config file, see below
* **taxonomy-id:** Taxonomy to release

You also need to set `PYTHONPATH=/path/to/eva-accession/eva-accession-release-automation/run_release_in_embassy`.


### Config template
```yaml
private-config-xml-file:
profile:

release-version:
release-folder:
public-ftp-release-base-folder:
release-species-inventory-table:

release-jar-path:

bgzip-path:
bcftools-path:
vcf-sort-script-path:
vcf-validator-path:
assembly-checker-path:
count-ids-script-path:
python3-path:

nextflow-binary-path:
nextflow-config-path:
```

## Compare a release with the previous one
After publishing a release to the FTP, compare it with the previous release to find discrepancies and the
numbers to use in the release announcement:
```bash
python -m release_comparison.compare_releases --release-version 10 --output-dir release_10_comparison
```
It compares:
* the files published on the FTP: files present in the previous release and missing from the new one.
  Files from assemblies whose data files were all empty in the previous release are reported as `EXPECTED`,
  because the publication skips these assemblies on purpose.
* the counts in `README_rs_ids_counts.txt` (and `README_unmapped_rs_ids_count.txt`) between the two releases.
* the counts in the `eva_stats` tables between the two releases, per taxonomy, assembly and taxonomy/assembly.
* the README counts of the new release with the `eva_stats` counts for the same release.

A decrease in the `current`, `merged` or `deprecated` counts is reported as a discrepancy
(change with `--flagged-categories`). The FTP folder, maven settings file and profile default to the values in the
release config, and can be set with `--ftp-release-base-folder`, `--private-config-xml-file` and `--config-profile`.
Use `--skip-db` to only compare the files.

The output directory contains `release_<N>_comparison.md` (summary, discrepancies, highlights for the announcement)
and TSV files with all the rows: `missing_files.tsv`, `readme_count_changes.tsv`, `readme_vs_db.tsv`,
`db_taxonomy_changes.tsv`, `db_assembly_changes.tsv`, `db_taxonomy_assembly_changes.tsv` and `db_rs_type_totals.tsv`.
