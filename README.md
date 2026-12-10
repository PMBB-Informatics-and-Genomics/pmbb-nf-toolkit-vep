# VEP

[![CI](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep/actions/workflows/ci.yml/badge.svg)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25072356.svg)](https://doi.org/10.5281/zenodo.25072356)

## Overview

A Nextflow DSL2 pipeline that annotates variants with [Ensembl VEP](https://www.ensembl.org/vep) 113, offline from a local cache. The input is a set of sites VCFs split into chunks (usually one per chromosome). Each enabled plugin (`--everything`, LOFTEE, CADD, dbNSFP/REVEL, SpliceAI, gnomAD, AlphaMissense, ClinVar) runs as its own VEP job per chunk. The pipeline then joins the plugin outputs of each chunk into one table, one row per variant and feature, and merges the chunks into batches. Optionally it turns each batch into BRaVa variant annotations (pLoF, damaging missense, other missense, synonymous) and a SAIGE gene-based group file. Toolkit category: annotation.

## Quick start

```bash
nextflow run PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep -r vX.Y.Z -profile docker -params-file params.yaml
```

`params.yaml`:

```yaml
input_directory: /path/to/vcfs              # chromosome_1.info.vcf.gz, chromosome_2.info.vcf.gz, ...
input_prefix: chromosome_
input_suffix: .info.vcf.gz
chunks_file: /path/to/chromosome_list.txt   # 1, 2, ... one per line
batches_file: /path/to/batches.tsv          # optional: batch<TAB>chunk
vep_cache: /path/to/vep_cache               # holds homo_sapiens/113_GRCh38/
fasta: /path/to/Homo_sapiens.GRCh38.fa.gz   # + .fai (+ .gzi when bgzipped)
plugins_config_file: /path/to/vep_plugins.yaml
make_group_files: true
outdir: results
```

The test profile ([`conf/test.config`](conf/test.config), [`tests/data/vep_plugins.test.yaml`](tests/data/vep_plugins.test.yaml)) is a complete working example.

## Installation

- [Nextflow](https://www.nextflow.io/) >= 24.04.3
- Docker or Singularity/Apptainer. The container image is `pennbiobank/vep:<version>`; the version matches the pipeline release tag. It is built on `ensemblorg/ensembl-vep:release_113.4` and adds samtools, LOFTEE (grch38 branch, commit `a46b502`) in `/opt/loftee`, and Python 3 with pandas and PyYAML. The other plugins are the VEP_plugins release/113 copies in `/plugins`.
- A VEP cache for release 113 and a matching reference FASTA. They are not in the image. Download them once, for example with VEP's `INSTALL.pl -a cf -s homo_sapiens -y GRCh38` or from `https://ftp.ensembl.org/pub/release-113/variation/indexed_vep_cache/`, and pass the cache directory (or its `.tar.gz`) as `--vep_cache`.
- Data files for the plugins you enable (CADD, dbNSFP, SpliceAI, ...), from their own providers. Check each one's licence.

## Inputs

- **Sites VCFs** (`--input_directory`, `--input_prefix`, `--input_suffix`): one VCF per chunk, named `<input_prefix><chunk><input_suffix>`. Only CHROM, POS, ID, REF and ALT are used; genotypes are not needed. `chr`-prefixed and bare chromosome names both work.
- **Chunks** (`--chunks_file`): one chunk name per line. Each chunk is annotated separately; per-chunk outputs are named `<input_prefix><chunk>.*`.
- **Batches** (`--batches_file`, optional): `batch<TAB>chunk`, one row per chunk, no header. The chunks of a batch are merged into one table. Without it, each chunk is its own batch.
- **VEP cache and FASTA** (`--vep_cache`, `--fasta`): a release 113 cache (`<vep_cache>/homo_sapiens/113_GRCh38/`) or its `.tar.gz`, which is unpacked first. The FASTA is plain or bgzipped, with `.fai` (and `.gzi`) next to it; VEP needs it for `--hgvs`.
- **Plugins** (`--plugins_config_file`): a YAML with one entry per VEP run. Start from [`assets/vep_plugins.yaml`](assets/vep_plugins.yaml), which lists every supported plugin, its command and its data files. For each plugin:
  - `enabled`: run it or not.
  - `command`: the VEP options for this run, with `${NAME}` placeholders.
  - `files`: data files the plugin reads. Each is staged into the task, so it works under Docker and Singularity, and `${NAME}` becomes its staged path. Give a list to stage index files with the data file: the first entry is the one `${NAME}` points at. Local paths or URLs.
  - `variables`: plain strings put into `command` (field lists, options).

  The order of the plugins is the precedence for columns that several runs report (the first non-missing value wins). `column_sources` picks a plugin for a column instead. `group_files` sets the BRaVa rules (see Outputs).

## Parameters

<!-- params:start -->
### Input

Sites VCFs split into chunks (e.g. one per chromosome). The file for chunk C is input_directory/input_prefix + C + input_suffix.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--input_directory` | string |  | yes | Directory (or URL) holding the input VCFs. |
| `--input_prefix` | string | `chromosome_` |  | File name before the chunk name, e.g. chromosome_ for chromosome_1.info.vcf.gz. Also the prefix of every per-chunk output. |
| `--input_suffix` | string | `.info.vcf.gz` |  | File name after the chunk name. |
| `--chunks_file` | string |  | yes | Text file with one chunk name per line (e.g. 1, 2, ... 22). Blank lines and lines starting with # are skipped. |
| `--batches_file` | string |  |  | Tab-separated batch<TAB>chunk, one row per chunk, no header: chunks of a batch are merged into results_byBatch/<batch>.vep_annotations.tsv. Default: one batch per chunk, named by the chunk. |

### VEP

Cache, reference and plugins. VEP runs offline from the cache with --hgvs and --tab.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--vep_cache` | string |  | yes | VEP cache: the directory that holds <species>/<cache_version>_<assembly>/ (passed as --dir_cache), or a .tar.gz of it, which is unpacked first. |
| `--cache_version` | integer | `113` |  | VEP cache version (--cache_version). Must match the VEP release in the image (113). |
| `--species` | string | `homo_sapiens` |  | Species (--species). |
| `--assembly` | string | `GRCh38` |  | Genome assembly (--assembly). |
| `--fasta` | string |  | yes | Reference FASTA for --fasta (needed by --hgvs). bgzipped or plain; fasta.fai (and fasta.gzi when bgzipped) must sit next to it. chr-prefixed or bare contig names both work. |
| `--plugins_config_file` | string | `${projectDir}/assets/vep_plugins.yaml` |  | Plugins YAML: which plugins run, their commands and data files, column precedence (column_sources) and the group-file rules (group_files). See assets/vep_plugins.yaml. |
| `--buffer_size` | integer | `5000` |  | Variants VEP reads into memory at a time (--buffer_size). |
| `--vep_extra_args` | string | `""` |  | Extra VEP options added to every run, e.g. --pick or --check_existing. |

### Group files

BRaVa annotations and SAIGE group files from the merged batches. The rules are the group_files: section of the plugins YAML.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--make_group_files` | boolean | `false` |  | Write <batch>.brava_annotations.tsv, <batch>.saige_group_file.txt and <batch>.dropped_genes.txt for every batch. Needs the everything, loftee, dbnsfp, cadd and spliceai columns for the full rule set. |

### Output

Where results go.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--outdir` | string | `results` |  | Output directory. |
| `--publish_dir_mode` | string | `copy` |  | How results are published to outdir. |
<!-- params:end -->

## Outputs

All under `--outdir`. The columns are in [`docs/outputs.json`](docs/outputs.json).

| Path | What |
|---|---|
| `results_byChunk_byPlugin/<prefix><chunk>.<plugin>.tsv` | Raw VEP tab output of one plugin run on one chunk. |
| `results_byChunk/<prefix><chunk>.vep_annotations.tsv` | The plugin outputs of a chunk joined on variant, allele and feature; shared columns collapsed by plugin order and `column_sources`. |
| `results_byBatch/<batch>.vep_annotations.tsv` | The chunk tables of a batch, concatenated and sorted by chromosome, position, gene and feature, with `chromosome` and `bp_location` columns added. |
| `results_byBatch_groupFiles/<batch>.brava_annotations.tsv` | With `--make_group_files`: one row per variant and gene with its BRaVa label (`pLoF`, `damaging_missense`, `other_missense`, `synonymous`) and the scores behind it. |
| `results_byBatch_groupFiles/<batch>.saige_group_file.txt` | With `--make_group_files`: SAIGE group file, a `var` and an `anno` row per gene. |
| `results_byBatch_groupFiles/<batch>.dropped_genes.txt` | With `--make_group_files`: genes with no MANE Select or canonical transcript row, which are left out. |
| `pipeline_report.html`, `pipeline_timeline.html` | Nextflow run report and timeline. |

BRaVa labels, per variant and gene, use the MANE Select transcript row (or the canonical row when a gene has no MANE Select) of protein-coding genes: `pLoF` for LOFTEE HC calls (splice-only HC calls need SpliceAI >= 0.2), `damaging_missense` for missense-type consequences with REVEL >= 0.773, CADD PHRED >= 28.1 or SpliceAI >= 0.2, and for LOFTEE LC calls, `other_missense` for other missense-type and splice consequences, and `synonymous` for synonymous variants with SpliceAI < 0.2. Variants with gnomAD exome AF above 0.01 get no label. Every threshold, column name and consequence list is a key under `group_files:` in the plugins YAML. The full rule set needs the `everything`, `loftee`, `dbnsfp`, `cadd` and `spliceai` runs; a missing score column only means its rule never matches.

Every run also writes `manifest.json` to the output directory. It records the pipeline name and version, the I/O standard version, the start time, the parameters used and a list of the output files. Its format is defined by [`manifest.schema.json`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/manifest.schema.json).

## Profiles and platforms

- `docker`, `singularity`: run every task in `pennbiobank/vep:<version>`.
- `slurm`, `lsf`: generic executors with no queue or account; set those in your own config (`-c`).
- `test`: the CI test data, read by URL (needs network).

Tested on: local Docker (`platforms_tested` in [`toolkit.yml`](toolkit.yml)).

Resources come from the nf-core labels in [`conf/base.config`](conf/base.config). VEP runs are `process_medium` (4 CPUs, 16 GB) and use `--fork` with the task's CPUs; the join, merge and group-file steps are `process_high` (32 GB). Raise them in your own config for whole-exome or whole-genome chunks.

## Testing

```bash
nf-test test --tag core                                       # end-to-end test on the test profile
nextflow run . -profile test,docker --outdir results          # the same run by hand
nextflow run . -profile test -stub-run --outdir /tmp/stub     # stub run
python -m pytest                                              # unit tests for bin/
```

The test data are public release assets of [`pmbb-nf-toolkit-test-data`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data), read by URL. See [`tests/README.md`](tests/README.md).

## Upgrading

From the legacy `pmbb-nf-toolkit-vep` (versions before v1.0.0, now archived as `pmbb-nf-toolkit-vep-legacy`):

- This repository replaced the legacy one under the same name at v1.0.0. Nextflow keeps the old history in its cache, so run `nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep` once before `nextflow run ... -r v1.0.0`.
- If you ran `nextflow pull` before dropping, the pull fails and leaves merge conflicts in Nextflow's copy; after that every command, `nextflow drop` included, stops with "Project config file is malformed". Delete the copy and run again: `rm -rf ~/.nextflow/assets/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep` (or under `$NXF_HOME/assets/` if you set it).
- Pin a release with `-r vX.Y.Z`. The legacy tags remain in `pmbb-nf-toolkit-vep-legacy`.

Changes from the `geno_pheno_workbench` VEP pipeline:

| Old | Now |
|---|---|
| `--output_directory` | `--outdir` |
| `--vep_data_directory`, `--vep_sif`, `--download_vep_cache` | `--vep_cache` (a directory or `.tar.gz`); the container comes from the profile; download the cache once yourself |
| `ref_fasta:` in the plugins YAML | `--fasta` |
| plugin data under `variables:` with `${vep_data_directory}` | plugin data under `files:` with full paths (staged into each task) |
| `--cpu` | VEP `--fork` uses the task's CPUs (`process_medium`) |
| `--python` | removed; the image has Python 3 |
| LOFTEE from `<vep_data>/Plugins` and `loftee_GRCh38` | LOFTEE from the image: `--dir_plugins /opt/loftee`, `loftee_path:/opt/loftee` |

The pipeline stops with a message if it gets a renamed parameter. Output folder names and file names are unchanged.

If this pipeline was moved to a new repository or reset (a "swap") and you previously pulled it with Nextflow, the cached copy may be stale. Clear it before running again:

```bash
nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep
```

## Citation

Cite the DOI [10.5281/zenodo.25072356](https://doi.org/10.5281/zenodo.25072356) (it covers all versions; each release also has its own DOI on Zenodo); see [CITATION.cff](CITATION.cff). Also cite Ensembl VEP (McLaren et al., Genome Biology 2016) and the plugins and data sources you enable.

## Changelog

See [CHANGELOG.md](CHANGELOG.md) and the [GitHub releases](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-vep/releases).
