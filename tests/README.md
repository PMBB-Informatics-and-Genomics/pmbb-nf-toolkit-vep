# Tests

| Layer | Command | Runs in CI |
|---|---|---|
| Unit tests for `bin/` (pytest, 27 tests) | `python -m pytest` | every PR (`pytest: true`) |
| Pipeline test, `core` tag: five chunks x five plugins (everything, LOFTEE, CADD, dbNSFP, SpliceAI), two batches, group files | `nf-test test --tag core` | every PR |
| Pipeline test, untagged (extended): no batches file, everything only, no group files | `nf-test test` | by hand / `extended-tests` label |
| Stub run | `nextflow run . -profile test -stub-run --outdir /tmp/stub` | every PR |

The `core` test checks that every input record reaches a batch table, that the CADD, REVEL, SpliceAI, gnomAD and LOFTEE (HC and LC) columns are filled, that all four BRaVa labels occur, and snapshots the batch tables and group files (`main.nf.test.snap`). The raw per-plugin tables are not snapshotted: VEP writes the run time into their header.

## Test data feasibility (OVERHAUL_PLAN §7a)

| Item | Value |
|---|---|
| Dataset | Release assets of [`pmbb-nf-toolkit-test-data`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data), read by URL from `conf/test.config` and `tests/data/vep_plugins.test.yaml`: `syn-vep-input-v1` (SYN_VEP_INPUT_VCF: five sites-only VCFs `chromosome_{1,2,10,19,22}.info.vcf.gz`, 4,527 records in panel regions R1-R7, and `chromosome_list.txt`), `ref-vep-cache-v1` (REF_VEP_CACHE: Ensembl 113 GRCh38 indexed cache cut to R1-R7), `ref-grch38-fasta-v1` (REF_GRCH38_FASTA: chr-prefixed GRCh38, N outside the panel), `ref-vep-loftee-v1` (REF_VEP_LOFTEE: GERP bigWig, ancestral FASTA, `loftee.sql`), `syn-vep-plugin-outputs-v1` (SYN_VEP_PLUGIN_OUTPUTS: CADD, dbNSFP 4.9a and SpliceAI stand-in files in the real formats). In this repo: `tests/data/batches.tsv` (two batches of chunks) and `tests/data/vep_plugins.test.yaml`. |
| Source and licence | Sites: 1000 Genomes 30x (IGSR, open) and ClinVar P/LP (NCBI, public domain); nothing derived from PMBB. Cache, FASTA, GERP and ancestral sequence: Ensembl 113 (no restrictions; gnomAD frequencies CC0). CADD/dbNSFP/SpliceAI files: fabricated scores on real coordinates (MIT, see the dataset's NOTICE.txt), since the real files are not redistributable. `loftee.sql` has real Ensembl exons with synthetic PhyloCSF scores. Provenance: each dataset's `PROVENANCE.md` in the test-data repo. |
| Size | About 185 MB downloaded per run: cache 96 MB, LOFTEE data 76 MB, FASTA 15 MB, input and plugin files under 1 MB. |
| CI runtime | `core` nf-test about 50 s locally with Docker (VEP tasks 2-9 s each); stub run about 30 s. CI adds the image build and the downloads. |
| §7a option used | Option 2 (toy references cut to the shared R1-R7 panel), shared datasets in `pmbb-nf-toolkit-test-data`. |

The legacy workbench test VCFs (PMBB exome sites) are not used or copied; `syn-vep-input-v1` replaces them. The real-data case (`chromosome_everything`, on the LPC) lives in the private `pmbb-nf-toolkit-site` repo.
