# pmbb-nf-toolkit-vep

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image.
- Image works under Singularity: tools on the image's ENV PATH (no entrypoint/activation), `procps` installed, and `docker/smoke.sh` checks every tool and package (CONVENTIONS.md, Image rule).
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (all: `nf-test test`)
- README tables: `python3 <actions>/actions/readme-tables/schema_to_md.py`
- Scrub: `pre-commit run --all-files`

## PRs
- Title is a Conventional Commit; use `!` for anything VERSIONING.md calls MAJOR.
- Update README prose in the same PR as behaviour/param changes.

## Pipeline notes
- One VEP run per chunk x enabled plugin (RUN_VEP_PLUGIN), joined per chunk (bin/combine_plugin_results.py), merged per batch (bin/vep_chunks_to_batches.py), then optional group files (bin/make_group_files.py).
- The plugins YAML is parsed in main.nf (`readPluginsConfig`): data files listed under a plugin's `files:` are staged into `plugin_data/` and `${NAME}` points there. Never pass host paths straight into the VEP command; they are not mounted under Docker/Singularity.
- Image = `ensemblorg/ensembl-vep:release_113.4` + samtools (LOFTEE's ancestral check is skipped silently without it) + LOFTEE grch38 a46b502 in /opt/loftee + Python 3 (pandas, PyYAML). Cache version must stay 113 to match the image.
- `make_group_files.py` with default `group_files:` keys reproduces the workbench output byte for byte (checked on the core test output, 2026-12-09). Keep it that way unless a PR says otherwise.
- Test data are release assets of pmbb-nf-toolkit-test-data read by URL (conf/test.config, tests/data/vep_plugins.test.yaml); see tests/README.md. CADD/dbNSFP/SpliceAI test files hold fabricated scores.
