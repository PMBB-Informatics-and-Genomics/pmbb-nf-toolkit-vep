#!/bin/sh
# Image smoke test (actions CONVENTIONS.md, Image rule): every tool and Python package the
# pipeline uses must load. Runs at build time and in CI without the entrypoint, as a non-root
# user, the way Singularity runs tasks.
set -eu
ps --version >/dev/null   # Nextflow task metrics
bash --version >/dev/null
vep --help 2>&1 | grep -Eq 'ensembl-vep +: 113'
samtools --version | head -1
tabix --version | head -1
bgzip --version | head -1
tar --version | head -1
python --version
python -c "import pandas, numpy, yaml; print('pandas', pandas.__version__, 'numpy', numpy.__version__, 'yaml', yaml.__version__)"
# Plugin code: VEP_plugins in /plugins, LOFTEE in /opt/loftee (its helper scripts load from PERL5LIB)
test -f /plugins/CADD.pm && test -f /plugins/dbNSFP.pm && test -f /plugins/SpliceAI.pm
test -f /opt/loftee/LoF.pm
perl -e 'require "utr_splice.pl"; require "gerp_dist.pl"; require "splice_site_scan.pl"'
perl -MBio::DB::BigFile -MDBD::SQLite -e 1   # LOFTEE GERP bigWig and PhyloCSF sqlite readers
echo "smoke ok"
