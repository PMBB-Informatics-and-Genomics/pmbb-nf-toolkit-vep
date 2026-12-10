# Build context is docker/ only (CI builds it with `docker build docker/`). Never COPY pipeline
# code here: Nextflow stages bin/ itself.
#
# Ensembl VEP 113 (matches the release 113 cache) plus what the pipeline adds:
#   - samtools: LOFTEE calls `samtools faidx` for its ancestral-allele check and silently skips
#     the check when samtools is missing (the official VEP image has none).
#   - LOFTEE (grch38 branch, pinned commit) in /opt/loftee; the loftee plugin command uses
#     `--dir_plugins /opt/loftee`. The other plugins (CADD, dbNSFP, SpliceAI, ...) are the
#     VEP_plugins release/113 copies the official image ships in /plugins.
#   - Python 3 with pandas and PyYAML for bin/ (combine, merge, group files).
FROM ensemblorg/ensembl-vep:release_113.4

ARG LOFTEE_COMMIT=a46b502a68c812c8ae0c5a5721c0603fe81cae8d

USER root
COPY requirements.txt /tmp/requirements.txt
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ca-certificates \
        curl \
        procps \
        python3 \
        python3-pip \
        python-is-python3 \
        samtools \
    && python3 -m pip install --no-cache-dir -r /tmp/requirements.txt \
    && curl -fsSL "https://github.com/konradjk/loftee/archive/${LOFTEE_COMMIT}.tar.gz" | tar -xz -C /opt \
    && mv "/opt/loftee-${LOFTEE_COMMIT}" /opt/loftee \
    && chmod -R a+rX /opt/loftee \
    && apt-get purge -y python3-pip curl && apt-get autoremove -y \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /root/.cache

# Tools must be on the image's own PATH and PERL5LIB: Singularity/Apptainer runs tasks as the
# calling user without the entrypoint (CONVENTIONS.md, Image rule). /opt/loftee holds LOFTEE's
# helper .pl files, which its LoF.pm loads from @INC.
ENV PATH=/opt/vep/src/ensembl-vep:/usr/local/bin:/usr/bin:/bin:$PATH \
    PERL5LIB=/opt/loftee:$PERL5LIB \
    PYTHONDONTWRITEBYTECODE=1

USER vep

# Smoke test, last. Exec form, so it runs with only the image's ENV, the way Singularity does;
# the shared CI runs it again without the entrypoint, as a non-root user.
COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]

# Build (context is docker/):
#   docker build -t pennbiobank/vep:<version> docker/
