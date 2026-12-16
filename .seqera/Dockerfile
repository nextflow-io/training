# Seqera Studios image for the Nextflow training.
# Built and pushed by .github/workflows/docker-studios.yml; used by studio-config.yaml.
FROM public.cr.seqera.io/platform/data-studio-vscode:1.105.1-0.16
LABEL org.opencontainers.image.source=https://github.com/nextflow-io/training

COPY environment.yaml /tmp/environment.yaml
RUN micromamba install -y -n base -f /tmp/environment.yaml \
    && micromamba clean -a -y \
    && rm /tmp/environment.yaml

ENV PATH=/opt/conda/bin:$PATH
