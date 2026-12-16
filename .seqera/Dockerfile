# Seqera Studios image for the Nextflow training.
# Tooling mirrors .devcontainer/ (keep versions in sync).
ARG CONNECT_CLIENT_VERSION=0.16.0

FROM public.cr.seqera.io/platform/connect-client:${CONNECT_CLIENT_VERSION} AS connect
FROM mambaorg/micromamba:2.10.0 AS micromamba

FROM ubuntu:26.04

ARG CONNECT_CLIENT_VERSION
ARG TARGETARCH
LABEL io.seqera.connect.version="${CONNECT_CLIENT_VERSION}" \
    org.opencontainers.image.source=https://github.com/nextflow-io/training

ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    HOME=/workspace \
    SHELL=bash \
    EDITOR=code \
    VISUAL=code \
    GIT_EDITOR="code --wait" \
    VSCODE_ROOT=/home/.vscode \
    MAMBA_ROOT_PREFIX=/opt/conda \
    NXF_VER=26.10.7 \
    NXF_EDGE=0 \
    NXF_SYNTAX_PARSER=v2
ENV PATH=${VSCODE_ROOT}/bin/remote-cli:${PATH}

RUN apt-get update --yes \
    && apt-get install --yes --no-install-recommends \
        ca-certificates curl git libatomic1 openjdk-21-jre-headless tree \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# Nextflow uses micromamba for `conda` directives (see nextflow.config)
COPY --from=micromamba /bin/micromamba /usr/local/bin/micromamba

RUN cd /usr/local/bin \
    && curl -fsSL https://get.nextflow.io | bash \
    && curl -fsSL https://get.nf-test.com | bash \
    && nextflow -version
COPY nextflow.config /workspace/.nextflow/config

RUN --mount=from=ghcr.io/astral-sh/uv:0.13.16,source=/uv,target=/usr/local/bin/uv \
    UV_TOOL_DIR=/opt/uv/tools UV_TOOL_BIN_DIR=/usr/local/bin \
    UV_PYTHON_INSTALL_DIR=/opt/uv/python UV_NO_CACHE=1 \
    sh -c 'uv tool install --python 3.13 prek \
        && uv tool install --python 3.13 nf-core==4.1.0 \
        && ln -s "$(uv python find 3.13)" /usr/local/bin/python3 \
        && ln -s python3 /usr/local/bin/python'

# At least engines.vscode in vscode-extension/package.json
ARG VSCODE_RELEASE=v1.105.1
RUN ARCH=$([ "$TARGETARCH" = arm64 ] && echo arm64 || echo x64) \
    && curl -fsSL "https://github.com/gitpod-io/openvscode-server/releases/download/openvscode-server-${VSCODE_RELEASE}/openvscode-server-${VSCODE_RELEASE}-linux-${ARCH}.tar.gz" \
        | tar -xz -C /home \
    && mv /home/openvscode-server-* ${VSCODE_ROOT} \
    && cp ${VSCODE_ROOT}/bin/remote-cli/openvscode-server ${VSCODE_ROOT}/bin/remote-cli/code \
    && ${VSCODE_ROOT}/bin/openvscode-server --install-extension nextflow.nextflow

# Built by docker-studios.yml: npm run package in vscode-extension/
COPY nextflow-training.vsix /tmp/
RUN ${VSCODE_ROOT}/bin/openvscode-server --install-extension /tmp/nextflow-training.vsix \
    && rm /tmp/nextflow-training.vsix
COPY settings.json /workspace/.openvscode-server/data/Machine/settings.json

COPY --from=connect /usr/bin/connect-client /usr/bin/connect-client
RUN connect-client --install --with-docker \
    && connect-client --setToolIdentifier vscode

COPY init /init

# Last, so content changes only rebuild this layer.
# TRAINING_SHA busts the cache when the branch moves.
ARG TRAINING_REPO=nextflow-io/training
ARG TRAINING_REF=master
ARG TRAINING_SHA
# Sample sheets and lessons use Codespaces paths (/workspaces/training)
RUN git clone --depth 1 --branch "$TRAINING_REF" "https://github.com/${TRAINING_REPO}.git" /workspace/training \
    && mkdir -p /workspaces && ln -s /workspace/training /workspaces/training

WORKDIR /workspace/training
ENTRYPOINT ["/usr/bin/connect-client", "--entrypoint"]
CMD ["/usr/bin/bash", "-c", "/init"]
