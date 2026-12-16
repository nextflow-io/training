#!/usr/bin/env bash
set -e

# nextflow-training.vsix is built by docker-devcontainer.yml
install -D -m 644 "$(dirname "$0")/nextflow-training.vsix" /usr/local/share/nextflow-training/nextflow-training.vsix
