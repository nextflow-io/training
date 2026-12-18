#!/usr/bin/env bash
set -euo pipefail

# Install Apptainer (Singularity)
apt-get update --quiet
apt-get install -y --no-install-recommends software-properties-common
add-apt-repository -y ppa:apptainer/ppa
apt-get update --quiet

apt-get install -y apptainer

apt-get clean
rm -rf /var/lib/apt/lists/*
