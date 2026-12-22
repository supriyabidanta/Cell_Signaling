#!/usr/bin/env bash
# Download the kidney dataset from CELLxGENE.
# Usage: ./fetch_data.sh <h5ad link> <rds link>
#
# CELLxGENE download links expire, so they cannot be stored here. Open the
# dataset on https://cellxgene.cziscience.com, choose Download, and copy the
# link for each format.
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <h5ad link> <rds link>" >&2
  exit 1
fi

mkdir -p Signaling/Data
curl --fail --location -o Signaling/Data/local.h5ad "$1"
curl --fail --location -o Signaling/Data/local.rds "$2"
