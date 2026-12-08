#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
ligplot2d examples/8X3X.cif.gz --ligand ENO --chain A \
  --smiles "OC(=O)C(O)=Cc1ccc(O)cc1" --style combined -o examples/demo/8X3X_ENO_demo.svg
