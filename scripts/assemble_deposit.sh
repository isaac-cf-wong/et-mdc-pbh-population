#!/usr/bin/env bash
# Assemble the Zenodo deposit: the catalogue and its provenance record, the scripts, their output, the README and
# the environment. Usage: scripts/assemble_deposit.sh <catalogue .h5> <deposit dir>
set -euo pipefail
catalogue=$1
deposit=$2
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$deposit"
cp "$catalogue" "${catalogue%.h5}.json" "$deposit/"
cp "$root"/scripts/{scale,validate,gwtc5_bins}.py "$deposit/"
cp "$root"/results-gwtc5-bins.txt "$root"/results-validate.txt "$root"/pyproject.toml "$root"/uv.lock "$deposit/"
# The deposit names the commit its scripts come from: stamped here, since no file can hold its own commit.
if [ -n "$(git -C "$root" status --porcelain)" ]; then
    echo "the repository has uncommitted changes: commit them first" >&2
    exit 1
fi
commit=$(git -C "$root" rev-parse HEAD)
sed "s/@COMMIT@/$commit/g" "$root"/zenodo/README.md > "$deposit/README.md"
sed "s/@COMMIT@/$commit/g" "$root"/zenodo/metadata.json > "$deposit/zenodo-metadata.json"
(cd "$deposit" && sha256sum -- * > SHA256SUMS)
cat "$deposit/SHA256SUMS"
