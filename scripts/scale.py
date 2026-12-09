"""Scale the rate density of Dupletsa et al.'s primordial black hole binaries by thinning their catalogue.

``PBHs.h5`` of Zenodo record 21682194 (``injections/``) is one year of mergers. Keeping each row independently with
probability ``f`` gives one year of mergers of the same population at ``f`` times its rate density: every
distribution (masses, spins, redshift, orientation) is unchanged, and the number of rows is binomial with mean ``f``
times the input's. The rows are drawn with a seeded generator, so the output is reproducible; rows keep their order
and every column of the input.

The output has the input's layout (one dataset per column) and records in its attributes the input's SHA-256, the
factor, the seed and the row counts; a JSON file beside it records the same, with the output's SHA-256.

Usage: uv run scripts/scale.py --input <PBHs.h5> --factor 0.43 --seed 20261209 --output <out.h5>
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

SOURCE = {
    "file": "PBHs.h5",
    "record": "https://zenodo.org/records/21682194",
    "member": "injections/PBHs.h5",
    "sha256": "eb65cdb18d73ce3f013e40133ab7849ad93b30819a87b9e2c77661fd2eb53e4d",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--factor", type=float, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0.0 < args.factor < 1.0:
        raise SystemExit(f"--factor must lie in (0, 1), got {args.factor}")
    if args.seed < 0:
        raise SystemExit(f"--seed must be non-negative, got {args.seed}")
    if sha256(args.input) != SOURCE["sha256"]:
        raise SystemExit(f"{args.input} is not {SOURCE['member']} of {SOURCE['record']} (sha256 {SOURCE['sha256']})")
    if args.output.exists():
        raise SystemExit(f"{args.output} exists; remove it first")

    with h5py.File(args.input, "r") as source:
        columns = {name: source[name][:] for name in source}
    lengths = {len(values) for values in columns.values()}
    if len(lengths) != 1:
        raise SystemExit(f"{args.input}: columns of different lengths {sorted(lengths)}")
    rows = lengths.pop()
    keep = np.random.default_rng(args.seed).random(rows) < args.factor

    record = {
        "source": SOURCE,
        "factor": args.factor,
        "seed": args.seed,
        "method": "each row kept independently with probability factor (numpy default_rng(seed).random(rows) < factor)",
        "rows_in": int(rows),
        "rows_out": int(keep.sum()),
        "numpy": np.__version__,
        "h5py": h5py.__version__,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.output, "w") as out:
        for name, values in columns.items():
            out.create_dataset(name, data=values[keep])
        for key, value in record.items():
            out.attrs[key] = json.dumps(value) if isinstance(value, dict) else value
    record["output"] = {"file": args.output.name, "sha256": sha256(args.output)}
    args.output.with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
