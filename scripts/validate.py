"""Check that a scaled PBH catalogue is the input population thinned at its factor.

Reads the input ``PBHs.h5`` (checked by SHA-256) and the scaled catalogue with its provenance JSON, and checks:

1. **Provenance.** The JSON names the input's SHA-256 and the output's, and the output file has that SHA-256.
2. **Rows.** Every row of the output is a row of the input, in order: regenerating the keep mask from the recorded
   seed and factor selects exactly the output's rows, column by column.
3. **Count.** The kept count is consistent with Binomial(n, f): its z-score.
4. **Distributions.** For every column, a two-sample Kolmogorov-Smirnov test of the kept rows against the dropped
   ones (independent samples of the same population when the thinning is independent of the row), and the
   relative difference of their means. With 19 columns, p-values are judged after a Holm correction at alpha = 0.01.

Usage: uv run scripts/validate.py --input <PBHs.h5> --output <scaled.h5>
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import ks_2samp

INPUT_SHA256 = "eb65cdb18d73ce3f013e40133ab7849ad93b30819a87b9e2c77661fd2eb53e4d"
ALPHA = 0.01


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    failures = []

    if sha256(args.input) != INPUT_SHA256:
        raise SystemExit(f"{args.input} is not the expected PBHs.h5 (sha256 {INPUT_SHA256})")
    record = json.loads(args.output.with_suffix(".json").read_text())
    out_sha = sha256(args.output)
    print(
        f"1. provenance: input sha256 {record['source']['sha256'] == INPUT_SHA256}, "
        f"output sha256 {out_sha} matches the record: {out_sha == record['output']['sha256']}"
    )
    if record["source"]["sha256"] != INPUT_SHA256 or out_sha != record["output"]["sha256"]:
        failures.append("provenance")

    with h5py.File(args.input, "r") as h:
        source = {name: h[name][:] for name in h}
    with h5py.File(args.output, "r") as h:
        scaled = {name: h[name][:] for name in h}
    n = len(next(iter(source.values())))
    f, seed = record["factor"], record["seed"]
    keep = np.random.default_rng(seed).random(n) < f
    same = set(source) == set(scaled) and all(np.array_equal(source[c][keep], scaled[c]) for c in source)
    print(
        f"2. rows: the keep mask from seed {seed} and factor {f} selects exactly the output's rows, "
        f"every column: {same}"
    )
    if not same:
        failures.append("rows")

    k = int(keep.sum())
    z = (k - n * f) / np.sqrt(n * f * (1 - f))
    print(f"3. count: kept {k} of {n} = {k / n:.6f}; Binomial(n, {f}) mean {n * f:.0f}, z = {z:+.2f}")
    if abs(z) > 4:
        failures.append("count")

    print("4. kept against dropped rows, per column (KS two-sample; Holm at alpha = 0.01 over the columns):")
    results = []
    for column in sorted(source):
        kept, dropped = source[column][keep], source[column][~keep]
        test = ks_2samp(kept, dropped)
        scale = np.std(source[column]) or 1.0
        results.append((column, test.statistic, test.pvalue, (kept.mean() - dropped.mean()) / scale))
    order = sorted(range(len(results)), key=lambda i: results[i][2])
    holm_reject = set()
    for rank, i in enumerate(order):
        if results[i][2] <= ALPHA / (len(results) - rank):
            holm_reject.add(i)
        else:
            break
    for i, (column, d, p, dmean) in enumerate(results):
        flag = "REJECT" if i in holm_reject else "ok"
        print(f"   {column:8s} D = {d:.5f}  p = {p:.3f}  (mean kept - dropped) / std = {dmean:+.5f}  {flag}")
    if holm_reject:
        failures.append("distributions")

    print("PASS" if not failures else f"FAIL: {', '.join(failures)}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
