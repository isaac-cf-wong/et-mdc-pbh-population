"""Merger-rate densities of the MDC-1 populations in GWTC-5.0's mass bins, and the PBH scale factor they allow.

GWTC-5.0 (arXiv:2605.27226, Table 2) gives 90% joint intervals for the merger-rate density in source-frame mass
bins: BNS (m1, m2 in [1, 2.5] Msun) and NSBH (m1 in [2.5, 200], m2 in [1, 2.5]) at z = 0, BBH (m1, m2 in
[2.5, 200]) at z = 0.2. For each population file this script counts the rows in each bin and fits
R(z) = R0 (1 + z)^k to them below z = 0.5 by Poisson maximum likelihood, every file read as one year of mergers.
For the NSBHs it also reads the rate curve the catalogue was drawn from.

It then gives, for each bin, the largest factor f by which the PBH rate density can be scaled so that the other
classes' rate plus f times the PBHs' stays inside GWTC-5.0's interval, and the sum at the factors asked for
(--factor, repeatable).

Usage: uv run scripts/gwtc5_bins.py --dupletsa <dir with PBHs.h5, BNSs.hdf5, BBHs.h5> --nsbh <nsbh h5>
           --nsbh-rate <nsbh rate csv> [--factor 0.43 ...]
"""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import h5py
import numpy as np
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM, Planck18
from scipy.optimize import minimize

#: The input files, by SHA-256: Zenodo record 21682194 (Dupletsa et al. 2026, injections/) and 24127546 (Iorio et al.
#: 2023 NSBHs, model F, alpha_CE = 1).
SHA256 = {
    "PBHs.h5": "eb65cdb18d73ce3f013e40133ab7849ad93b30819a87b9e2c77661fd2eb53e4d",
    "BNSs.hdf5": "643c30e213ef1e63df5f685719fcc4c3fcd2c876cedd64ad7c2b59e75e65895b",
    "BBHs.h5": "ee830ee8212f3c7109d2a08f52ffca58e6cd66ffd7fd5a06764009ee32d6d5fd",
    "nsbh_iorio2023_F_alpha1.h5": "91057e685e5298a9f3b5d5611d41f414e9e10fc25d50f777b285b0afd23c50ac",
    "nsbh_iorio2023_F_alpha1_rate.csv": "6c0c9c71ff86f19b54f0aaa3f60621465bf9c060c46e9e98f844234b7f5458fc",
}

#: GWTC-5.0 Table 2: bin, its mask on source-frame (m1 >= m2), the redshift its interval holds at, the interval.
BINS = {
    "BNS": (lambda m1, m2: (m1 >= 1) & (m1 <= 2.5) & (m2 >= 1) & (m2 <= 2.5), 0.0, (5.1, 154.7)),
    "NSBH": (lambda m1, m2: (m1 >= 2.5) & (m1 <= 200) & (m2 >= 1) & (m2 <= 2.5), 0.0, (6.7, 32.8)),
    "BBH": (lambda m1, m2: (m1 >= 2.5) & (m1 <= 200) & (m2 >= 2.5) & (m2 <= 200), 0.2, (27.5, 49.4)),
}
ZMAX = 0.5  # fit range
YEAR = 1.0  # every file is one year of mergers


def verified(path: Path) -> Path:
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != SHA256[path.name]:
        raise SystemExit(f"{path}: sha256 {digest} is not the expected {SHA256[path.name]}")
    return path


def read_flat(path: Path) -> dict:
    with h5py.File(path, "r") as h:
        return {k: h[k][:] for k in h if isinstance(h[k], h5py.Dataset)}


def read_pandas(path: Path) -> dict:
    with h5py.File(path, "r") as h:
        names = [s.decode() for s in h["df/block0_items"][:]]
        values = h["df/block0_values"][:]
    return {n: values[:, i] for i, n in enumerate(names)}


def fit_powerlaw(z: np.ndarray, cosmology) -> tuple[float, float, np.ndarray, int]:
    """Poisson ML fit of R(z) = R0 (1+z)^k to the events below ZMAX; returns R0, k, the covariance of (ln R0, k), n."""
    zz = np.linspace(0.0, ZMAX, 4000)
    w = cosmology.differential_comoving_volume(zz).to_value(u.Gpc**3 / u.sr) * 4 * np.pi / (1 + zz)
    zs = z[z < ZMAX]
    lz = np.log1p(zs)

    def nll(p):
        lr0, k = p
        return np.exp(lr0) * YEAR * np.trapezoid(w * (1 + zz) ** k, zz) - (zs.size * lr0 + k * lz.sum())

    start = [np.log(max(zs.size, 1) / (YEAR * np.trapezoid(w, zz))), 1.0]
    res = minimize(nll, start, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-9, maxiter=4000))
    h = 1e-4
    hess = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            ei, ej = np.eye(2)[i] * h, np.eye(2)[j] * h
            hess[i, j] = (nll(res.x + ei + ej) - nll(res.x + ei - ej) - nll(res.x - ei + ej) + nll(res.x - ei - ej)) / (
                4 * h * h
            )
    return float(np.exp(res.x[0])), float(res.x[1]), np.linalg.inv(hess), int(zs.size)


def rate_at(r0: float, k: float, cov: np.ndarray, z: float) -> tuple[float, float]:
    r = r0 * (1 + z) ** k
    g = np.array([1.0, np.log1p(z)])
    return r, r * float(np.sqrt(g @ cov @ g))


def binned(name: str, z, m1, m2, cosmology) -> dict:
    hi, lo = np.maximum(m1, m2), np.minimum(m1, m2)
    out = {}
    for label, (mask, zref, _) in BINS.items():
        sel = mask(hi, lo)
        if not sel.any():
            continue
        r0, k, cov, n = fit_powerlaw(z[sel], cosmology)
        r, err = rate_at(r0, k, cov, zref)
        out[label] = dict(
            n=int(sel.sum()), nfit=n, zlow=float(z[sel].min()), k=k, kerr=float(np.sqrt(cov[1, 1])), rate=r, err=err
        )
        print(
            f"  {name:22s} {label:4s} bin: {sel.sum():8d} a year, lowest z {z[sel].min():.3f}; "
            f"fit below z={ZMAX} (n={n}): R({zref:g}) = {r:6.2f} +- {err:5.2f}, "
            f"k = {k:5.2f} +- {np.sqrt(cov[1, 1]):.2f}"
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--dupletsa", type=Path, required=True)
    parser.add_argument("--nsbh", type=Path, required=True)
    parser.add_argument("--nsbh-rate", type=Path, required=True)
    parser.add_argument("--factor", type=float, action="append", default=[])
    args = parser.parse_args()

    print("Rates in GWTC-5.0's bins [Gpc^-3 yr^-1], each file one year of mergers, R0 (1+z)^k fitted below z = 0.5")
    pbh = read_flat(verified(args.dupletsa / "PBHs.h5"))
    bns = read_pandas(verified(args.dupletsa / "BNSs.hdf5"))
    mc, q, zb = bns["chirp_mass"], bns["mass_ratio"], bns["redshift"]
    m1b = mc * (1 + q) ** 0.2 / q**0.6 / (1 + zb)
    bbh = read_flat(verified(args.dupletsa / "BBHs.h5"))
    ns = read_flat(verified(args.nsbh))
    curve = np.loadtxt(verified(args.nsbh_rate), delimiter=",", skiprows=1)

    rates = {
        "PBH (Dupletsa)": binned("PBH (Dupletsa)", pbh["z"], pbh["m1_src"], pbh["m2_src"], Planck18),
        "BNS (Dupletsa)": binned("BNS (Dupletsa)", zb, m1b, q * m1b, Planck18),
        "BBH Pop I/II (Dupletsa)": binned("BBH Pop I/II (Dupletsa)", bbh["z"], bbh["m1_src"], bbh["m2_src"], Planck18),
        "NSBH (Iorio)": binned("NSBH (Iorio)", ns["z"], ns["m1_source"], ns["m2_source"], FlatLambdaCDM(67.66, 0.3111)),
    }
    # The NSBH catalogue was drawn from its rate curve, whose first point (z = 0.0075) is the local rate.
    nsbh_local = float(curve[0, 1])
    print(f"  NSBH (Iorio) rate curve at z = {curve[0, 0]:g}: {nsbh_local:.2f} (used at z = 0 in place of the fit)")

    print("\nThe largest PBH scale factor each bin allows (others + f x PBH <= GWTC-5.0's 90% upper bound)")
    for label, (_, zref, (low, high)) in BINS.items():
        if label not in rates["PBH (Dupletsa)"]:
            continue
        pbh_rate, pbh_err = rates["PBH (Dupletsa)"][label]["rate"], rates["PBH (Dupletsa)"][label]["err"]
        others = sum(r[label]["rate"] for name, r in rates.items() if name != "PBH (Dupletsa)" and label in r)
        if label == "NSBH":
            others = nsbh_local + sum(
                r[label]["rate"]
                for name, r in rates.items()
                if name not in ("PBH (Dupletsa)", "NSBH (Iorio)") and label in r
            )
        fmax = (high - others) / pbh_rate
        span = ((high - others) / (pbh_rate + pbh_err), (high - others) / (pbh_rate - pbh_err))
        print(
            f"  {label:4s} at z = {zref:g}: others {others:6.2f}, PBH {pbh_rate:6.2f} +- {pbh_err:5.2f}; "
            f"interval {low}-{high}; f <= {fmax:.3f} (PBH rate +- 1 sigma: {span[0]:.3f}-{span[1]:.3f})"
        )
        for f in args.factor:
            total = others + f * pbh_rate
            verdict = "inside" if low <= total <= high else "OUTSIDE"
            print(f"       f = {f:g}: sum {total:6.2f} +- {f * pbh_err:4.2f} ({verdict})")


if __name__ == "__main__":
    main()
