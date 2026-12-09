"""Merger-rate densities of the MDC-1 populations in GWTC-5.0's mass bins, and the PBH scale factor they allow.

GWTC-5.0 (arXiv:2605.27226, Table 2) gives 90% joint intervals for the merger-rate density in source-frame mass
bins: BNS (m1, m2 in [1, 2.5] Msun) and NSBH (m1 in [2.5, 200], m2 in [1, 2.5]) at z = 0, BBH (m1, m2 in
[2.5, 200]) at z = 0.2. For each population file this script counts the rows in each bin and fits
R(z) = R0 (1 + z)^k to them below z = 0.5 by Poisson maximum likelihood, every file read as one year of mergers.
For the NSBHs it also reads the rate curve the catalogue was drawn from.

The PBHs' rate at a bin's redshift is taken from their population model (Dupletsa et al. 2026, Sec. 3.1): the
merger-rate density of PBH binaries formed in the early Universe grows as t_H^(-34/37), t_H the age of the Universe,
with a local rate of 89 Gpc^-3 yr^-1 over all masses. The script checks that the catalogue follows that shape and
normalisation over all masses, and how much the share of PBHs in each bin varies with redshift, then fits the
shape's amplitude to each bin's PBHs below z = 1.5. The PBHs nearest to us in the NSBH bin lie at z = 0.107, so
every estimate at z = 0 rests on the redshift dependence it assumes; the script also prints the NSBH bin's PBH rate
under other estimators (free power law, constant rate) as the sensitivity to that choice.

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

#: GWTC-5.0 Table 2: each bin's source-frame mass ranges, ((m1 low, m1 high), (m2 low, m2 high)) in Msun, m1 >= m2,
#: the redshift its interval holds at, and its 90% joint interval in Gpc^-3 yr^-1. The masks below and the figure's
#: boxes are both built from these ranges.
BOUNDS = {
    "BNS": (((1.0, 2.5), (1.0, 2.5)), 0.0, (5.1, 154.7)),
    "NSBH": (((2.5, 200.0), (1.0, 2.5)), 0.0, (6.7, 32.8)),
    "BBH": (((2.5, 200.0), (2.5, 200.0)), 0.2, (27.5, 49.4)),
}


def _mask(ranges):
    (m1_low, m1_high), (m2_low, m2_high) = ranges
    return lambda m1, m2: (m1 >= m1_low) & (m1 <= m1_high) & (m2 >= m2_low) & (m2 <= m2_high)


#: Bin name -> (mask on source-frame (m1, m2) with m1 >= m2, the redshift its interval holds at, the interval).
BINS = {name: (_mask(ranges), zref, interval) for name, (ranges, zref, interval) in BOUNDS.items()}
ZMAX = 0.5  # range of the free power-law fit
ZMAX_MODEL = 1.5  # range of the fit of the PBH model's shape to one bin
PBH_LOCAL_RATE_PAPER = 89.0  # Dupletsa et al. 2026, Sec. 3.1: R_PBH(z = 0) over m1, m2 in [1e-2, 1e3] Msun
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


def model_shape(z):
    """The PBH model's redshift dependence, R(z) / R(0) = (t_H(z) / t_H(0))^(-34/37), Planck 2018."""
    return (Planck18.age(z).value / Planck18.age(0).value) ** (-34 / 37)


def volume_weight(z0: float, z1: float, n: int = 6000) -> tuple[np.ndarray, np.ndarray]:
    """Redshifts and dVc/dz / (1 + z) in Gpc^3 over [z0, z1], Planck 2018."""
    zz = np.linspace(z0, z1, n)
    return zz, Planck18.differential_comoving_volume(zz).to_value(u.Gpc**3 / u.sr) * 4 * np.pi / (1 + zz)


def fit_amplitude(z: np.ndarray, shape, z0: float, z1: float) -> tuple[float, float, int]:
    """Poisson ML amplitude of R(z) = R0 shape(z) from the events in [z0, z1): R0 = n / integral, error R0 / sqrt(n)."""
    zz, w = volume_weight(z0, z1)
    n = int(((z >= z0) & (z < z1)).sum())
    r0 = n / (YEAR * np.trapezoid(w * shape(zz), zz))
    return r0, r0 / np.sqrt(max(n, 1)), n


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

    print("\nThe PBH model, R(z) = R0 (t_H(z) / t_H(0))^(-34/37), against the catalogue")
    zp = pbh["z"]
    hi, lo = np.maximum(pbh["m1_src"], pbh["m2_src"]), np.minimum(pbh["m1_src"], pbh["m2_src"])
    for z1 in (0.5, 1.0, 2.0, 5.0):
        r0, err, n = fit_amplitude(zp, model_shape, 0.0, z1)
        print(f"  all masses, below z = {z1:g} (n = {n}): R0 = {r0:6.2f} +- {err:4.2f}; paper {PBH_LOCAL_RATE_PAPER:g}")
    model, share_range = {}, {}
    for label, (mask, zref, _) in BINS.items():
        inbin = mask(hi, lo)
        shares, values = [], []
        for z0, z1 in ((0.0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 5.0), (5.0, 30.0), (30.0, np.inf)):
            sel = (zp >= z0) & (zp < z1)
            p = inbin[sel].mean()
            values.append(p)
            shares.append(f"{z0:g}-{z1:g}: {p:.4f} +- {np.sqrt(p * (1 - p) / sel.sum()):.4f}")
        r0, err, n = fit_amplitude(zp[inbin], model_shape, 0.0, ZMAX_MODEL)
        model[label] = (r0 * model_shape(zref), err * model_shape(zref))
        share = inbin.mean()
        share_range[label] = (min(values), max(values))
        print(f"  {label:4s} bin: share of PBHs by redshift {'; '.join(shares)}")
        print(
            f"       shape fitted below z = {ZMAX_MODEL:g} (n = {n}): R({zref:g}) = {model[label][0]:6.2f} +- "
            f"{model[label][1]:4.2f}; paper's 89 x overall share {share:.4f} x shape: "
            f"{PBH_LOCAL_RATE_PAPER * share * model_shape(zref):6.2f}"
        )

    others = {}
    for label in BINS:
        others[label] = sum(r[label]["rate"] for name, r in rates.items() if name != "PBH (Dupletsa)" and label in r)
    # The NSBHs' local rate is the rate curve their catalogue was drawn from, not the fit to the catalogue.
    others["NSBH"] += nsbh_local - rates["NSBH (Iorio)"]["NSBH"]["rate"]

    print("\nThe largest PBH scale factor each bin allows (others + f x PBH model rate <= GWTC-5.0's 90% upper bound)")
    for label, (_, zref, (low, high)) in BINS.items():
        pbh_rate, pbh_err = model[label]
        fmax = (high - others[label]) / pbh_rate
        print(
            f"  {label:4s} at z = {zref:g}: others {others[label]:6.2f}, PBH {pbh_rate:6.2f} +- {pbh_err:4.2f}; "
            f"interval {low}-{high}; f <= {fmax:.3f}"
        )
        for f in args.factor:
            total = others[label] + f * pbh_rate
            verdict = "inside" if low <= total <= high else "OUTSIDE"
            print(f"       f = {f:g}: sum {total:6.2f} +- {f * pbh_err:4.2f} ({verdict}, margin {high - total:+.2f})")

    print("\nSensitivity: the NSBH bin's PBH rate at z = 0 under other estimators (the lowest PBH in the bin is at")
    zlow = rates["PBH (Dupletsa)"]["NSBH"]["zlow"]
    print(f"z = {zlow:.3f}, so each extrapolates by the redshift dependence it assumes)")
    z_nsbh = zp[BINS["NSBH"][0](hi, lo)]
    flat = lambda zz: np.ones_like(zz)  # noqa: E731 - a constant rate
    free = rates["PBH (Dupletsa)"]["NSBH"]
    estimators = [
        (f"PBH model shape, below z = {ZMAX_MODEL:g} (the basis)", *model["NSBH"]),
        (f"free power law, below z = {ZMAX:g}", free["rate"], free["err"]),
    ]
    for z0, z1, what in (
        (0.0, 0.5, "constant rate, below z = 0.5"),
        (0.1, 0.2, "constant rate, shell z = 0.1-0.2"),
        (0.2, 0.3, "constant rate, shell z = 0.2-0.3"),
    ):
        r0, err, _ = fit_amplitude(z_nsbh, flat, z0, z1)
        estimators.append((what, r0, err))
    rows = [(what, rate, f"+- {err:4.2f}") for what, rate, err in estimators]
    # The paper's local rate times the bin's share: its spread is the share's variation with redshift, not a
    # statistical error, so it is printed as the range the lowest and highest share give.
    low_share, high_share = share_range["NSBH"]
    span = f"({PBH_LOCAL_RATE_PAPER * low_share:5.2f}-{PBH_LOCAL_RATE_PAPER * high_share:5.2f} over the share's range)"
    rows.insert(1, ("paper's 89 x share in the bin", PBH_LOCAL_RATE_PAPER * (z_nsbh.size / zp.size), span))
    for what, rate, spread in rows:
        sums = ", ".join(f"f = {f:g}: {others['NSBH'] + f * rate:5.2f}" for f in args.factor)
        fmax = (BINS["NSBH"][2][1] - others["NSBH"]) / rate
        print(f"  {what:44s} {rate:6.2f} {spread}; f <= {fmax:.3f}; sum {sums}")


if __name__ == "__main__":
    main()
