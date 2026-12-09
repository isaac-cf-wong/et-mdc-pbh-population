"""Draw the scaled PBH catalogue's mass distributions and its merger-rate density in GWTC-5.0's NSBH bin.

Four panels, each a check a reader can make by eye:

(a), (b) The source-frame primary and secondary masses of the scaled catalogue, against the input's histogram
    times the factor: the counts the thinning is expected to keep. Each bin of the catalogue scatters binomially
    about that expectation, so the two agree within that scatter (the script prints each bin's pull) and visibly
    part only in bins holding a handful of mergers.
(c) The scaled catalogue in the (m1, m2) plane, with the boundaries of GWTC-5.0's BNS, NSBH and BBH mass bins
    (arXiv:2605.27226, Table 2, as ``gwtc5_bins.BOUNDS`` holds them), so one sees which PBHs each bin holds; the
    script prints each bin's share and the share in none.
(d) The merger-rate density in the NSBH bin against redshift: the scaled catalogue's PBHs in redshift shells; the
    population model's t_H^(-34/37) curve, fitted below z = 1.5 as ``gwtc5_bins.py`` fits it, times the factor; the
    NSBHs' rate curve (Iorio et al. 2023); their sum; and GWTC-5.0's 90% interval, which holds at z = 0.

Every input is checked by SHA-256. The script prints the values the panels show.

Usage: uv run scripts/figure.py --input <PBHs.h5> --scaled <PBHs_rate_x0.43.h5> --nsbh-rate <nsbh rate csv>
           --output figures/pbh-catalogue.png
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gwtc5_bins as g  # noqa: E402

#: The scaled catalogue this figure is drawn for, and its provenance record: Zenodo record 25008073.
SCALED_SHA256 = "846be86cab9e9289f8fb5ec0ce0050f1c0de81bda8e2d9be8ae66ae17e184431"
PROVENANCE_SHA256 = "ec464472264df3098ca7f9508aeac4569676d6f089c184496350ebe71e0c15b0"

#: Colours (categorical slots validated for colour-vision deficiency and a white surface); every series also carries
#: a line style and a legend entry, so none is told apart by colour alone.
PBH, NSBH, INK, MUTED, GRID = "#257de0", "#f47230", "#1f1f1f", "#6b6b6b", "#e6e5e0"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def masses(d: dict) -> tuple[np.ndarray, np.ndarray]:
    return np.maximum(d["m1_src"], d["m2_src"]), np.minimum(d["m1_src"], d["m2_src"])


def style(ax) -> None:
    ax.tick_params(labelsize=8, colors=MUTED, length=2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c3c2b7")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--scaled", type=Path, required=True)
    parser.add_argument("--nsbh-rate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    source = g.read_flat(g.verified(args.input))
    if sha256(args.scaled) != SCALED_SHA256:
        raise SystemExit(f"{args.scaled} is not the published catalogue (sha256 {SCALED_SHA256})")
    scaled = g.read_flat(args.scaled)
    provenance = args.scaled.with_suffix(".json")
    if sha256(provenance) != PROVENANCE_SHA256:
        raise SystemExit(f"{provenance} is not the published provenance record (sha256 {PROVENANCE_SHA256})")
    factor = float(json.loads(provenance.read_text())["factor"])
    curve = np.loadtxt(g.verified(args.nsbh_rate), delimiter=",", skiprows=1)

    fig, axes = plt.subplots(2, 2, figsize=(10, 8.2))
    (ax_m1, ax_m2), (ax_plane, ax_rate) = axes

    # (a), (b): the masses, scaled catalogue against factor x input.
    edges = np.logspace(-2, 3, 61)
    m1_in, m2_in = masses(source)
    m1_out, m2_out = masses(scaled)
    print(f"rows: input {m1_in.size}, scaled {m1_out.size} (factor {factor:g})")
    for ax, m_in, m_out, label in ((ax_m1, m1_in, m1_out, "m_1"), (ax_m2, m2_in, m2_out, "m_2")):
        n_in, _ = np.histogram(m_in, edges)
        n_out, _ = np.histogram(m_out, edges)
        ax.stairs(factor * n_in, edges, color=MUTED, lw=1.6, ls=(0, (4, 2)), label=f"input × {factor:g}")
        ax.stairs(n_out, edges, color=PBH, lw=2, label="scaled catalogue")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(rf"Source-frame ${label}$ [$M_\odot$]", fontsize=9, color=MUTED)
        ax.set_ylabel("Mergers a year, per bin", fontsize=9, color=MUTED)
        ax.legend(fontsize=8, frameon=False, loc="lower center")
        style(ax)
        filled = n_in > 0
        ratio = n_out[filled] / (factor * n_in[filled])
        pull = (n_out[filled] - factor * n_in[filled]) / np.sqrt(factor * (1 - factor) * n_in[filled])
        print(
            f"{label}: scaled / (factor x input) per bin {ratio.min():.3f}-{ratio.max():.3f}; "
            f"binomial pulls {pull.min():+.2f} to {pull.max():+.2f} over {filled.sum()} bins"
        )
    ax_m1.set_title("(a) Primary mass", fontsize=10, loc="left")
    ax_m2.set_title("(b) Secondary mass", fontsize=10, loc="left")

    # (c): the (m1, m2) plane with GWTC-5.0's bins.
    hist = ax_plane.hist2d(m1_out, m2_out, bins=[np.logspace(-2, 3, 81)] * 2, norm=LogNorm(), cmap="Blues")
    cbar = fig.colorbar(hist[3], ax=ax_plane, pad=0.02)
    cbar.set_label("Mergers a year, per cell", fontsize=8, color=MUTED)
    cbar.ax.tick_params(labelsize=7, colors=MUTED)
    boxes = {name: (*ranges[0], *ranges[1]) for name, (ranges, _, _) in g.BOUNDS.items()}
    for name, (x0, x1, y0, y1) in boxes.items():
        ax_plane.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color=INK, lw=1.2)
        ax_plane.text(
            np.sqrt(x0 * x1),
            np.sqrt(y0 * y1),
            name,
            fontsize=8,
            color=INK,
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8),
        )
    hi, lo = masses(scaled)
    shares = {name: float(g.BINS[name][0](hi, lo).mean()) for name in boxes}
    print(
        "share of the scaled catalogue in each GWTC-5.0 bin: "
        + ", ".join(f"{k} {v:.4f}" for k, v in shares.items())
        + f"; in none {1 - sum(shares.values()):.4f}"
    )
    ax_plane.set_xscale("log")
    ax_plane.set_yscale("log")
    ax_plane.set_xlabel(r"Source-frame $m_1$ [$M_\odot$]", fontsize=9, color=MUTED)
    ax_plane.set_ylabel(r"Source-frame $m_2$ [$M_\odot$]", fontsize=9, color=MUTED)
    ax_plane.set_title("(c) Scaled catalogue and GWTC-5.0's mass bins", fontsize=10, loc="left")
    style(ax_plane)
    ax_plane.grid(False)

    # (d): the NSBH bin's rate against redshift.
    z_all_in = source["z"]
    inbin_in = g.BINS["NSBH"][0](*masses(source))
    r0, err, _ = g.fit_amplitude(z_all_in[inbin_in], g.model_shape, 0.0, g.ZMAX_MODEL)
    zz = np.linspace(0, 1.0, 201)
    pbh_curve = factor * r0 * g.model_shape(zz)
    nsbh_curve = np.interp(zz, curve[:, 0], curve[:, 1])
    nsbh_curve[zz < curve[0, 0]] = curve[0, 1]  # its first point (z = 0.0075) is the local rate
    low, high = g.BINS["NSBH"][2]

    z_out = scaled["z"][g.BINS["NSBH"][0](hi, lo)]
    shell_edges = np.round(np.arange(0.1, 1.001, 0.1), 2)
    centres, rates, errors = [], [], []
    for a, b in zip(shell_edges[:-1], shell_edges[1:], strict=True):
        n = int(((z_out >= a) & (z_out < b)).sum())
        zq, w = g.volume_weight(a, b)
        volume = np.trapezoid(w, zq)
        centres.append(0.5 * (a + b))
        rates.append(n / volume)
        errors.append(np.sqrt(n) / volume)
    ax_rate.plot([0, 0], [low, high], color=MUTED, lw=7, solid_capstyle="butt", clip_on=False, zorder=4)
    ax_rate.annotate(
        "GWTC-5.0's 90% interval,\nat z = 0",
        (0.005, low + 1.5),
        xytext=(0.05, 3.0),
        fontsize=8,
        color=MUTED,
        arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8),
    )
    ax_rate.plot(zz, pbh_curve, color=PBH, lw=2, label=rf"PBHs × {factor:g}: model $t_H^{{-34/37}}$")
    ax_rate.errorbar(
        centres,
        rates,
        errors,
        fmt="o",
        ms=5,
        color=PBH,
        mec="white",
        mew=1,
        elinewidth=1.2,
        label="PBHs, scaled catalogue (shells)",
    )
    ax_rate.plot(zz, nsbh_curve, color=NSBH, lw=2, ls=(0, (5, 2)), label="NSBHs (Iorio et al. 2023)")
    ax_rate.plot(zz, pbh_curve + nsbh_curve, color=INK, lw=2.2, label="Sum")
    ax_rate.set_xlim(0, 1.0)
    ax_rate.set_ylim(0, 85)  # room above the sum curve for the legend
    ax_rate.set_xlabel("Redshift $z$", fontsize=9, color=MUTED)
    ax_rate.set_ylabel(r"Rate density in the NSBH bin [$\mathrm{Gpc^{-3}\,yr^{-1}}$]", fontsize=9, color=MUTED)
    ax_rate.set_title("(d) GWTC-5.0's NSBH bin", fontsize=10, loc="left")
    ax_rate.legend(fontsize=8, frameon=True, facecolor="white", edgecolor="none", framealpha=0.9, loc="upper left")
    style(ax_rate)
    print(
        f"NSBH bin at z = 0: PBH model {r0:.2f} x {factor:g} = {factor * r0:.2f}; NSBH {curve[0, 1]:.2f}; "
        f"sum {factor * r0 + curve[0, 1]:.2f}; GWTC-5.0 interval {low}-{high}"
    )
    print(
        "scaled catalogue's NSBH-bin shells: "
        + "; ".join(
            f"z {c - 0.05:.1f}-{c + 0.05:.1f}: {r:.1f} +- {e:.1f}"
            for c, r, e in zip(centres, rates, errors, strict=True)
        )
    )

    fig.tight_layout()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=150, metadata={"Software": None})


if __name__ == "__main__":
    main()
