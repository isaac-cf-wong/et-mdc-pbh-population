# PBH binaries for the ET MDC-1 production dataset

The primordial black hole (PBH) binaries of Dupletsa et al. (2026), [Zenodo record 21682194](https://zenodo.org/records/21682194) (`injections/PBHs.h5`), with their rate density scaled down so that, together with the dataset's NSBHs (Iorio et al. 2023, [Zenodo record 24127546](https://zenodo.org/records/24127546)), the merger-rate density in GWTC-5.0's NSBH mass bin stays inside its 90% interval.

## Scripts

- `scripts/gwtc5_bins.py` measures each population's merger-rate density in GWTC-5.0's mass bins (arXiv:2605.27226, Table 2) and the largest PBH scale factor each bin allows. Its output is in `results-gwtc5-bins.txt`.
- `scripts/scale.py` thins `PBHs.h5`: each row is kept independently with probability $f$, with a seeded generator, giving one year of mergers of the same population at $f$ times its rate density.
- `scripts/validate.py` checks a scaled catalogue against its input: provenance digests, the rows the seed selects, the kept count, and the distribution of every column. Its output for the deposited catalogue is in `results-validate.txt`.
- `scripts/assemble_deposit.sh` gathers the Zenodo deposit; `zenodo/` holds its README and metadata.

The catalogue is produced with $f = 0.40$ and seed 20261209 (the data owner's choice, 2026-12-09).

```sh
uv run --python 3.13 scripts/gwtc5_bins.py --dupletsa <injections dir> --nsbh nsbh_iorio2023_F_alpha1.h5 \
    --nsbh-rate nsbh_iorio2023_F_alpha1_rate.csv --factor 0.43 --factor 0.40
uv run --python 3.13 scripts/scale.py --input <injections dir>/PBHs.h5 --factor <f> --seed 20261209 --output out/PBHs.h5
```

Every input is checked against its SHA-256 before it is read.

## The scale factor

The NSBH bin ($m_1 \in [2.5, 200]$, $m_2 \in [1, 2.5]\,M_\odot$, source frame) is the only bin that constrains the factor. At $z = 0$:

- NSBHs: 20.5 $\mathrm{Gpc^{-3}\,yr^{-1}}$ (the rate curve the catalogue was drawn from);
- PBHs in the bin: $30.1 \pm 4.4$ from a fit of $R_0 (1+z)^k$ below $z = 0.5$, extrapolated below the lowest PBH in the bin ($z = 0.107$);
- GWTC-5.0's 90% joint interval: 6.7–32.8.

The sum reaches 32.8 at $f = 0.409$ (0.356–0.479 for the PBH rate $\pm 1\sigma$). The BNS and BBH bins allow $f \le 1.4$ and $f \le 7.2$.
