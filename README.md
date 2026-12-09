# PBH binaries for the ET MDC-1 production dataset

The primordial black hole (PBH) binaries of Dupletsa et al. (2026), [Zenodo record 21682194](https://zenodo.org/records/21682194) (`injections/PBHs.h5`), with their rate density scaled down so that, together with the dataset's NSBHs (Iorio et al. 2023, [Zenodo record 24127546](https://zenodo.org/records/24127546)), the merger-rate density in GWTC-5.0's NSBH mass bin stays inside its 90% interval.

## Scripts

- `scripts/gwtc5_bins.py` measures each population's merger-rate density in GWTC-5.0's mass bins (arXiv:2605.27226, Table 2) and the largest PBH scale factor each bin allows. Its output is in `results-gwtc5-bins.txt`.
- `scripts/scale.py` thins `PBHs.h5`: each row is kept independently with probability $f$, with a seeded generator, giving one year of mergers of the same population at $f$ times its rate density.
- `scripts/validate.py` checks a scaled catalogue against its input: provenance digests, the rows the seed selects, the kept count, and the distribution of every column. Its output for the deposited catalogue is in `results-validate.txt`.
- `scripts/assemble_deposit.sh` gathers the Zenodo deposit; `zenodo/` holds its README and metadata.

```sh
uv run --python 3.13 scripts/gwtc5_bins.py --dupletsa <injections dir> --nsbh nsbh_iorio2023_F_alpha1.h5 \
    --nsbh-rate nsbh_iorio2023_F_alpha1_rate.csv --factor 0.43
uv run --python 3.13 scripts/scale.py --input <injections dir>/PBHs.h5 --factor 0.43 --seed 20261209 --output out/PBHs.h5
```

Every input is checked against its SHA-256 before it is read.

## The scale factor

The catalogue is produced with $f = 0.43$ and seed 20261209 (the data owner's choice, 2026-12-09; the factor the PBH population's author proposed).

The NSBH bin ($m_1 \in [2.5, 200]$, $m_2 \in [1, 2.5]\,M_\odot$, source frame) is the only bin that constrains the factor. At $z = 0$:

- NSBHs: 20.5 $\mathrm{Gpc^{-3}\,yr^{-1}}$ (the rate curve the catalogue was drawn from);
- PBHs in the bin: $24.1 \pm 0.2$, from the population model's redshift dependence ($t_H^{-34/37}$, Dupletsa et al. Sec. 3.1), whose amplitude the catalogue reproduces over all masses (89.2 against the paper's 89). The PBHs' share in the bin varies between 0.257 and 0.277 with redshift, lowest below $z = 0.5$, so the fit, dominated by higher redshifts, may slightly overestimate the rate at $z = 0$ and the margin to the bound is, if anything, larger;
- GWTC-5.0's 90% joint interval: 6.7–32.8.

The sum reaches 32.8 at $f = 0.51$; at $f = 0.43$ it is 30.9. The lowest PBH in the bin lies at $z = 0.107$, so the value at $z = 0$ is an extrapolation; estimators that assume another redshift dependence (a free power law, a constant rate) give 30–36 and put the sum at 0.43 above the bound. `results-gwtc5-bins.txt` lists them, and `zenodo/README.md` explains the choice.
