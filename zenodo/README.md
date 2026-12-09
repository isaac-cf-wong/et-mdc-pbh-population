# One year of primordial black hole binary mergers at 0.43 times the rate of Dupletsa et al. (2026)

`PBHs_rate_x0.43.h5` holds one year of mergers of primordial black hole (PBH) binaries, as observed from Earth: 825,678 mergers. It is the PBH population of Dupletsa et al. (2026), `injections/PBHs.h5` of [Zenodo record 21682194](https://doi.org/10.5281/zenodo.21682194) (1,920,000 mergers a year), with its merger-rate density multiplied by 0.43.

## How it was made

Each row of `PBHs.h5` is kept independently with probability $f = 0.43$, drawn with NumPy's `default_rng(20261209)` (`scale.py`; seed 20261209). Thinning a catalogue this way keeps every distribution of the population (masses, spins, redshift, sky position and orientation) and scales its rate density by $f$. The rows keep their order and every column of the input, unchanged.

`PBHs_rate_x0.43.json` records the input's SHA-256, the factor, the seed, the row counts and the output's SHA-256. Running `scale.py` again with the same input, factor and seed gives the same file, byte for byte.

## Why 0.43

The factor keeps the dataset's merger-rate density inside the GWTC-5.0 90% intervals of the LIGO–Virgo–KAGRA population analysis (arXiv:2605.27226, Table 2) when these PBHs are combined with the black hole–neutron star (NSBH) mergers of Iorio et al. (2023), [Zenodo record 24127546](https://doi.org/10.5281/zenodo.24127546). It is the factor the PBH population's author proposed for this purpose. The numbers below are from `gwtc5_bins.py`, output in `results-gwtc5-bins.txt`, in units of $\mathrm{Gpc^{-3}\,yr^{-1}}$.

**The PBH rate's redshift dependence.** The population's merger-rate density grows with redshift as $t_H^{-34/37}$, $t_H$ the age of the Universe, with a local rate of 89 over all masses (Dupletsa et al., Sec. 3.1). The catalogue follows it: fitting the amplitude of that shape to all its rows gives $89.2 \pm 0.2$ (below $z = 5$; 88.8–90.0 for fits below $z = 0.5$ to 2). The share of PBHs in each GWTC-5.0 mass bin varies little with redshift, so each bin follows nearly the same shape. In the NSBH bin it lies between 0.257 and 0.277 from $z = 0$ to above 30, lowest below $z = 0.5$ ($0.257 \pm 0.008$). The fit below $z = 1.5$ described next is dominated by redshifts where the share is about 0.276, so it may slightly overestimate the bin's rate at $z = 0$: the true margin to the upper bound is, if anything, larger than stated.

**The NSBH bin** ($m_1 \in [2.5, 200]\,M_\odot$, $m_2 \in [1, 2.5]\,M_\odot$, source frame, $z = 0$) is the only bin that limits the factor:

- the NSBHs: 20.5 (the rate curve their catalogue was drawn from);
- the unscaled PBHs: $24.1 \pm 0.2$, the shape's amplitude fitted to the PBHs in the bin below $z = 1.5$ (89 times the bin's share gives 24.3, or 22.9–24.6 over the share's range by redshift);
- GWTC-5.0's interval: 6.7–32.8.

The sum stays inside the interval up to $f = 0.51$. At $f = 0.43$ it is $30.9$, 1.9 below the upper bound. The BNS bin ($z = 0$) allows $f \le 1.38$ and the BBH bin ($z = 0.2$) $f \le 4.9$; at $f = 0.43$ their sums are 127.4 (interval 5.1–154.7) and 33.8 (27.5–49.4).

**Sensitivity to the estimator.** The PBHs nearest to us in the NSBH bin lie at $z = 0.107$, so every value at $z = 0$ is an extrapolation by an assumed redshift dependence. Estimators that do not use the population's own shape give higher rates, and at $f = 0.43$ put the sum above the bound:

| Estimator of the unscaled PBH rate at $z = 0$          | Rate             | Largest $f$ | Sum at $f = 0.43$ |
| ------------------------------------------------------ | ---------------- | ----------- | ----------------- |
| Population's shape, fitted below $z = 1.5$ (the basis) | $24.1 \pm 0.2$   | 0.51        | 30.9              |
| 89 times the share in the bin                          | 24.3 (22.9–24.6) | 0.51        | 31.0              |
| Free power law $R_0 (1+z)^k$, fitted below $z = 0.5$   | $30.1 \pm 4.4$   | 0.41        | 33.4              |
| Constant rate, below $z = 0.5$                         | $31.9 \pm 1.2$   | 0.39        | 34.2              |
| Constant rate, shell $z = 0.1$–$0.2$ (67 events)       | $35.7 \pm 4.4$   | 0.34        | 35.9              |
| Constant rate, shell $z = 0.2$–$0.3$ (143 events)      | $33.7 \pm 2.8$   | 0.37        | 35.0              |

The constant-rate estimators assume a rate flat in redshift, against the population's model and against the catalogue above $z = 0.4$. The free power law, fitted to the 726 PBHs in the bin below $z = 0.5$, lies $1.3\sigma$ above the shape's value. The lowest shells hold few events and sit 1–2 standard deviations high.

## Checks

`validate.py` (output in `results-validate.txt`) checks that:

- the provenance digests match;
- the recorded seed and factor select exactly the file's rows, column by column;
- the kept count is consistent with Binomial(1,920,000, 0.43): 825,678, $z = +0.11$;
- the kept rows are distributed as the dropped ones, column by column (two-sample Kolmogorov–Smirnov tests, none rejected at $\alpha = 0.01$ after a Holm correction).

## Columns

The columns, names and units are those of `PBHs.h5`, documented in the README of Zenodo record 21682194:

- `m1_src`, `m2_src`: source-frame component masses [$M_\odot$], $m_1 > m_2$;
- `Mc`: detector-frame chirp mass [$M_\odot$];
- `eta`: symmetric mass ratio;
- `z`: redshift;
- `dL`: luminosity distance [Gpc], Planck 2018 cosmology;
- `theta`, `phi`: polar angle and right ascension of the source [rad];
- `thetaJN`: angle between the line of sight and the total angular momentum [rad];
- `psi`, `Phicoal`: polarisation angle and orbital phase at coalescence [rad];
- `tGPS`: coalescence time at the geocentre, GPS [s];
- `tcoal`: local mean sidereal time computed from `tGPS` (Dupletsa et al.'s README gives no unit or location);
- `chi1`, `chi2`: dimensionless spin magnitudes;
- `tilt1`, `tilt2`, `phi12`, `phiJL`: spin angles [rad].

## Reproducing

With [uv](https://docs.astral.sh/uv/), from this record's files and the two Zenodo records above:

```sh
uv run --python 3.13 scale.py --input injections/PBHs.h5 --factor 0.43 --seed 20261209 --output PBHs_rate_x0.43.h5
uv run --python 3.13 validate.py --input injections/PBHs.h5 --output PBHs_rate_x0.43.h5
uv run --python 3.13 gwtc5_bins.py --dupletsa injections --nsbh nsbh_iorio2023_F_alpha1.h5 \
    --nsbh-rate nsbh_iorio2023_F_alpha1_rate.csv --factor 0.43
```

`pyproject.toml` and `uv.lock` pin the environment. The scripts are those of commit `@COMMIT@` of the repository that produced this record.
