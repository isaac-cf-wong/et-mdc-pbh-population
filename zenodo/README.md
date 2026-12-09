# One year of primordial black hole binary mergers at 0.40 times the rate of Dupletsa et al. (2026)

`PBHs_rate_x0.40.h5` holds one year of mergers of primordial black hole (PBH) binaries, as observed from Earth: 768,201 mergers. It is the PBH population of Dupletsa et al. (2026), `injections/PBHs.h5` of [Zenodo record 21682194](https://doi.org/10.5281/zenodo.21682194) (1,920,000 mergers a year), with its merger-rate density multiplied by 0.40.

## How it was made

Each row of `PBHs.h5` is kept independently with probability $f = 0.40$, drawn with NumPy's `default_rng(20261209)` (`scale.py`). Thinning a catalogue this way keeps every distribution of the population (masses, spins, redshift, sky position and orientation) and scales its rate density by $f$. The rows keep their order and every column of the input, unchanged.

`PBHs_rate_x0.40.json` records the input's SHA-256, the factor, the seed, the row counts and the output's SHA-256. Running `scale.py` again with the same input, factor and seed gives the same file, byte for byte.

## Why 0.40

The factor keeps the dataset's merger-rate density inside the GWTC-5.0 90% intervals of the LIGO–Virgo–KAGRA population analysis (arXiv:2605.27226, Table 2), when these PBHs are combined with the black hole–neutron star (NSBH) mergers of Iorio et al. (2023), [Zenodo record 24127546](https://doi.org/10.5281/zenodo.24127546).

Only GWTC-5.0's NSBH mass bin ($m_1 \in [2.5, 200]\,M_\odot$, $m_2 \in [1, 2.5]\,M_\odot$, source frame, $z = 0$) limits the factor. In units of $\mathrm{Gpc^{-3}\,yr^{-1}}$ (`gwtc5_bins.py`, output in `results-gwtc5-bins.txt`):

- the NSBHs: 20.5;
- the unscaled PBHs: $30.1 \pm 4.4$, from a Poisson fit of $R_0 (1+z)^k$ to the PBHs in the bin below $z = 0.5$. The lowest PBH in the bin lies at $z = 0.107$, so the value at $z = 0$ is extrapolated;
- GWTC-5.0's interval: 6.7–32.8.

The sum stays inside the interval up to $f = 0.409$ (0.356–0.479 for the PBH rate $\pm 1\sigma$). At $f = 0.40$ it is $32.5 \pm 1.8$. The BNS bin ($z = 0$) allows $f \le 1.4$ and the BBH bin ($z = 0.2$) $f \le 7.2$.

## Checks

`validate.py` (output in `results-validate.txt`) checks that:

- the provenance digests match;
- the recorded seed and factor select exactly the file's rows, column by column;
- the kept count is consistent with Binomial(1,920,000, 0.40): 768,201, $z = +0.30$;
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
uv run --python 3.13 scale.py --input injections/PBHs.h5 --factor 0.40 --seed 20261209 --output PBHs_rate_x0.40.h5
uv run --python 3.13 validate.py --input injections/PBHs.h5 --output PBHs_rate_x0.40.h5
uv run --python 3.13 gwtc5_bins.py --dupletsa injections --nsbh nsbh_iorio2023_F_alpha1.h5 \
    --nsbh-rate nsbh_iorio2023_F_alpha1_rate.csv --factor 0.40
```

`pyproject.toml` and `uv.lock` pin the environment. The scripts are those of commit `@COMMIT@` of the repository that produced this record.
