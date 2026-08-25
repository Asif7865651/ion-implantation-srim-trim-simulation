# Ion Implantation Profile Simulation (SRIM/TRIM)

Monte Carlo simulation of common dopants (Boron, Phosphorus, Arsenic) implanted into Silicon and Silicon Carbide at varying energies, with a Python analysis pipeline comparing the simulated depth profiles against theoretical Gaussian and Pearson-IV-style (skew-normal) distributions.

## Objective

- Simulate implantation profiles (range, straggle, lattice damage) for B, P, and As into Si and SiC across varying implant energies (50 keV, 150 keV).
- Compare the simulated depth distributions against theoretical Gaussian and Pearson-IV models to evaluate which model better describes real implant behavior.

## Method

Simulations were run in **SRIM/TRIM-2013**, a Monte Carlo ion transport code that tracks individual ions through a target, modeling energy loss via nuclear stopping (elastic collisions with target nuclei) and electronic stopping (drag through the target's electron cloud). Each run fired 10,000 ions and recorded the final stopping depth of every ion.

Two key parameters are extracted per run:
- **Projected Range (Rp)** — the mean stopping depth of the ion distribution.
- **Straggle (ΔRp)** — the standard deviation of the stopping depth distribution.

The raw per-ion depth data (`RANGE_3D.txt`) was parsed in Python and used to:
1. Build a normalized depth histogram (the true simulated profile).
2. Overlay a **Gaussian** curve using the simulated Rp/ΔRp.
3. Fit a **skew-normal distribution** (a practical two-tailed asymmetric model, used here as a Pearson-IV-style stand-in) directly to the raw depth data, capturing skewness that a symmetric Gaussian cannot.

## Simulation Matrix

| Ion | Energies | Targets |
|---|---|---|
| Boron (B) | 50 keV, 150 keV | Si, SiC |
| Phosphorus (P) | 50 keV, 150 keV | Si |
| Arsenic (As) | 50 keV, 150 keV | Si |

8 total runs, 10,000 ions each, Quick Kinchin-Pease damage calculation.

## Results

| Run | Ion | Energy (keV) | Target | Rp (Å) | ΔRp (Å) | Skewness (a) |
|---|---|---|---|---|---|---|
| B_50keV_Si | B | 50 | Si | 1743.1 | 542.7 | -2.52 |
| B_150keV_Si | B | 150 | Si | 4449.0 | 909.6 | -4.87 |
| P_50keV_Si | P | 50 | Si | 711.3 | 286.1 | 0.93 |
| P_150keV_Si | P | 150 | Si | 1939.9 | 589.2 | -3.52 |
| As_50keV_Si | As | 50 | Si | 401.7 | 142.1 | 2.15 |
| As_150keV_Si | As | 150 | Si | 1035.6 | 347.7 | 1.58 |
| B_50keV_SiC | B | 50 | SiC | 1133.6 | 316.2 | -2.45 |
| B_150keV_SiC | B | 150 | SiC | 2856.8 | 521.9 | -3.01 |

Full per-run profile plots (simulated histogram vs. Gaussian vs. skew-normal fit) are in [`plots/`](./plots).

### Example: Boron into Silicon at 150 keV

![B into Si at 150 keV](plots/B_150keV_Si_profile.png)

This run shows the largest deviation from a Gaussian profile in the dataset (skewness a = -4.87). The true simulated distribution has a long, slowly-rising shallow-side shoulder and a comparatively sharp cutoff on the deep side — the Gaussian fit visibly misplaces the peak and overestimates the shallow-depth population.

## Key Findings

- **Energy effect:** for both Boron and Phosphorus, increasing energy from 50→150 keV pushed the profile skewness more negative (more asymmetric, tail toward the surface). This is consistent with electronic stopping dominating for longer at higher energy, letting the ion travel deep before nuclear collisions abruptly halt it.
- **Ion mass effect:** at the same energy, heavier ions (As) showed *positive* skew (tail toward greater depth) while lighter ions (B) showed *negative* skew (tail toward the surface) — the direction of asymmetry depends on ion mass, not just its magnitude.
- **Material effect:** switching the target from Si to SiC (same ion, same energy) consistently reduced the projected range (e.g., B at 50 keV: 1743 Å in Si vs. 1134 Å in SiC) due to SiC's higher density, but had comparatively little effect on the profile's skewness — the asymmetry is governed mostly by the ion's own scattering physics, not the target composition.
- **Model choice matters, but not always:** in some regimes (e.g., P at 50 keV, skewness ≈ 0.93) a simple Gaussian is nearly indistinguishable from the true simulated profile. In others (e.g., B at 150 keV, skewness ≈ -4.87) the Gaussian is a poor approximation and a skewed model is necessary to accurately capture the true implant depth distribution.

## Repository Structure

```
srim_analysis/
├── README.md
├── analyze.py            # Parses RANGE_3D.txt files, fits distributions, generates plots
├── results_table.csv     # Summary table of all 8 runs
├── data/                 # Raw TRIM output (per-ion depth data)
└── plots/                # Generated profile comparison plots
```

## Tools Used

- **SRIM/TRIM-2013** — Monte Carlo ion transport simulation
- **Python** — pandas, numpy, matplotlib, scipy (`scipy.stats.skewnorm` for the asymmetric fit)

## Running the Analysis

```bash
pip install pandas matplotlib scipy numpy
python analyze.py
```

Expects `RANGE_3D.txt` files (named `Ion_EnergykeV_Target_RANGE.txt`) inside a `data/` folder. Outputs profile plots to `plots/` and a summary table to `results_table.csv`.
