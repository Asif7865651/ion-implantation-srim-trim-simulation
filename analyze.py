"""
SRIM/TRIM Ion Implantation Profile Analysis
--------------------------------------------
Parses RANGE_3D.txt files from TRIM, builds depth histograms,
overlays theoretical Gaussian and skew-normal (Pearson-IV-style) fits,
and produces summary comparison plots.

Folder structure expected:
    data/
        B_50keV_Si_RANGE.txt
        B_150keV_Si_RANGE.txt
        P_50keV_Si_RANGE.txt
        ... etc (one file per run)

Each filename should encode ion_energy_target, e.g. "B_50keV_Si_RANGE.txt"
"""

import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from pathlib import Path

DATA_DIR = Path("data")
OUT_DIR = Path("plots")
OUT_DIR.mkdir(exist_ok=True)


def parse_range_file(filepath):
    """
    Parse a SRIM RANGE_3D.txt file.
    Returns a dict with ion, energy_keV, target, depths (np.array in Angstrom).
    """
    with open(filepath, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()

    ion = None
    energy_keV = None
    target = None
    data_start = None

    for i, line in enumerate(lines):
        if line.startswith("Ion ="):
            m = re.search(r"Ion\s*=\s*([A-Za-z]+)", line)
            if m:
                ion = m.group(1)
        if line.strip().startswith("Energy"):
            m = re.search(r"Energy\s*=\s*([\d.Ee+\-]+)\s*keV", line)
            if m:
                energy_keV = float(m.group(1))
        # Grab target name from the FIRST "Layer # 1 - <name>" line only
        # (skip the "Bottom Depth", "Density", and "% of <element>" lines
        # that also start with "Layer # 1 -")
        if target is None and re.match(r"\s*Layer # 1 -\s+\S", line):
            if "Bottom Depth" not in line and "Density" not in line and "%" not in line:
                m = re.match(r"\s*Layer # 1 -\s+(\S+)", line)
                if m:
                    target = m.group(1)
        if line.strip().startswith("---"):
            data_start = i + 1
            break

    if data_start is None:
        raise ValueError(f"Could not find data start in {filepath}")

    depths = []
    for line in lines[data_start:]:
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            depth = float(parts[1])  # column 2 = Depth X (Angstrom)
            depths.append(depth)
        except ValueError:
            continue

    depths = np.array(depths)

    return {
        "ion": ion,
        "energy_keV": energy_keV,
        "target": target,
        "depths": depths,
        "n_ions": len(depths),
    }


def gaussian_pdf(x, mean, std):
    return stats.norm.pdf(x, loc=mean, scale=std)


def fit_skewnormal(depths):
    """
    Fit a skew-normal distribution to the depth data.
    Practical stand-in for Pearson-IV: adds a skewness parameter on top
    of the Gaussian, capturing the asymmetric tail TRIM profiles show.
    """
    a, loc, scale = stats.skewnorm.fit(depths)
    return a, loc, scale


def analyze_run(filepath):
    result = parse_range_file(filepath)
    depths = result["depths"]

    sim_mean = np.mean(depths)
    sim_std = np.std(depths)

    a, loc, scale = fit_skewnormal(depths)

    result.update({
        "sim_mean": sim_mean,
        "sim_std": sim_std,
        "skew_a": a,
        "skew_loc": loc,
        "skew_scale": scale,
    })
    return result


def plot_profile(result, save_path):
    depths = result["depths"]
    ion = result["ion"]
    energy = result["energy_keV"]
    target = result["target"]

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.hist(
        depths, bins=60, density=True, alpha=0.5,
        color="steelblue", label="TRIM simulated profile"
    )

    x = np.linspace(depths.min(), depths.max(), 500)

    gauss = gaussian_pdf(x, result["sim_mean"], result["sim_std"])
    ax.plot(x, gauss, "r--", lw=2, label="Gaussian fit")

    skew_pdf = stats.skewnorm.pdf(x, result["skew_a"], result["skew_loc"], result["skew_scale"])
    ax.plot(x, skew_pdf, "g-", lw=2, label="Skew-normal (Pearson-IV style) fit")

    ax.set_xlabel("Depth (Angstrom)")
    ax.set_ylabel("Normalized ion density")
    ax.set_title(f"{ion} into {target} at {energy:.0f} keV\n"
                 f"Rp = {result['sim_mean']:.0f} A, Straggle = {result['sim_std']:.0f} A  "
                 f"(skewness a={result['skew_a']:.2f})")
    ax.legend()
    fig.tight_layout()
    fig.savefig(save_path, dpi=150)
    plt.close(fig)


def main():
    files = sorted(DATA_DIR.glob("*.txt"))
    if not files:
        print(f"No .txt files found in {DATA_DIR.resolve()}")
        return

    summary_rows = []

    for fp in files:
        print(f"Processing {fp.name} ...")
        result = analyze_run(fp)
        run_name = fp.stem.replace("_RANGE", "")

        plot_path = OUT_DIR / f"{run_name}_profile.png"
        plot_profile(result, plot_path)

        summary_rows.append({
            "Run": run_name,
            "Ion": result["ion"],
            "Energy_keV": result["energy_keV"],
            "Target": result["target"],
            "N_ions_stopped": result["n_ions"],
            "Rp_simulated_A": round(result["sim_mean"], 1),
            "StraggleRp_simulated_A": round(result["sim_std"], 1),
            "SkewNormal_a": round(result["skew_a"], 3),
        })

        print(f"  -> Rp={result['sim_mean']:.1f} A, "
              f"Straggle={result['sim_std']:.1f} A, "
              f"skew a={result['skew_a']:.3f}, "
              f"plot saved to {plot_path}")

    summary_df = pd.DataFrame(summary_rows)
    summary_csv = Path("results_table.csv")
    summary_df.to_csv(summary_csv, index=False)
    print(f"\nSummary table saved to {summary_csv.resolve()}")
    print(summary_df.to_string(index=False))


if __name__ == "__main__":
    main()