from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent

df = pd.read_csv(root / "physical_history.csv")

df = df.sort_values("step")

df["cd_difference"] = (
    df["cd_total"] - df["cd_lamb_total"]
).abs()

df["cd_relative_difference"] = (
    df["cd_difference"] /
    df["cd_lamb_total"].abs().replace(0, np.nan)
)

columns = [
    "normal_rms",
    "slip_rms",
    "max_penetration",
    "max_slip",
    "absolute_leakage",
    "penetration_L2_surface",
    "slip_L2_surface",
    "coefficient_closure",
    "pressure_map_rms",
    "traction_map_rms",
    "cd_total",
    "cd_pressure",
    "cd_viscous",
    "cd_lamb_total",
    "cd_difference",
    "cd_relative_difference",
    "exterior_nodal_cfl_bound"
]

figures = root / "additional_figures"
figures.mkdir(exist_ok=True)

for col in columns:

    if col not in df:
        continue

    fig, ax = plt.subplots(figsize=(8, 5))

    y = df[col].to_numpy()
    t = df["time_s"].to_numpy()

    if any(x in col.lower() for x in [
        "rms", "l2", "max", "closure", "difference", "leakage"
    ]) and np.all(y >= 0):

        mask = np.isfinite(y) & (y > 0)
        ax.semilogy(t[mask], y[mask], lw=1.5)

    else:
        ax.plot(t, y, lw=1.5)

    if col in ["normal_rms", "slip_rms"]:
        ax.axhline(1e-4, linestyle="--", label="Tolerance")

    if col in ["max_penetration", "max_slip"]:
        ax.axhline(1e-3, linestyle="--", label="Tolerance")

    if col == "coefficient_closure":
        ax.axhline(1e-8, linestyle="--", label="Tolerance")

    if col == "exterior_nodal_cfl_bound":
        ax.axhline(0.1, linestyle="--", label="CFL 0.1")
        ax.axhline(0.2, linestyle="--", label="CFL 0.2")

    ax.set_xlabel("Physical time [s]")
    ax.set_ylabel(col)
    ax.set_title(col.replace("_", " "))
    ax.grid(True, alpha=0.3)

    if ax.get_legend_handles_labels()[0]:
        ax.legend()

    fig.tight_layout()

    fig.savefig(figures / f"{col}.png", dpi=300)
    fig.savefig(figures / f"{col}.pdf")

    plt.close(fig)

summary = df[columns].describe().T

summary.to_csv(root / "physical_statistics.csv")

df.to_csv(
    root / "physical_history_extended.csv",
    index=False
)

print("\n========== LATEST RESULT ==========\n")
print(df.iloc[-1].to_string())

print("\n========== STATISTICS ==========\n")
print(summary.to_string())

print("\nLAST COMPLETED STEP:", int(df["step"].max()))
print("PHYSICAL TIME:", df["time_s"].max())
print("COMPLETION [%]:", df["step"].max() / 40000 * 100)
