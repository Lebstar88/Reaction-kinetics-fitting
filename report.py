"""Create CSV outputs, PNG figures and a two-page PDF report."""
from datetime import date

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

from . import config
from .analyse import MODELS, fit_one

NAVY = "#1f3b5c"
GREY = "#555555"


def _table(ax, cell_text, col_labels, col_widths=None, highlight_row=None):
    ax.axis("off")
    tbl = ax.table(cellText=cell_text, colLabels=col_labels, loc="upper center",
                   cellLoc="center", colWidths=col_widths)
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8.5)
    tbl.scale(1, 1.5)
    for (r, _), cell in tbl.get_celld().items():
        if r == 0:
            cell.set_facecolor(NAVY)
            cell.set_text_props(color="white", weight="bold")
        elif highlight_row is not None and r - 1 == highlight_row:
            cell.set_facecolor("#e8f0fe")


def write_csv(results: dict) -> None:
    config.RATES_FILE.parent.mkdir(parents=True, exist_ok=True)
    results["rates"].round(8).to_csv(config.RATES_FILE, index=False)
    results["models"].round(6).to_csv(config.MODELS_FILE, index=False)


def _plot_fits(axes, df, best):
    func = MODELS[best]["func"]
    colors = plt.cm.viridis(np.linspace(0.05, 0.85, df.temperature_K.nunique()))
    for ax, color, (temp, g) in zip(np.ravel(axes), colors, df.groupby("temperature_K")):
        t, c = g.time_s.to_numpy(float), g.conc_mol_L.to_numpy(float)
        f = fit_one(t, c, best)
        tt = np.linspace(0, t.max(), 200)
        ax.scatter(t, c, color=color, s=22, zorder=3, label="Data")
        ax.plot(tt, func(tt, f["c0"], f["k"]), color="#ef6c00", label="Fit")
        ax.set_title(f"{temp - 273.15:.0f} °C  (k = {f['k']:.4g} {MODELS[best]['units']})", fontsize=9)
        ax.set_xlabel("Time (s)", fontsize=8)
        ax.set_ylabel("Conc (mol/L)", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3)
    np.ravel(axes)[0].legend(fontsize=7)


def _plot_arrhenius(ax, arr, rates):
    ax.scatter(arr["x"] * 1000, arr["y"], color=NAVY, zorder=3, label="ln k (fitted)")
    xs = np.linspace(arr["x"].min(), arr["x"].max(), 50)
    ax.plot(xs * 1000, arr["intercept"] + arr["slope"] * xs, color="#ef6c00", label="Linear fit")
    ax.set_xlabel("1000 / T  (1/K)")
    ax.set_ylabel("ln k")
    ax.grid(alpha=0.3)
    ax.legend()


def build_report(df, results: dict) -> None:
    best, models, rates, arr = results["best"], results["models"], results["rates"], results["arrhenius"]
    config.REPORT_FILE.parent.mkdir(parents=True, exist_ok=True)
    units = MODELS[best]["units"]

    with PdfPages(config.REPORT_FILE) as pdf:
        # ---------- Page 1: rate law selection ----------
        fig = plt.figure(figsize=(8.27, 11.69))
        fig.text(0.07, 0.95, "Reaction Kinetics Report", fontsize=20, weight="bold", color=NAVY)
        fig.text(0.07, 0.925, f"{config.REACTION} | Generated {date.today():%d %B %Y} | {config.AUTHOR}",
                 fontsize=9, color=GREY)
        gs = fig.add_gridspec(2, 2, left=0.09, right=0.95, top=0.89, bottom=0.45, hspace=0.45, wspace=0.35)
        axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
        _plot_fits(axes, df, best)

        ax = fig.add_axes([0.07, 0.10, 0.86, 0.28])
        rows = [[r.model, f"{r.rmse:.5f}", f"{r.aicc:.1f}", f"{r.delta_aicc:.1f}"] for r in models.itertuples()]
        _table(ax, rows, ["Rate law", "RMSE (mol/L)", "AICc", "Δ AICc"], [0.34, 0.22, 0.22, 0.22], highlight_row=0)
        ax.set_title(f"Model comparison across all temperatures. Best: {MODELS[best]['label']}",
                     loc="left", fontsize=11, weight="bold")
        pdf.savefig(fig)
        plt.close(fig)

        # ---------- Page 2: Arrhenius ----------
        fig = plt.figure(figsize=(8.27, 11.69))
        fig.text(0.07, 0.95, "Arrhenius Analysis", fontsize=18, weight="bold", color=NAVY)
        ax = fig.add_axes([0.1, 0.58, 0.8, 0.32])
        _plot_arrhenius(ax, arr, rates)
        ax.set_title(f"ln k = ln A - Ea/(R T)    (R² = {arr['r2']:.5f})", fontsize=10)

        ax = fig.add_axes([0.07, 0.30, 0.86, 0.22])
        rows = [[f"{r.temperature_K - 273.15:.1f}", f"{r.k:.4g}", f"± {r.k_err:.2g}",
                 f"{r.r2:.5f}", f"{r.half_life_s:.1f}"] for r in rates.itertuples()]
        _table(ax, rows, ["T (°C)", f"k ({units})", "SE", "R²", "Half-life (s)"], [0.15, 0.25, 0.2, 0.2, 0.2])

        ax = fig.add_axes([0.07, 0.07, 0.86, 0.18])
        ax.axis("off")
        ax.text(0, 1, "\n".join([
            f"Activation energy Ea:   {arr['ea_kj']:.1f} ± {arr['ea_ci_kj']:.1f} kJ/mol (95% CI)",
            f"Pre-exponential A:      {arr['a']:.3g} {units}",
            f"True values (simulated): Ea = {config.TRUE_EA / 1000:.1f} kJ/mol, A = {config.TRUE_A:.3g}",
        ]), va="top", fontsize=9.5, family="monospace")
        pdf.savefig(fig)
        plt.close(fig)

    # PNGs for the README
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5))
    _plot_fits(axes, df, best)
    fig.tight_layout()
    fig.savefig(config.FITS_PNG, dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    _plot_arrhenius(ax, arr, rates)
    ax.set_title(f"Arrhenius plot: Ea = {arr['ea_kj']:.1f} ± {arr['ea_ci_kj']:.1f} kJ/mol")
    fig.tight_layout()
    fig.savefig(config.ARRHENIUS_PNG, dpi=150)
    plt.close(fig)
