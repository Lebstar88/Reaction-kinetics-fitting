"""Run the full pipeline: load -> choose rate law -> Arrhenius -> report.

Usage:
    python -m src.pipeline            # use data/kinetics_data.csv
    python -m src.pipeline --demo     # regenerate the simulated data first
"""
import sys

import pandas as pd

from . import analyse, config, generate_data, report
from .analyse import MODELS


def main() -> None:
    if "--demo" in sys.argv or not config.DATA_FILE.exists():
        config.DATA_FILE.parent.mkdir(parents=True, exist_ok=True)
        generate_data.generate().to_csv(config.DATA_FILE, index=False)
        print(f"Generated simulated data: {config.DATA_FILE}")

    df = pd.read_csv(config.DATA_FILE)
    results = analyse.analyse(df)
    best, arr = results["best"], results["arrhenius"]

    print("\nModel comparison (lower AICc is better):")
    print(results["models"][["model", "rmse", "aicc", "delta_aicc"]].round(4).to_string(index=False))
    print(f"\nBest rate law: {MODELS[best]['label']}")
    print(results["rates"].round(6).to_string(index=False))
    print(f"\nEa = {arr['ea_kj']:.1f} ± {arr['ea_ci_kj']:.1f} kJ/mol (95% CI), "
          f"A = {arr['a']:.3g}, R2 = {arr['r2']:.5f}")

    report.write_csv(results)
    report.build_report(df, results)
    print(f"\nReport: {config.REPORT_FILE}")


if __name__ == "__main__":
    main()
