"""Simulate concentration-time data at several temperatures (no real data used)."""
import numpy as np
import pandas as pd

from . import config


def true_k(temp_k: float) -> float:
    return config.TRUE_A * np.exp(-config.TRUE_EA / (config.R * temp_k))


def generate(seed: int = 7, points: int = 14) -> pd.DataFrame:
    """First-order decay with Gaussian noise; the time window shrinks as T rises."""
    rng = np.random.default_rng(seed)
    rows = []
    for temp in config.TEMPS_K:
        k = true_k(temp)
        t = np.linspace(0, 3.0 / k, points)
        c = config.C0 * np.exp(-k * t) + rng.normal(0, config.NOISE_SD, points)
        for ti, ci in zip(t, c):
            rows.append(dict(temperature_K=temp, time_s=round(ti, 2), conc_mol_L=round(ci, 5)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    config.DATA_FILE.parent.mkdir(parents=True, exist_ok=True)
    generate().to_csv(config.DATA_FILE, index=False)
    print(f"Wrote {config.DATA_FILE}")
