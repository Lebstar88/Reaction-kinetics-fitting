"""Rate-law selection (zero/first/second order) and Arrhenius analysis."""
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

from . import config


# ---- Integrated rate laws: C(t) ------------------------------------------------
def zero_order(t, c0, k):
    return c0 - k * t


def first_order(t, c0, k):
    return c0 * np.exp(-k * t)


def second_order(t, c0, k):
    return c0 / (1.0 + c0 * k * t)


MODELS = {
    "zero":   dict(func=zero_order,   units="mol/(L s)", label="Zero order"),
    "first":  dict(func=first_order,  units="1/s",       label="First order"),
    "second": dict(func=second_order, units="L/(mol s)", label="Second order"),
}


def half_life(order: str, k: float, c0: float) -> float:
    if order == "zero":
        return c0 / (2 * k)
    if order == "first":
        return np.log(2) / k
    return 1.0 / (k * c0)


def _initial_k(order: str, t: np.ndarray, c: np.ndarray) -> float:
    c_end = max(c[-1], c[0] * 1e-3)
    if order == "zero":
        return (c[0] - c_end) / t[-1]
    if order == "first":
        return np.log(c[0] / c_end) / t[-1]
    return (1.0 / c_end - 1.0 / c[0]) / t[-1]


def fit_one(t: np.ndarray, c: np.ndarray, order: str) -> dict:
    """Nonlinear least-squares fit of one rate law to one temperature."""
    func = MODELS[order]["func"]
    p0 = [c[0], max(_initial_k(order, t, c), 1e-12)]
    popt, pcov = curve_fit(func, t, c, p0=p0, maxfev=20_000)
    resid = c - func(t, *popt)
    rss = float(np.sum(resid**2))
    ss_tot = float(np.sum((c - c.mean()) ** 2))
    return dict(c0=popt[0], k=popt[1], c0_err=np.sqrt(pcov[0, 0]), k_err=np.sqrt(pcov[1, 1]),
                rss=rss, r2=1 - rss / ss_tot, rmse=np.sqrt(rss / len(t)), n=len(t))


def compare_models(df: pd.DataFrame) -> pd.DataFrame:
    """Fit every rate law at every temperature and rank by corrected AIC (AICc)."""
    rows = []
    for order in MODELS:
        fits = [fit_one(g.time_s.to_numpy(float), g.conc_mol_L.to_numpy(float), order)
                for _, g in df.groupby("temperature_K")]
        n = sum(f["n"] for f in fits)
        p = 2 * len(fits)
        rss = sum(f["rss"] for f in fits)
        aic = n * np.log(rss / n) + 2 * p
        aicc = aic + 2 * p * (p + 1) / (n - p - 1)
        rows.append(dict(order=order, model=MODELS[order]["label"], rss=rss,
                         rmse=np.sqrt(rss / n), aicc=aicc))
    out = pd.DataFrame(rows).sort_values("aicc").reset_index(drop=True)
    out["delta_aicc"] = out.aicc - out.aicc.min()
    return out


def rate_constants(df: pd.DataFrame, order: str) -> pd.DataFrame:
    rows = []
    for temp, g in df.groupby("temperature_K"):
        f = fit_one(g.time_s.to_numpy(float), g.conc_mol_L.to_numpy(float), order)
        rows.append(dict(temperature_K=temp, k=f["k"], k_err=f["k_err"], c0_fit=f["c0"],
                         r2=f["r2"], rmse=f["rmse"],
                         half_life_s=half_life(order, f["k"], f["c0"])))
    return pd.DataFrame(rows)


def arrhenius(rates: pd.DataFrame) -> dict:
    """Linear fit of ln k against 1/T: slope = -Ea/R, intercept = ln A."""
    x = 1.0 / rates.temperature_K.to_numpy(float)
    y = np.log(rates.k.to_numpy(float))
    res = stats.linregress(x, y)
    t_crit = stats.t.ppf(0.975, len(x) - 2)
    ea = -res.slope * config.R
    ea_ci = t_crit * res.stderr * config.R
    return dict(x=x, y=y, slope=res.slope, intercept=res.intercept, r2=res.rvalue**2,
                ea_kj=ea / 1000, ea_ci_kj=ea_ci / 1000, a=float(np.exp(res.intercept)),
                ln_a_err=res.intercept_stderr)


def predict_k(arr: dict, temp_k: float) -> float:
    """Rate constant at any temperature from the Arrhenius fit."""
    return float(np.exp(arr["intercept"] + arr["slope"] / temp_k))


def analyse(df: pd.DataFrame) -> dict:
    models = compare_models(df)
    best = models.loc[0, "order"]
    rates = rate_constants(df, best)
    arr = arrhenius(rates)
    return dict(models=models, best=best, rates=rates, arrhenius=arr)
