# Reaction Kinetics Fitting

**Determines a reaction's rate law and activation energy from concentration-time data at several temperatures, using nonlinear least squares, model selection (AICc) and an Arrhenius analysis, with a one-command PDF report.**

Author: **Lebogang Ndlovu** | BSc Applied Mathematics and Computer Science | Chemistry background

![Concentration fits](outputs/concentration_fits.png)

## Problem
To characterise a reaction you need its **order**, its **rate constant k at each temperature**, and its **activation energy Ea**. Doing this by hand with linearised plots in a spreadsheet distorts the error structure and makes model comparison subjective.

## What it does
1. Fits **zero, first and second order** integrated rate laws to every temperature using nonlinear least squares (`scipy.optimize.curve_fit`), with the initial concentration as a free parameter.
2. **Selects the rate law objectively** by ranking corrected AIC (AICc) across all temperatures.
3. Extracts **k with standard errors**, R², RMSE and **half-life** at each temperature.
4. Fits the **Arrhenius equation** to get **Ea ± 95% CI** and the pre-exponential factor A.
5. Writes a PDF report, CSV tables and PNG figures.

## Demo result (simulated data, true Ea = 55.0 kJ/mol)
| Rate law | RMSE (mol/L) | Δ AICc |
|---|---|---|
| **First order** | 0.0039 | 0 |
| Second order | 0.0348 | 246 |
| Zero order | 0.0534 | 294 |

Recovered **Ea = 54.3 ± 3.2 kJ/mol** (95% CI, R² = 0.9996), consistent with the true value.

![Arrhenius plot](outputs/arrhenius_plot.png)

## Maths used
- Zero order: C = C₀ - kt
- First order: C = C₀·e^(-kt)
- Second order: C = C₀ / (1 + C₀kt)
- Model selection: AIC = n·ln(RSS/n) + 2p, with small-sample correction AICc = AIC + 2p(p+1)/(n-p-1)
- Arrhenius: ln k = ln A - (Ea/R)·(1/T). Ea = -slope·R, with a 95% CI from the t-distribution (n-2 degrees of freedom)
- Half-life: ln2/k (first order), C₀/2k (zero), 1/(kC₀) (second)

## Run it
```bash
pip install -r requirements.txt
python -m src.pipeline --demo     # simulate data and run everything
python -m pytest                  # run the tests
```
Use your own data by replacing `data/kinetics_data.csv` with columns `temperature_K, time_s, conc_mol_L` (at least 3 temperatures, one group per temperature) and running `python -m src.pipeline`.

## Project structure
```
src/
  config.py          constants and paths
  generate_data.py   simulated experiment
  analyse.py         rate laws, model selection, Arrhenius
  report.py          PDF, CSV and PNG output
  pipeline.py        run everything
tests/               pytest unit tests
outputs/             sample report, tables and figures
```

## Data note
All data is **simulated**. No real laboratory or employer data is used.

## Limitations and next steps
- Assumes a single-step reaction with one reactant. Add reversible and consecutive reactions (ODE fitting with `solve_ivp`)
- Add bootstrap confidence intervals for k and Ea
- Add Eyring analysis (ΔH‡ and ΔS‡)
- Add a simple web interface

## Tech
Python, pandas, NumPy, SciPy, Matplotlib, pytest

## Licence
MIT
