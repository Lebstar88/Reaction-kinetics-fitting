"""Central settings for the reaction kinetics project."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = ROOT / "data" / "kinetics_data.csv"
RATES_FILE = ROOT / "outputs" / "rate_constants.csv"
MODELS_FILE = ROOT / "outputs" / "model_comparison.csv"
REPORT_FILE = ROOT / "outputs" / "kinetics_report.pdf"
FITS_PNG = ROOT / "outputs" / "concentration_fits.png"
ARRHENIUS_PNG = ROOT / "outputs" / "arrhenius_plot.png"

R = 8.314462618            # J / (mol K)
TEMPS_K = [298.15, 308.15, 318.15, 328.15]
C0 = 0.50                  # mol/L initial concentration
NOISE_SD = 0.005           # mol/L measurement noise (simulation)

# "True" values used only to simulate the demo data
TRUE_A = 2.0e7             # 1/s
TRUE_EA = 55_000.0         # J/mol

REACTION = "A -> products"
AUTHOR = "Lebogang Ndlovu"
