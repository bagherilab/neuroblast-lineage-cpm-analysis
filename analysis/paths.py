"""Where everything lives. Set NEUROBLAST_DATA or NEUROBLAST_FIGURES to use other folders."""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETUP_FILES = ROOT / "simulation_setup_files"
DATA = Path(os.environ.get("NEUROBLAST_DATA", ROOT / "data"))
FIGURES = Path(os.environ.get("NEUROBLAST_FIGURES", ROOT / "figures"))

SIMULATIONS = DATA / "simulations"
PROCESSED_SIM = DATA / "processed" / "simulations"
PROCESSED_EXP = DATA / "processed" / "experimental"
RAW_EXP = DATA / "raw_experimental"
