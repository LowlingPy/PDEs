"""
Shared constants and common utilities for the PDE project.

Constants
---------
L : float
    Domain length.
alpha : float
    Thermal diffusivity coefficient in the heat equation.
c : float
    Wave speed in the wave equation.

Notes
-----
Keep all global physical parameters and shared paths here so other modules
stay consistent.
"""

from pathlib import Path


L = 1.0
alpha = 0.1
c = 1.0

PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIGURES_DIR = PROJECT_ROOT / "figures"

