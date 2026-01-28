"""
Plotting helpers used across heat/wave/D'Alembert modules.

This module centralizes:
- consistent figure sizing / labeling
- save path handling under figures/
- optional common styling

Functions here should not implement PDE math; only visualization.
"""


from __future__ import annotations
from pathlib import Path
import matplotlib.pyplot as plt

def save_fig(path: Path, dpi: int = 200) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(path, dpi=dpi)
    plt.close()
