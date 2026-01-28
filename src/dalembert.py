"""
D'Alembert solution for the wave equation on the infinite line:
    u_tt = c^2 u_xx,  -∞<x<∞
with initial data u(x,0)=f(x), u_t(x,0)=g(x).

D'Alembert formula:
    u(x,t) = 0.5[f(x-ct)+f(x+ct)] + (1/(2c)) ∫_{x-ct}^{x+ct} g(s) ds

This module typically provides:
- symbolic verification that u_tt - c^2 u_xx = 0 using SymPy
- a Gaussian traveling-wave animation for f(x)=exp(-x^2), g(x)=0
"""


from __future__ import annotations

import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from pathlib import Path

from src.common import FIGURES_DIR, c


def dalembert_u_symbolic():
    """
    Build symbolic D'Alembert solution:
      u(x,t) = 1/2[f(x-ct)+f(x+ct)] + 1/(2c) * ∫_{x-ct}^{x+ct} g(s) ds
    with f,g as undefined functions.

    Returns (u, x, t, c, f, g, s).
    """
    x, t, c = sp.symbols("x t c", positive=True, real=True)
    s = sp.Symbol("s", real=True)

    f = sp.Function("f")
    g = sp.Function("g")

    integral_term = sp.Integral(g(s), (s, x - c*t, x + c*t))
    u = sp.Rational(1, 2) * (f(x - c*t) + f(x + c*t)) + sp.Rational(1, 1) * integral_term / (2*c)

    return u, x, t, c, f, g, s


def verify_dalembert_symbolic(verbose: bool = True) -> sp.Expr:
    """
    Computes residual R = u_tt - c^2 u_xx and simplifies it.
    Ideally returns 0.
    """
    u, x, t, c, f, g, s = dalembert_u_symbolic()

    u_tt = sp.diff(u, t, 2)
    u_xx = sp.diff(u, x, 2)
    R = sp.simplify(u_tt - c**2 * u_xx)

    # Encourage SymPy to apply Leibniz rule and simplify nested derivatives/integrals
    R2 = sp.simplify(sp.together(R.doit()))

    if verbose:
        print("u(x,t) =", u)
        print("Residual before doit():", R)
        print("Residual after doit():", R2)

    return R2


def dalembert_solution_gaussian(x: np.ndarray, t: float, c_: float = c) -> np.ndarray:
    """
    f(x)=exp(-x^2), g(x)=0  =>  u(x,t) = 0.5*(exp(-(x-ct)^2) + exp(-(x+ct)^2))
    """
    return 0.5 * (np.exp(-(x - c_ * t) ** 2) + np.exp(-(x + c_ * t) ** 2))

def make_dalembert_animation(
    x_min: float = -10.0,
    x_max: float = 10.0,
    nx: int = 1200,
    t_max: float = 6.0,
    nframes: int = 180,
    fps: int = 30,
    filename: str = "dalembert_gaussian.gif",
) -> Path:
    """
    Saves an animation to figures/dalembert/<filename>.
    Default output is GIF (works without extra system dependencies in most setups).
    """
    outdir = Path(FIGURES_DIR) / "dalembert"
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / filename

    x = np.linspace(x_min, x_max, nx)
    t_grid = np.linspace(0.0, t_max, nframes)

    fig, ax = plt.subplots()
    y0 = dalembert_solution_gaussian(x, t=0.0, c_=c)
    (line,) = ax.plot(x, y0)

    ax.set_xlabel("x")
    ax.set_ylabel("u(x,t)")
    ax.set_title("D’Alembert solution: f(x)=exp(-x^2), g(x)=0")
    ax.set_xlim(x_min, x_max)

    # Keep y-limits stable
    ax.set_ylim(-0.05, 1.05)

    def update(frame_idx: int):
        t = float(t_grid[frame_idx])
        y = dalembert_solution_gaussian(x, t=t, c_=c)
        line.set_ydata(y)
        ax.set_title(f"D’Alembert: t={t:.3f}")
        return (line,)

    anim = FuncAnimation(fig, update, frames=nframes, interval=1000 / fps, blit=True)

    # Save as GIF using Pillow writer (matplotlib uses pillow if available)
    anim.save(outpath, writer="pillow", fps=fps)
    plt.close(fig)
    return outpath
