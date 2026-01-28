"""
Heat equation on 0<x<L with homogeneous Neumann boundary conditions (insulated ends):
    u_t = alpha^2 u_xx,
    u_x(0,t)=0, u_x(L,t)=0,
    u(x,0)=f(x)

Solution is represented via Fourier cosine series including the n=0 mode.
The long-time limit approaches the spatial average of f(x).

This module typically provides:
- cosine-series coefficient computation A_n
- truncated series evaluator u_N(x,t)
- visualization over multiple times
- verification of long-time limit
"""


from __future__ import annotations

import numpy as np
from src.common import L, alpha, FIGURES_DIR
import sympy as sp
from scipy import integrate

from pathlib import Path
import matplotlib.pyplot as plt
from src.plotting import save_fig


def neumann_basis(n: int, x: np.ndarray, t: float, L_: float = L, alpha_: float = alpha) -> np.ndarray:
    """
    n=0: 1
    n>=1: cos(n*pi*x/L) * exp(-alpha^2*(n*pi/L)^2*t)
    """
    x = np.asarray(x, dtype=float)
    if n == 0:
        return np.ones_like(x)
    npi_over_L = n * np.pi / L_
    return np.cos(npi_over_L * x) * np.exp(-(alpha_**2) * (npi_over_L**2) * t)

def u_neumann_series(
    x: np.ndarray,
    t: float,
    A0: float,
    A: np.ndarray,
    L_: float = L,
    alpha_: float = alpha,
) -> np.ndarray:
    """
    Truncated Neumann solution:
        u_N(x,t) = A0/2 + sum_{n=1..N} A[n-1] * cos(n*pi*x/L) * exp(-alpha^2*(n*pi/L)^2*t)
    where A is array-like length N: [A1, A2, ..., AN]
    """
    x = np.asarray(x, dtype=float)
    A = np.asarray(A, dtype=float)

    u = (A0 / 2.0) * np.ones_like(x, dtype=float)
    for n, An in enumerate(A, start=1):
        u += An * neumann_basis(n, x, t, L_=L_, alpha_=alpha_)
    return u


_x = sp.Symbol("x", real=True)

def A0_neumann_symbolic(f_expr: sp.Expr, L_: float = L) -> sp.Expr:
    """
    A0 = (2/L) * ∫_0^L f(x) dx
    """
    Lsym = sp.nsimplify(L_) if isinstance(L_, float) else sp.Symbol("L", positive=True)
    A0 = (2 / Lsym) * sp.integrate(f_expr, (_x, 0, Lsym))
    return sp.simplify(A0)

def An_neumann_symbolic(f_expr: sp.Expr, n: int, L_: float = L) -> sp.Expr:
    """
    An = (2/L) * ∫_0^L f(x)*cos(n*pi*x/L) dx, n>=1
    """
    if n < 1:
        raise ValueError("n must be >= 1 for An.")
    Lsym = sp.nsimplify(L_) if isinstance(L_, float) else sp.Symbol("L", positive=True)
    integrand = f_expr * sp.cos(n * sp.pi * _x / Lsym)
    An = (2 / Lsym) * sp.integrate(integrand, (_x, 0, Lsym))
    return sp.simplify(An)

def A0_neumann_numeric(f_func, L_: float = L) -> float:
    """
    Numeric A0 using quad
    """
    val, _err = integrate.quad(lambda xx: float(f_func(xx)), 0.0, float(L_), limit=200)
    return (2.0 / float(L_)) * val

def An_neumann_numeric(f_func, n: int, L_: float = L) -> float:
    """
    Numeric An using quad
    """
    def integrand(xx):
        return float(f_func(xx)) * np.cos(n * np.pi * xx / float(L_))
    val, _err = integrate.quad(integrand, 0.0, float(L_), limit=200)
    return (2.0 / float(L_)) * val

def compute_A_neumann(
    f_expr: sp.Expr,
    N: int,
    L_: float = L,
    use_numeric_fallback: bool = True,
) -> tuple[float, np.ndarray]:
    """
    Returns (A0, A) where A is array [A1..AN].
    Tries symbolic first; falls back to numeric if needed.
    """
    if N <= 0:
        raise ValueError("N must be a positive integer.")

    f_callable = sp.lambdify(_x, f_expr, "numpy")

    # A0
    A0_expr = A0_neumann_symbolic(f_expr, L_=L_)
    if use_numeric_fallback and A0_expr.has(sp.Integral):
        A0_val = A0_neumann_numeric(lambda xx: f_callable(xx), L_=L_)
    else:
        try:
            A0_val = float(sp.N(A0_expr))
        except Exception:
            if not use_numeric_fallback:
                raise
            A0_val = A0_neumann_numeric(lambda xx: f_callable(xx), L_=L_)

    # A1..AN
    A_list: list[float] = []
    for n in range(1, N + 1):
        An_expr = An_neumann_symbolic(f_expr, n, L_=L_)
        if use_numeric_fallback and An_expr.has(sp.Integral):
            An_val = An_neumann_numeric(lambda xx: f_callable(xx), n, L_=L_)
        else:
            try:
                An_val = float(sp.N(An_expr))
            except Exception:
                if not use_numeric_fallback:
                    raise
                An_val = An_neumann_numeric(lambda xx: f_callable(xx), n, L_=L_)
        A_list.append(An_val)

    return float(A0_val), np.array(A_list, dtype=float)


# Convenience function for Problem 2 initial condition:
def f_neumann_problem2(L_: float = L) -> sp.Expr:
    # f(x) = 1 + cos(2*pi*x/L)
    Lsym = sp.nsimplify(L_)
    return 1 + sp.cos(2 * sp.pi * _x / Lsym)


def run_neumann_problem2_visualization(
    N: int = 50,
    nx: int = 600,
    times: list[float] | None = None,
) -> None:
    """
    Problem 2(b): f(x)=1+cos(2*pi*x/L)
    Saves plots to figures/heat_neumann/case1/
    """
    if times is None:
        times = [0.01, 0.05, 0.1, 0.5, 1.0]

    outdir = Path(FIGURES_DIR) / "heat_neumann" / "case1"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = f_neumann_problem2(L_=L)
    A0, A = compute_A_neumann(f_expr, N=N, L_=L, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)

    # Plot initial condition
    f_callable = sp.lambdify(_x, f_expr, "numpy")
    u0 = f_callable(x)

    plt.figure()
    plt.plot(x, u0)
    plt.xlabel("x")
    plt.ylabel("u(x,0)")
    plt.title("Heat (Neumann) Case 1: initial condition f(x)=1+cos(2πx/L)")
    save_fig(outdir / "initial_condition.png")

    # Plot snapshots at required times
    for t in times:
        ut = u_neumann_series(x, t=float(t), A0=A0, A=A, L_=L, alpha_=alpha)

        plt.figure()
        plt.plot(x, ut)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Heat (Neumann) Case 1: t={t}")
        save_fig(outdir / f"solution_t_{t}.png")

    # Optional: one combined plot for all times (nice for report)
    plt.figure()
    for t in times:
        ut = u_neumann_series(x, t=float(t), A0=A0, A=A, L_=L, alpha_=alpha)
        plt.plot(x, ut, label=f"t={t}")
    plt.xlabel("x")
    plt.ylabel("u(x,t)")
    plt.title("Heat (Neumann) Case 1: evolution (multiple times)")
    plt.legend()
    save_fig(outdir / "evolution_multi_time.png")


def verify_long_time_limit_problem2(
    N: int = 50,
    nx: int = 600,
    t_large: float = 10.0,
) -> None:
    """
    Numerically check that u(x,t) approaches mean(f)=1 for large t.
    Saves a plot comparing u(x,t_large) to 1.
    """
    outdir = Path(FIGURES_DIR) / "heat_neumann" / "case1"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = f_neumann_problem2(L_=L)
    A0, A = compute_A_neumann(f_expr, N=N, L_=L, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)
    u_large = u_neumann_series(x, t=t_large, A0=A0, A=A, L_=L, alpha_=alpha)

    plt.figure()
    plt.plot(x, u_large, label=f"u(x, t={t_large})")
    plt.plot(x, np.ones_like(x), label="mean(f)=1")
    plt.xlabel("x")
    plt.ylabel("u")
    plt.title("Neumann long-time limit verification")
    plt.legend()
    save_fig(outdir / "long_time_limit_check.png")
