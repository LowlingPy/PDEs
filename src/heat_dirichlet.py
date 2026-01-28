"""
Heat equation on 0<x<L with homogeneous Dirichlet boundary conditions:
    u_t = alpha^2 u_xx,
    u(0,t)=0, u(L,t)=0,
    u(x,0)=f(x)

Solution is represented via Fourier sine series. Coefficients B_n are computed
symbolically via SymPy when possible, with numerical fallback for difficult
or piecewise initial conditions.

This module typically provides:
- coefficient computation B_n
- truncated series evaluator u_N(x,t)
- case runners (case1/case2/case3)
- convergence and metrics plots (max temperature, total heat)
"""


from __future__ import annotations

import numpy as np
import sympy as sp
from scipy import integrate

from src.common import FIGURES_DIR, L, alpha

from pathlib import Path
import matplotlib.pyplot as plt

from src.plotting import save_fig


def dirichlet_basis(n: int, x: np.ndarray, t: float, L_: float = L, alpha_: float = alpha) -> np.ndarray:
    """
    Basis term: sin(n*pi*x/L) * exp(-alpha^2*(n*pi/L)^2*t)
    """
    npi_over_L = n * np.pi / L_
    return np.sin(npi_over_L * x) * np.exp(-(alpha_**2) * (npi_over_L**2) * t)

def u_dirichlet_series(
    x: np.ndarray,
    t: float,
    B: np.ndarray,
    L_: float = L,
    alpha_: float = alpha,
) -> np.ndarray:
    """
    Truncated solution:
        u_N(x,t) = sum_{n=1..N} B[n-1] * sin(n*pi*x/L) * exp(-alpha^2*(n*pi/L)^2*t)
    where B is array-like of length N containing [B1, B2, ..., BN].
    """
    x = np.asarray(x, dtype=float)
    B = np.asarray(B, dtype=float)

    u = np.zeros_like(x, dtype=float)
    for idx, Bn in enumerate(B, start=1):
        u += Bn * dirichlet_basis(idx, x, t, L_=L_, alpha_=alpha_)
    return u


_x = sp.Symbol("x", real=True)


def Bn_dirichlet_symbolic(f_expr: sp.Expr, n: int, L_: float = L) -> sp.Expr:
    """
    Symbolic coefficient:
        B_n = (2/L) * integral_0^L f(x) * sin(n*pi*x/L) dx
    Returns a SymPy expression (may remain as an unevaluated Integral if SymPy can't solve it).
    """
    Lsym = sp.nsimplify(L_) if isinstance(L_, float) else sp.Symbol("L", positive=True)
    integrand = f_expr * sp.sin(n * sp.pi * _x / Lsym)
    Bn = (2 / Lsym) * sp.integrate(integrand, (_x, 0, Lsym))
    return sp.simplify(Bn)


def Bn_dirichlet_numeric(
    f_func,
    n: int,
    L_: float = L,
) -> float:
    """
    Numeric coefficient via scipy.quad:
        B_n = (2/L) * ∫_0^L f(x) sin(nπx/L) dx
    f_func: Python callable f(x)->float
    """
    def integrand(x):
        return f_func(x) * np.sin(n * np.pi * x / L_)

    val, _err = integrate.quad(integrand, 0.0, float(L_), limit=200)
    return (2.0 / float(L_)) * val


def compute_B_dirichlet(
    f_expr: sp.Expr,
    N: int,
    L_: float = L,
    use_numeric_fallback: bool = True,
) -> np.ndarray:
    """
    Compute array [B1, ..., BN] primarily symbolically.
    If SymPy fails (Integral remains) and fallback enabled, compute numerically.

    f_expr must be a SymPy expression in variable _x.
    """
    if N <= 0:
        raise ValueError("N must be a positive integer.")

    B_list: list[float] = []

    # Pre-build numeric callable once (for fallback)
    f_callable = sp.lambdify(_x, f_expr.subs({}), "numpy")  # numpy-safe

    for n in range(1, N + 1):
        Bn_expr = Bn_dirichlet_symbolic(f_expr, n, L_=L_)

        # If SymPy returns something still containing an Integral, it didn't solve it.
        if use_numeric_fallback and Bn_expr.has(sp.Integral):
            Bn_val = Bn_dirichlet_numeric(lambda xx: float(f_callable(xx)), n, L_=L_)
        else:
            # Try to evaluate to float
            try:
                Bn_val = float(sp.N(Bn_expr))
            except Exception:
                # Last resort numeric
                if not use_numeric_fallback:
                    raise
                Bn_val = Bn_dirichlet_numeric(lambda xx: float(f_callable(xx)), n, L_=L_)

        B_list.append(Bn_val)

    return np.array(B_list, dtype=float)


# Convenience: common f(x) definitions for Part A Dirichlet
def f_case1(L_: float = L) -> sp.Expr:
    # f(x)=sin(pi x/L)
    return sp.sin(sp.pi * _x / sp.nsimplify(L_))


def f_case2(L_: float = L) -> sp.Expr:
    # f(x)=x(L-x)
    Lsym = sp.nsimplify(L_)
    return _x * (Lsym - _x)


def f_case3(L_: float = L) -> sp.Expr:
    # piecewise: 1 on (L/4, 3L/4), else 0
    Lsym = sp.nsimplify(L_)
    return sp.Piecewise(
        (1, sp.And(_x > Lsym/4, _x < 3*Lsym/4)),
        (0, True)
    )


def run_case1_dirichlet(
    N: int = 50,
    nx: int = 500,
    times: list[float] | None = None,
) -> None:
    """
    Case (i): f(x) = sin(pi x / L)
    Saves plots to figures/heat_dirichlet/case1/
    """
    if times is None:
        times = [0.01, 0.05, 0.1, 0.5, 1.0]

    outdir = Path(FIGURES_DIR) / "heat_dirichlet" / "case1"
    outdir.mkdir(parents=True, exist_ok=True)

    # Define f(x) in SymPy and compute coefficients
    f_expr = f_case1(L_=L)
    B = compute_B_dirichlet(f_expr, N=N, L_=L)

    x = np.linspace(0.0, L, nx)

    # Plot initial condition
    f_callable = sp.lambdify(_x, f_expr, "numpy")
    u0 = f_callable(x)

    plt.figure()
    plt.plot(x, u0)
    plt.xlabel("x")
    plt.ylabel("u(x,0)")
    plt.title("Heat (Dirichlet) Case 1: initial condition")
    save_fig(outdir / "initial_condition.png")

    # Plot solutions at required times
    for t in times:
        ut = u_dirichlet_series(x, t=t, B=B, L_=L, alpha_=alpha)

        plt.figure()
        plt.plot(x, ut)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Heat (Dirichlet) Case 1: t={t}")
        save_fig(outdir / f"solution_t_{t}.png")


def run_case2_dirichlet(
    N: int = 200,
    nx: int = 500,
    times: list[float] | None = None,
) -> None:
    """
    Case (ii): f(x) = x(L-x)
    Saves plots to figures/heat_dirichlet/case2/
    """
    if times is None:
        times = [0.01, 0.05, 0.1, 0.5, 1.0]

    outdir = Path(FIGURES_DIR) / "heat_dirichlet" / "case2"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = f_case2(L_=L)
    B = compute_B_dirichlet(f_expr, N=N, L_=L)

    x = np.linspace(0.0, L, nx)

    # Plot initial condition
    f_callable = sp.lambdify(_x, f_expr, "numpy")
    u0 = f_callable(x)

    plt.figure()
    plt.plot(x, u0)
    plt.xlabel("x")
    plt.ylabel("u(x,0)")
    plt.title("Heat (Dirichlet) Case 2: initial condition f(x)=x(L-x)")
    save_fig(outdir / "initial_condition.png")

    # Plot solutions at required times
    for t in times:
        ut = u_dirichlet_series(x, t=t, B=B, L_=L, alpha_=alpha)

        plt.figure()
        plt.plot(x, ut)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Heat (Dirichlet) Case 2: t={t}")
        save_fig(outdir / f"solution_t_{t}.png")


def run_case3_dirichlet(
    N: int = 500,
    nx: int = 800,
    times: list[float] | None = None,
) -> None:
    """
    Case (iii): piecewise block
        f(x)=1 for (L/4, 3L/4), else 0
    Saves plots to figures/heat_dirichlet/case3/
    """
    if times is None:
        times = [0.01, 0.05, 0.1, 0.5, 1.0]

    outdir = Path(FIGURES_DIR) / "heat_dirichlet" / "case3"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = f_case3(L_=L)

    # Use numeric fallback aggressively for this piecewise case
    B = compute_B_dirichlet(f_expr, N=N, L_=L, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)

    # Plot initial condition (as sampled)
    f_callable = sp.lambdify(_x, f_expr, "numpy")
    u0 = f_callable(x)

    plt.figure()
    plt.plot(x, u0)
    plt.xlabel("x")
    plt.ylabel("u(x,0)")
    plt.title("Heat (Dirichlet) Case 3: piecewise initial condition")
    save_fig(outdir / "initial_condition.png")

    # Plot solutions at required times
    for t in times:
        ut = u_dirichlet_series(x, t=t, B=B, L_=L, alpha_=alpha)

        plt.figure()
        plt.plot(x, ut)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Heat (Dirichlet) Case 3: t={t}")
        save_fig(outdir / f"solution_t_{t}.png")


def plot_convergence_dirichlet(
    f_expr: sp.Expr,
    case_name: str,
    Ns: list[int] | None = None,
    times: list[float] | None = None,
    nx: int = 1000,
) -> None:
    """
    Plot u_N(x,t) for multiple N on the same graph at each time in 'times'.
    Saves to figures/heat_dirichlet/<case_name>/convergence_t_<t>.png
    """
    if Ns is None:
        Ns = [5, 10, 20, 50]
    if times is None:
        times = [0.01, 0.5]

    outdir = Path(FIGURES_DIR) / "heat_dirichlet" / case_name
    outdir.mkdir(parents=True, exist_ok=True)

    x = np.linspace(0.0, L, nx)

    # Precompute B up to max N once
    Nmax = max(Ns)
    B_full = compute_B_dirichlet(f_expr, N=Nmax, L_=L, use_numeric_fallback=True)

    for t in times:
        plt.figure()
        for N in Ns:
            ut = u_dirichlet_series(x, t=t, B=B_full[:N], L_=L, alpha_=alpha)
            plt.plot(x, ut, label=f"N={N}")

        plt.xlabel("x")
        plt.ylabel("u_N(x,t)")
        plt.title(f"Dirichlet convergence ({case_name}) at t={t}")
        plt.legend()
        save_fig(outdir / f"convergence_t_{t}.png")


def run_convergence_case1() -> None:
    plot_convergence_dirichlet(f_case1(L_=L), case_name="case1")


def run_convergence_case2() -> None:
    plot_convergence_dirichlet(f_case2(L_=L), case_name="case2")


def run_convergence_case3() -> None:
    plot_convergence_dirichlet(f_case3(L_=L), case_name="case3")


def compute_metrics_dirichlet(
    f_expr: sp.Expr,
    case_name: str,
    N: int = 200,
    nx: int = 1200,
    t_max: float = 1.0,
    nt: int = 250,
) -> None:
    """
    Computes and plots:
      M(t) = max_x u(x,t)
      E(t) = ∫_0^L u(x,t) dx (trapz)
    Saves to figures/heat_dirichlet/<case_name>/metrics_max_temperature.png
             figures/heat_dirichlet/<case_name>/metrics_total_heat.png
    """
    outdir = Path(FIGURES_DIR) / "heat_dirichlet" / case_name
    outdir.mkdir(parents=True, exist_ok=True)

    # x-grid and t-grid
    x = np.linspace(0.0, L, nx)
    t_grid = np.linspace(0.0, t_max, nt)

    # coefficients up to N
    B = compute_B_dirichlet(f_expr, N=N, L_=L, use_numeric_fallback=True)

    M = np.zeros_like(t_grid)
    E = np.zeros_like(t_grid)

    for i, t in enumerate(t_grid):
        u = u_dirichlet_series(x, t=float(t), B=B, L_=L, alpha_=alpha)
        M[i] = np.max(u)
        E[i] = np.trapezoid(u, x)

    # Plot max temperature
    plt.figure()
    plt.plot(t_grid, M)
    plt.xlabel("t")
    plt.ylabel("max_x u(x,t)")
    plt.title(f"Dirichlet {case_name}: maximum temperature vs time")
    save_fig(outdir / "metrics_max_temperature.png")

    # Plot total heat energy
    plt.figure()
    plt.plot(t_grid, E)
    plt.xlabel("t")
    plt.ylabel("E(t) = ∫ u(x,t) dx")
    plt.title(f"Dirichlet {case_name}: total heat vs time")
    save_fig(outdir / "metrics_total_heat.png")


def run_metrics_case1() -> None:
    # Case 1 needs only N=1 ideally, but keep generic:
    compute_metrics_dirichlet(f_case1(L_=L), case_name="case1", N=50)


def run_metrics_case2() -> None:
    compute_metrics_dirichlet(f_case2(L_=L), case_name="case2", N=300)


def run_metrics_case3() -> None:
    compute_metrics_dirichlet(f_case3(L_=L), case_name="case3", N=500)

