"""
Wave equation on 0<x<L with fixed endpoints (Dirichlet):
    u_tt = c^2 u_xx,
    u(0,t)=0, u(L,t)=0,
    u(x,0)=f(x), u_t(x,0)=g(x)

Solution uses sine eigenfunctions and time-harmonic terms:
    u(x,t) = Σ [A_n cos(ω_n t) + B_n sin(ω_n t)] sin(nπx/L),
    ω_n = nπc/L.

This module typically provides:
- computation of A_n, B_n (symbolic with numeric fallback)
- series evaluator for u(x,t)
- case runners (plucked/struck/general)
- energy computation and energy conservation plots
"""


from __future__ import annotations

import numpy as np
from src.common import L, c, FIGURES_DIR
import sympy as sp
from scipy import integrate

from pathlib import Path
import matplotlib.pyplot as plt
from src.plotting import save_fig


def wave_basis_sin(n: int, x: np.ndarray, L_: float = L) -> np.ndarray:
    """Spatial eigenfunction sin(n*pi*x/L)."""
    x = np.asarray(x, dtype=float)
    return np.sin(n * np.pi * x / L_)


def wave_time_cos(n: int, t: float, L_: float = L, c_: float = c) -> float:
    """cos(n*pi*c*t/L)."""
    return float(np.cos(n * np.pi * c_ * t / L_))


def wave_time_sin(n: int, t: float, L_: float = L, c_: float = c) -> float:
    """sin(n*pi*c*t/L)."""
    return float(np.sin(n * np.pi * c_ * t / L_))


def u_wave_fixed_series(
    x: np.ndarray,
    t: float,
    A: np.ndarray,
    B: np.ndarray,
    L_: float = L,
    c_: float = c,
) -> np.ndarray:
    """
    Truncated fixed-end wave solution:
      u_N(x,t) = sum_{n=1..N} [A[n-1]*cos(n*pi*c*t/L) + B[n-1]*sin(n*pi*c*t/L)] * sin(n*pi*x/L)

    A, B arrays length N: [A1..AN], [B1..BN]
    """
    x = np.asarray(x, dtype=float)
    A = np.asarray(A, dtype=float)
    B = np.asarray(B, dtype=float)
    if len(A) != len(B):
        raise ValueError("A and B must have same length.")

    u = np.zeros_like(x, dtype=float)
    for n in range(1, len(A) + 1):
        spatial = wave_basis_sin(n, x, L_=L_)
        temporal = A[n-1] * wave_time_cos(n, t, L_=L_, c_=c_) + B[n-1] * wave_time_sin(n, t, L_=L_, c_=c_)
        u += temporal * spatial
    return u


_x = sp.Symbol("x", real=True)


def An_wave_symbolic(f_expr: sp.Expr, n: int, L_: float = L) -> sp.Expr:
    """
    A_n = (2/L) * ∫_0^L f(x) sin(n*pi*x/L) dx
    """
    if n < 1:
        raise ValueError("n must be >= 1")
    Lsym = sp.nsimplify(L_) if isinstance(L_, float) else sp.Symbol("L", positive=True)
    integrand = f_expr * sp.sin(n * sp.pi * _x / Lsym)
    An = (2 / Lsym) * sp.integrate(integrand, (_x, 0, Lsym))
    return sp.simplify(An)


def Bn_wave_symbolic(g_expr: sp.Expr, n: int, L_: float = L, c_: float = c) -> sp.Expr:
    """
    B_n = (2/(n*pi*c)) * ∫_0^L g(x) sin(n*pi*x/L) dx
    """
    if n < 1:
        raise ValueError("n must be >= 1")
    Lsym = sp.nsimplify(L_) if isinstance(L_, float) else sp.Symbol("L", positive=True)
    csym = sp.nsimplify(c_) if isinstance(c_, float) else sp.Symbol("c", positive=True)
    integrand = g_expr * sp.sin(n * sp.pi * _x / Lsym)
    Bn = (2 / (n * sp.pi * csym)) * sp.integrate(integrand, (_x, 0, Lsym))
    return sp.simplify(Bn)


def An_wave_numeric(f_func, n: int, L_: float = L) -> float:
    def integrand(xx):
        return float(f_func(xx)) * np.sin(n * np.pi * xx / float(L_))
    val, _err = integrate.quad(integrand, 0.0, float(L_), limit=250)
    return (2.0 / float(L_)) * val


def Bn_wave_numeric(g_func, n: int, L_: float = L, c_: float = c) -> float:
    def integrand(xx):
        return float(g_func(xx)) * np.sin(n * np.pi * xx / float(L_))
    val, _err = integrate.quad(integrand, 0.0, float(L_), limit=250)
    return (2.0 / (n * np.pi * float(c_))) * val


def compute_AB_wave_fixed(
    f_expr: sp.Expr,
    g_expr: sp.Expr,
    N: int,
    L_: float = L,
    c_: float = c,
    use_numeric_fallback: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Returns (A, B) arrays of length N: [A1..AN], [B1..BN]
    """
    if N <= 0:
        raise ValueError("N must be positive.")

    f_callable = sp.lambdify(_x, f_expr, "numpy")
    g_callable = sp.lambdify(_x, g_expr, "numpy")

    A_list: list[float] = []
    B_list: list[float] = []

    for n in range(1, N + 1):
        # A_n
        An_expr = An_wave_symbolic(f_expr, n, L_=L_)
        if use_numeric_fallback and An_expr.has(sp.Integral):
            An_val = An_wave_numeric(lambda xx: f_callable(xx), n, L_=L_)
        else:
            try:
                An_val = float(sp.N(An_expr))
            except Exception:
                if not use_numeric_fallback:
                    raise
                An_val = An_wave_numeric(lambda xx: f_callable(xx), n, L_=L_)
        A_list.append(An_val)

        # B_n
        Bn_expr = Bn_wave_symbolic(g_expr, n, L_=L_, c_=c_)
        if use_numeric_fallback and Bn_expr.has(sp.Integral):
            Bn_val = Bn_wave_numeric(lambda xx: g_callable(xx), n, L_=L_, c_=c_)
        else:
            try:
                Bn_val = float(sp.N(Bn_expr))
            except Exception:
                if not use_numeric_fallback:
                    raise
                Bn_val = Bn_wave_numeric(lambda xx: g_callable(xx), n, L_=L_, c_=c_)
        B_list.append(Bn_val)

    return np.array(A_list, dtype=float), np.array(B_list, dtype=float)


def f_plucked(L_: float = L) -> sp.Expr:
    """
    f(x) = 2x/L for 0<=x<=L/2
           2(L-x)/L for L/2<x<=L
    """
    Lsym = sp.nsimplify(L_)
    return sp.Piecewise(
        (2 * _x / Lsym, _x <= Lsym/2),
        (2 * (Lsym - _x) / Lsym, True),
    )


def run_wave_fixed_case1_plucked(
    N: int = 200,
    nx: int = 800,
) -> None:
    """
    Wave fixed ends, Case (i): Plucked string.
    Uses L=1, c=1 by common.py (as requested in assignment).
    Saves snapshots in figures/wave_fixed/case1/
    """
    outdir = Path(FIGURES_DIR) / "wave_fixed" / "case1"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = f_plucked(L_=L)
    g_expr = sp.Integer(0)

    A, B = compute_AB_wave_fixed(f_expr, g_expr, N=N, L_=L, c_=c, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)

    # Period
    T = 2.0 * L / c
    times = [0.0, T/4.0, T/2.0, 3.0*T/4.0, T]

    # Save initial f(x) as a separate plot (nice for report)
    f_callable = sp.lambdify(_x, f_expr, "numpy")
    u0 = f_callable(x)

    plt.figure()
    plt.plot(x, u0)
    plt.xlabel("x")
    plt.ylabel("u(x,0)")
    plt.title("Wave (fixed ends) Case 1: initial shape (plucked)")
    save_fig(outdir / "initial_condition.png")

    # Snapshots
    for t in times:
        u = u_wave_fixed_series(x, t=float(t), A=A, B=B, L_=L, c_=c)

        plt.figure()
        plt.plot(x, u)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Wave (fixed ends) Case 1 snapshot: t={t}")
        save_fig(outdir / f"snapshot_t_{t}.png")


def g_struck(L_: float = L) -> sp.Expr:
    """g(x) = sin(pi*x/L)"""
    Lsym = sp.nsimplify(L_)
    return sp.sin(sp.pi * _x / Lsym)


def run_wave_fixed_case2_struck(
    N: int = 50,
    nx: int = 800,
) -> None:
    """
    Wave fixed ends, Case (ii): Struck string.
    f(x)=0, g(x)=sin(pi x/L)
    Saves snapshots in figures/wave_fixed/case2/
    """
    outdir = Path(FIGURES_DIR) / "wave_fixed" / "case2"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = sp.Integer(0)
    g_expr = g_struck(L_=L)

    A, B = compute_AB_wave_fixed(f_expr, g_expr, N=N, L_=L, c_=c, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)

    T = 2.0 * L / c
    times = [0.0, T/4.0, T/2.0, 3.0*T/4.0, T]

    # Save g(x) as a reference plot (initial velocity)
    g_callable = sp.lambdify(_x, g_expr, "numpy")
    g0 = g_callable(x)

    plt.figure()
    plt.plot(x, g0)
    plt.xlabel("x")
    plt.ylabel("g(x)=u_t(x,0)")
    plt.title("Wave (fixed ends) Case 2: initial velocity (struck)")
    save_fig(outdir / "initial_velocity.png")

    # Snapshot displacement u(x,t)
    for t in times:
        u = u_wave_fixed_series(x, t=float(t), A=A, B=B, L_=L, c_=c)

        plt.figure()
        plt.plot(x, u)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Wave (fixed ends) Case 2 snapshot: t={t}")
        save_fig(outdir / f"snapshot_t_{t}.png")


def f_mode1(L_: float = L) -> sp.Expr:
    """f(x)=sin(pi*x/L)"""
    Lsym = sp.nsimplify(L_)
    return sp.sin(sp.pi * _x / Lsym)


def g_mode2(L_: float = L) -> sp.Expr:
    """g(x)=sin(2*pi*x/L)"""
    Lsym = sp.nsimplify(L_)
    return sp.sin(2 * sp.pi * _x / Lsym)


def run_wave_fixed_case3_general(
    N: int = 50,
    nx: int = 800,
) -> None:
    """
    Wave fixed ends, Case (iii): General motion.
    f(x)=sin(pi x/L), g(x)=sin(2*pi x/L)
    Saves snapshots in figures/wave_fixed/case3/
    """
    outdir = Path(FIGURES_DIR) / "wave_fixed" / "case3"
    outdir.mkdir(parents=True, exist_ok=True)

    f_expr = f_mode1(L_=L)
    g_expr = g_mode2(L_=L)

    A, B = compute_AB_wave_fixed(f_expr, g_expr, N=N, L_=L, c_=c, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)

    T = 2.0 * L / c
    times = [0.0, T/4.0, T/2.0, 3.0*T/4.0, T]

    # Save f(x) and g(x) reference plots
    f_callable = sp.lambdify(_x, f_expr, "numpy")
    g_callable = sp.lambdify(_x, g_expr, "numpy")

    plt.figure()
    plt.plot(x, f_callable(x))
    plt.xlabel("x")
    plt.ylabel("f(x)=u(x,0)")
    plt.title("Wave (fixed ends) Case 3: initial displacement f(x)")
    save_fig(outdir / "initial_displacement.png")

    plt.figure()
    plt.plot(x, g_callable(x))
    plt.xlabel("x")
    plt.ylabel("g(x)=u_t(x,0)")
    plt.title("Wave (fixed ends) Case 3: initial velocity g(x)")
    save_fig(outdir / "initial_velocity.png")

    # Snapshots
    for t in times:
        u = u_wave_fixed_series(x, t=float(t), A=A, B=B, L_=L, c_=c)

        plt.figure()
        plt.plot(x, u)
        plt.xlabel("x")
        plt.ylabel("u(x,t)")
        plt.title(f"Wave (fixed ends) Case 3 snapshot: t={t}")
        save_fig(outdir / f"snapshot_t_{t}.png")


def wave_energy(
    x: np.ndarray,
    t: float,
    A: np.ndarray,
    B: np.ndarray,
    L_: float = L,
    c_: float = c,
    dt: float = 1e-4,
) -> float:
    """
    Compute E(t) = 0.5 * ∫ [u_t^2 + c^2 u_x^2] dx
    using finite differences:
      u_t ~ (u(x,t+dt)-u(x,t-dt))/(2dt)
      u_x ~ np.gradient(u, x)
    and trapezoidal rule for integral.
    """
    x = np.asarray(x, dtype=float)

    u_plus = u_wave_fixed_series(x, t + dt, A=A, B=B, L_=L_, c_=c_)
    u_minus = u_wave_fixed_series(x, t - dt, A=A, B=B, L_=L_, c_=c_)
    u_t = (u_plus - u_minus) / (2.0 * dt)

    u = u_wave_fixed_series(x, t, A=A, B=B, L_=L_, c_=c_)
    u_x = np.gradient(u, x)

    integrand = (u_t ** 2) + (c_ ** 2) * (u_x ** 2)
    return 0.5 * float(np.trapezoid(integrand, x))


def run_energy_conservation(
    case_name: str,
    f_expr: sp.Expr,
    g_expr: sp.Expr,
    N: int = 200,
    nx: int = 1200,
    t_max: float = 2.0,
    nt: int = 200,
) -> None:
    """
    Compute E(t) over a time grid and plot it.
    Saves to figures/wave_fixed/<case_name>/energy.png
    """
    outdir = Path(FIGURES_DIR) / "wave_fixed" / case_name
    outdir.mkdir(parents=True, exist_ok=True)

    A, B = compute_AB_wave_fixed(f_expr, g_expr, N=N, L_=L, c_=c, use_numeric_fallback=True)

    x = np.linspace(0.0, L, nx)
    t_grid = np.linspace(0.0, t_max, nt)

    E = np.array([wave_energy(x, float(t), A=A, B=B, L_=L, c_=c) for t in t_grid], dtype=float)

    plt.figure()
    plt.plot(t_grid, E)
    plt.xlabel("t")
    plt.ylabel("E(t)")
    plt.title(f"Wave (fixed ends) energy conservation: {case_name}")
    save_fig(outdir / "energy.png")

    # Optional: print relative drift for your console log
    rel_drift = (E.max() - E.min()) / (E.mean() + 1e-15)
    print(f"[{case_name}] Relative energy drift ≈ {rel_drift:.3e}")


def run_energy_case1() -> None:
    run_energy_conservation(
        case_name="case1",
        f_expr=f_plucked(L_=L),
        g_expr=sp.Integer(0),
        N=300,
        t_max=2.0,
        nt=200,
    )


def run_energy_case2() -> None:
    run_energy_conservation(
        case_name="case2",
        f_expr=sp.Integer(0),
        g_expr=g_struck(L_=L),
        N=50,
        t_max=2.0,
        nt=200,
    )


def run_energy_case3() -> None:
    run_energy_conservation(
        case_name="case3",
        f_expr=f_mode1(L_=L),
        g_expr=g_mode2(L_=L),
        N=50,
        t_max=2.0,
        nt=200,
    )
