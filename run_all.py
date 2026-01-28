from __future__ import annotations

from src.dalembert import make_dalembert_animation, verify_dalembert_symbolic
from src.heat_dirichlet import (
    run_case1_dirichlet,
    run_case2_dirichlet,
    run_case3_dirichlet,
    run_convergence_case1,
    run_convergence_case2,
    run_convergence_case3,
    run_metrics_case1,
    run_metrics_case2,
    run_metrics_case3,
)
from src.heat_neumann import run_neumann_problem2_visualization, verify_long_time_limit_problem2
from src.wave_fixed import (
    run_energy_case1,
    run_energy_case2,
    run_energy_case3,
    run_wave_fixed_case1_plucked,
    run_wave_fixed_case2_struck,
    run_wave_fixed_case3_general,
)


def main() -> None:
    # -------- Part A: Heat (Dirichlet) --------
    run_case1_dirichlet(N=50, nx=500)
    run_case2_dirichlet(N=200, nx=600)
    run_case3_dirichlet(N=300, nx=800)

    run_convergence_case1()
    run_convergence_case2()
    run_convergence_case3()

    run_metrics_case1()
    run_metrics_case2()
    run_metrics_case3()

    # -------- Part A: Heat (Neumann) --------
    run_neumann_problem2_visualization(N=50, nx=800)
    verify_long_time_limit_problem2(N=50, nx=800, t_large=10.0)

    # -------- Part B: Wave (fixed ends) --------
    run_wave_fixed_case1_plucked(N=200, nx=1000)
    run_wave_fixed_case2_struck(N=50, nx=1000)
    run_wave_fixed_case3_general(N=50, nx=1000)

    run_energy_case1()
    run_energy_case2()
    run_energy_case3()

    # -------- Part B: D'Alembert --------
    verify_dalembert_symbolic(verbose=False)
    make_dalembert_animation(filename="dalembert_gaussian.gif")

    print("All tasks executed. Check figures/ for outputs.")

if __name__ == "__main__":
    main()
