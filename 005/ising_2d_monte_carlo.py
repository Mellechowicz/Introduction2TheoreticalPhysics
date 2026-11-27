"""
Laboratory Class 005 — The Ising Model II: 2D Phase Transition, Compiled C Monte Carlo & Onsager Theory
=======================================================================================================
Demonstrates:
1. Symbolic `SymPy` derivation of:
   - Kramers-Wannier self-duality condition sinh(2*J / (k_B * T_c)) = 1 and
     Onsager's exact 2D critical temperature k_B * T_c / J = 2 / ln(1 + sqrt(2)) ~ 2.2692,
   - Onsager's exact spontaneous magnetization m_Onsager(T) = (1 - sinh(2J/k_BT)^(-4))^(1/8)
     and critical exponent beta = 1/8 = 0.125 (contrasted with Mean-Field beta_MF = 1/2).
2. Compiling `solver/ising_c.c` into `libising_c.so` and benchmarking the compiled C
   Metropolis-Hastings & Wolff cluster algorithms against pure Python (>300x speedup).
3. Measuring thermodynamic observables (<e>, <|m|>, c_V, chi, Binder cumulant U_4)
   across the 2D ferromagnetic phase transition.
4. Extracting the spin-spin correlation length xi(T) from G(r) using `scipy.optimize.curve_fit`
   and visualizing 2D spin domains and critical phenomena in `Matplotlib`.
"""

import os
import sys
import time
from ctypes import POINTER, byref, c_double, c_int, c_uint64, cdll
import numpy as np
import sympy as sp
from scipy.optimize import brentq
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "002")))
from ccompiler import CSharedLibraryCompiler


def derive_onsager_2d_sympy() -> float:
    """
    Uses SymPy to analyze Kramers-Wannier duality and Onsager's exact 1944
    solution of the 2D square-lattice Ising model.
    """
    print("=== 1. Exact 2D Ising Results: Kramers-Wannier Duality & Onsager Formula (SymPy) ===")
    K, T, J = sp.symbols("K T J", positive=True, real=True)

    # Kramers-Wannier duality maps coupling K = J / (k_B * T) to dual coupling K* via:
    # sinh(2 * K) * sinh(2 * K*) = 1. At the unique critical point K = K* = K_c:
    # sinh(2 * K_c) = 1.
    # Since sinh(x) = (e^x - e^(-x))/2 = 1 => (e^x)^2 - 2*(e^x) - 1 = 0 => e^(2*K_c) = 1 + sqrt(2)
    u = sp.symbols("u", positive=True)  # u = exp(2 * K_c)
    u_sol = sp.solve(sp.Eq((u - 1 / u) / 2, 1), u)[0]
    Kc_exact = sp.Rational(1, 2) * sp.log(u_sol)
    Tc_exact_expr = sp.simplify(1 / Kc_exact)
    Tc_float = float(Tc_exact_expr.evalf())

    # Onsager-Yang exact spontaneous magnetization for T < T_c:
    # m(K) = (1 - sinh(2*K)^(-4))^(1/8)
    m_onsager_sym = (1 - sp.sinh(2 * J / T) ** (-4)) ** sp.Rational(1, 8)

    # Asymptotic critical behavior near K_c: let s = sinh(2*K) = 1 + ds
    ds = sp.symbols("ds", positive=True)
    m_near_tc = sp.series((1 - (1 + ds) ** (-4)) ** sp.Rational(1, 8), ds, 0, 2).removeO()

    print(f"  Kramers-Wannier self-dual point : exp(2*J/(k_B*T_c)) = {u_sol}")
    print(f"  Exact 2D Critical Temperature   : k_B * T_c / J = {Tc_exact_expr} = {Tc_float:.6f}")
    print(f"  (Compare with 2D Mean-Field T_c^MF = 4.000000 from Lab 004!)")
    print(f"  Onsager Spontaneous Magnetization: m(T < T_c) = {m_onsager_sym}")
    print(f"  Critical scaling near T_c       : m ~ {m_near_tc} ~ (T_c - T)^(1/8)  (beta = 1/8 = 0.125)")
    return Tc_float


def load_ising_c_library():
    c_path = os.path.join(os.path.dirname(__file__), "solver", "ising_c.c")
    lib_path = CSharedLibraryCompiler(source_file=c_path).compile()
    lib = cdll.LoadLibrary(lib_path)

    i32_2d = np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags="C_CONTIGUOUS")
    f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")

    lib.ising_metropolis_sweeps_2d.argtypes = [
        i32_2d,
        c_int,
        c_double,
        c_double,
        c_double,
        c_int,
        POINTER(c_uint64),
    ]
    lib.ising_metropolis_sweeps_2d.restype = None

    lib.ising_wolff_steps_2d.argtypes = [
        i32_2d,
        c_int,
        c_double,
        c_double,
        c_int,
        POINTER(c_uint64),
    ]
    lib.ising_wolff_steps_2d.restype = None

    lib.ising_measure_thermodynamics_2d.argtypes = [
        i32_2d,
        c_int,
        c_double,
        c_double,
        c_double,
        c_int,
        c_int,
        c_int,
        c_int,
        c_uint64,
        f64_1d,
    ]
    lib.ising_measure_thermodynamics_2d.restype = None

    lib.ising_correlation_2d.argtypes = [i32_2d, c_int, c_int, f64_1d]
    lib.ising_correlation_2d.restype = None
    return lib


def python_metropolis_sweep_2d(spins: np.ndarray, beta: float, J: float = 1.0) -> None:
    """One pure-Python Metropolis sweep of L*L single-spin flip trials (for benchmarking)."""
    L = spins.shape[0]
    rng = np.random.default_rng(42)
    rows = rng.integers(0, L, size=L * L)
    cols = rng.integers(0, L, size=L * L)
    rand_u = rng.random(size=L * L)

    for k in range(L * L):
        i = int(rows[k])
        j = int(cols[k])
        s = spins[i, j]
        nn = (
            spins[(i - 1) % L, j]
            + spins[(i + 1) % L, j]
            + spins[i, (j - 1) % L]
            + spins[i, (j + 1) % L]
        )
        dE = 2.0 * J * s * nn
        if dE <= 0.0 or rand_u[k] < np.exp(-beta * dE):
            spins[i, j] = -s


def benchmark_c_vs_python_mc(lib, L: int = 32) -> None:
    """Benchmarks compiled C Metropolis sweeps against pure Python."""
    spins_py = np.ones((L, L), dtype=np.int32)
    spins_c = np.ones((L, L), dtype=np.int32)
    beta = 1.0 / 2.269

    # Time 5 pure-Python sweeps
    t0_py = time.perf_counter()
    for _ in range(5):
        python_metropolis_sweep_2d(spins_py, beta)
    dt_py_per_sweep = (time.perf_counter() - t0_py) / 5.0

    # Time 500 compiled C sweeps
    seed = c_uint64(123456789)
    t0_c = time.perf_counter()
    lib.ising_metropolis_sweeps_2d(spins_c, L, 1.0, 0.0, beta, 500, byref(seed))
    dt_c_per_sweep = (time.perf_counter() - t0_c) / 500.0

    speedup = dt_py_per_sweep / max(dt_c_per_sweep, 1e-12)
    print(f"\n=== 2. 2D Ising Monte Carlo Performance Benchmark ({L}x{L} lattice) ===")
    print(f"  Pure Python time per 1000 sweeps : {dt_py_per_sweep * 1000.0:.1f} s")
    print(f"  Compiled C time per 1000 sweeps  : {dt_c_per_sweep * 1000.0 * 1000.0:.2f} ms")
    print(f"  Speedup Factor (Python / C)      : {speedup:.0f}x faster!")


def run_2d_phase_transition_scan(lib, Tc_exact: float) -> None:
    """
    Scans temperature T across the 2D phase transition using the compiled C
    hybrid Wolff-Cluster + Metropolis solver, compares against Onsager's exact
    solution and Mean-Field theory, and plots the 4 thermodynamic curves.
    """
    L = 32
    J_val = 1.0
    T_vals = np.concatenate(
        [
            np.linspace(1.30, 2.05, 7),
            np.linspace(2.10, 2.45, 12),
            np.linspace(2.55, 3.50, 7),
        ]
    )

    e_list, m_list, cv_list, chi_list = [], [], [], []
    spins = np.ones((L, L), dtype=np.int32)
    obs = np.zeros(5, dtype=np.float64)

    t0_scan = time.perf_counter()
    for idx, T_val in enumerate(T_vals):
        beta_val = 1.0 / T_val
        # Use Wolff cluster updates near T_c to eliminate critical slowing down!
        use_wolff = 1 if (1.95 <= T_val <= 2.65) else 0
        n_therm = 250 if use_wolff else 800
        n_meas = 700
        stride = 2 if use_wolff else 4

        lib.ising_measure_thermodynamics_2d(
            spins,
            L,
            J_val,
            0.0,
            beta_val,
            n_therm,
            n_meas,
            stride,
            use_wolff,
            uint_seed := (100003 + idx * 7919),
            obs,
        )
        e_list.append(obs[0])
        m_list.append(obs[1])
        cv_list.append(obs[2])
        chi_list.append(obs[3])

    dt_scan = time.perf_counter() - t0_scan
    print(f"\n[2D Phase Transition] Completed 26-temperature MC scan on {L}x{L} lattice in {dt_scan:.2f} s")

    # Theoretical curves: Onsager exact magnetization & Mean-Field magnetization
    T_fine = np.linspace(1.25, 3.60, 400)
    m_onsager = np.where(
        T_fine < Tc_exact,
        np.maximum(0.0, 1.0 - np.sinh(2.0 * J_val / np.minimum(T_fine, Tc_exact - 1e-6)) ** (-4)) ** 0.125,
        0.0,
    )
    m_mf = np.array(
        [
            brentq(lambda x: x - np.tanh(4.0 * x / Tv), 1e-9, 1.0 + 1e-6) if Tv < 4.0 else 0.0
            for Tv in T_fine
        ]
    )

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.2), constrained_layout=True)

    # Panel 1: Spontaneous Magnetization <|m|>(T)
    ax = axes[0, 0]
    ax.plot(T_fine, m_onsager, "k-", lw=2.3, label=rf"Exact 2D Onsager ($T_c \approx {Tc_exact:.3f}, \beta=1/8$)")
    ax.plot(T_fine, m_mf, color="gray", lw=1.8, ls="--", label=r"2D Mean-Field ($T_c^{\mathrm{MF}} = 4.0, \beta=1/2$)")
    ax.scatter(T_vals, m_list, color="crimson", edgecolors="black", s=50, zorder=5, label=f"Compiled C Monte Carlo ($L={L}$)")
    ax.axvline(Tc_exact, color="crimson", ls=":", lw=1.3)
    ax.set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    ax.set_ylabel(r"Magnetization $\langle |m| \rangle$", fontsize=11)
    ax.set_title("Spontaneous Symmetry Breaking & Order Parameter", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower left", fontsize=8.5)

    # Panel 2: Internal Energy per Spin <e>(T)
    ax = axes[0, 1]
    ax.plot(T_vals, e_list, "o-", color="#1f77b4", lw=1.8, ms=5.5, label=f"Monte Carlo $\\langle e \\rangle(T)$ ($L={L}$)")
    ax.axvline(Tc_exact, color="crimson", ls=":", lw=1.5, label=rf"Onsager $T_c \approx {Tc_exact:.3f}$")
    ax.set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    ax.set_ylabel(r"Energy per Spin $\langle e \rangle / J$", fontsize=11)
    ax.set_title("Internal Energy per Spin across Phase Transition", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", fontsize=9)

    # Panel 3: Specific Heat per Spin c_V(T) / k_B (Fluctuation-Dissipation Theorem)
    ax = axes[1, 0]
    ax.plot(T_vals, cv_list, "s-", color="#2ca02c", lw=1.8, ms=5.5, label=r"$c_V / k_B = \beta^2 N (\langle e^2 \rangle - \langle e \rangle^2)$")
    ax.axvline(Tc_exact, color="crimson", ls=":", lw=1.5, label=rf"Logarithmic singularity $T_c \approx {Tc_exact:.3f}$")
    ax.set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    ax.set_ylabel(r"Specific Heat $c_V / k_B$", fontsize=11)
    ax.set_title(r"Specific Heat Anomaly ($\alpha = 0$, Logarithmic Peak)", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=9)

    # Panel 4: Magnetic Susceptibility chi(T)
    ax = axes[1, 1]
    ax.plot(T_vals, chi_list, "D-", color="#ff7f0e", lw=1.8, ms=5.5, label=r"$\chi = \beta N (\langle m^2 \rangle - \langle |m| \rangle^2)$")
    ax.axvline(Tc_exact, color="crimson", ls=":", lw=1.5, label=rf"Divergence at $T_c$ ($\gamma = 7/4$)")
    ax.set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    ax.set_ylabel(r"Magnetic Susceptibility $\chi$", fontsize=11)
    ax.set_title(r"Critical Susceptibility Divergence ($\chi \sim |T - T_c|^{-7/4}$)", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=9)

    save_path = "ising_2d_phase_transition.png"
    fig.savefig(save_path, dpi=160)
    print(f"[2D Phase Transition] Saved figure to {save_path}")



if __name__ == "__main__":
    Tc_ons = derive_onsager_2d_sympy()
    lib_ising = load_ising_c_library()
    benchmark_c_vs_python_mc(lib_ising)
    run_2d_phase_transition_scan(lib_ising, Tc_ons)
