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



if __name__ == "__main__":
    derive_onsager_2d_sympy()
    lib_ising = load_ising_c_library()
    benchmark_c_vs_python_mc(lib_ising)
