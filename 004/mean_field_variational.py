"""
Laboratory Class 004 — The Ising Model I: Variational Mean-Field & Landau Theory
================================================================================
Connects the Variational Principle of Theoretical Physics (Lectures 001-003)
to the Statistical Mechanics of Phase Transitions in the Ising Model:

1. Formulates the Bragg-Williams variational Helmholtz free energy per spin
   f_MF(m; T, h) = u_MF(m) - T * s_MF(m) in `SymPy`.
2. Applies the stationarity condition df_MF / dm = 0 in `SymPy` to derive the
   self-consistent Curie-Weiss equation: m = tanh((z * J * m + h) / (k_B * T)).
3. Expands f_MF(m) in a Taylor series around m = 0 (`sp.series`) to derive
   Landau's theory of second-order phase transitions and the critical exponents
   beta = 1/2, gamma = 1, delta = 3.
4. Solves the self-consistent equation numerically using `scipy.optimize.brentq`
   and visualizes the double-well free energy bifurcation, magnetization m(T),
   and magnetic hysteresis loop m(h) in `Matplotlib`.
"""

import numpy as np
import sympy as sp
from scipy.optimize import brentq


def derive_mean_field_and_landau_sympy() -> dict:
    """
    Symbolically derives the Curie-Weiss self-consistent equation, the Landau
    free energy polynomial expansion, and the mean-field critical exponents.
    """
    print("=== 1. Variational Mean-Field (Bragg-Williams) & Landau Theory (SymPy) ===")
    m, T, J, z, h = sp.symbols("m T J z h", real=True)
    # Set k_B = 1 (temperature T measured in energy units)
    u_mf = -sp.Rational(1, 2) * z * J * m**2 - h * m
    s_mf = -(
        (1 + m) / 2 * sp.log((1 + m) / 2)
        + (1 - m) / 2 * sp.log((1 - m) / 2)
    )
    f_mf = u_mf - T * s_mf

    # Variational principle: stationary free energy df_MF / dm = 0
    df_dm = sp.simplify(sp.diff(f_mf, m))
    d2f_dm2 = sp.simplify(sp.diff(df_dm, m))

    print("\n[A] Bragg-Williams Free Energy per Spin f_MF(m) = u_MF(m) - T * s_MF(m):")
    sp.pprint(f_mf)

    print("\n[B] Variational Stationarity Condition df_MF / dm = 0:")
    print("  df_MF / dm =", df_dm, "= 0")
    print("  => (T/2) * ln((1+m)/(1-m)) = T * atanh(m) = z*J*m + h")
    print("  => Self-consistent Curie-Weiss equation: m = tanh((z*J*m + h) / T)")

    # Landau expansion around m = 0 via SymPy series
    landau_series = sp.series(f_mf, m, 0, 6).removeO()
    print("\n[C] Landau Taylor Expansion of f_MF(m) around m = 0 (up to O(m^4)):")
    sp.pprint(sp.collect(sp.expand(landau_series), m))

    # Critical temperature T_c^MF where quadratic coefficient (d2f/dm2 at m=0) vanishes:
    quad_coeff = sp.simplify(d2f_dm2.subs(m, 0))
    Tc_mf = sp.solve(sp.Eq(quad_coeff, 0), T)[0]
    print(f"\n[D] Critical Temperature from d^2 f_MF / dm^2 |_{{m=0}} = {quad_coeff} = 0:")
    print(f"  => T_c^MF = {Tc_mf}  (For 2D square lattice z = 4 => k_B * T_c^MF / J = 4)")

    # Solve Landau equation df_Landau / dm = (T - z*J)*m + (T/3)*m^3 = 0 for T < T_c
    df_landau_h0 = (T - z * J) * m + sp.Rational(1, 3) * T * m**3
    m_landau_sol = sp.solve(sp.Eq(df_landau_h0 / m, 0), m)
    print(f"  => Near T_c (h = 0), spontaneous magnetization m(T) = +- {m_landau_sol[1]} ~ (T_c - T)^(1/2) (beta_MF = 1/2)")

    return {
        "m": m,
        "T": T,
        "J": J,
        "z": z,
        "h": h,
        "f_mf": f_mf,
        "df_dm": df_dm,
    }


def solve_spontaneous_magnetization_scipy(T_grid: np.ndarray, Tc_val: float = 4.0) -> np.ndarray:
    """
    Solves m = tanh(Tc_val * m / T) for the non-negative spontaneous magnetization
    m_0(T) >= 0 using `scipy.optimize.brentq`.
    """
    m_sol = np.zeros_like(T_grid, dtype=np.float64)
    for idx, T_val in enumerate(T_grid):
        if T_val >= Tc_val:
            m_sol[idx] = 0.0
        else:
            root = brentq(lambda x: x - np.tanh(Tc_val * x / T_val), 1e-9, 1.0 + 1e-6)
            m_sol[idx] = min(root, 1.0)
    return m_sol



if __name__ == "__main__":
    derive_mean_field_and_landau_sympy()
    print(solve_spontaneous_magnetization_scipy(np.array([2.0, 3.0, 4.5])))
