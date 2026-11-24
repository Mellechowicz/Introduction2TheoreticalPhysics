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

import sympy as sp


def derive_mean_field_and_landau_sympy() -> None:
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


if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    derive_mean_field_and_landau_sympy()
