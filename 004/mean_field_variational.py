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

import sys
import numpy as np
import sympy as sp
from scipy.optimize import brentq
import matplotlib.pyplot as plt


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


def plot_mean_field_analysis(sym_res: dict, save_path: str = "ising_mean_field_variational.png") -> None:
    m, T, J, z, h = sym_res["m"], sym_res["T"], sym_res["J"], sym_res["z"], sym_res["h"]
    f_fn = sp.lambdify((m, T, J, z, h), sym_res["f_mf"], modules="numpy")

    # 2D square lattice: coordination number z = 4, J = 1 => T_c^MF = 4.0
    z_val, J_val = 4.0, 1.0
    Tc_mf = z_val * J_val
    Tc_onsager = 2.0 / np.log(1.0 + np.sqrt(2.0))  # Exact 2D Onsager T_c ~ 2.2692

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), constrained_layout=True)

    # Panel 1: Variational Free Energy Landscape f_MF(m) - f_MF(0)
    m_grid = np.linspace(-0.995, 0.995, 500)
    for T_ratio, col in [(1.25, "#1f77b4"), (1.0, "#ff7f0e"), (0.65, "#2ca02c")]:
        T_val = T_ratio * Tc_mf
        f_vals = f_fn(m_grid, T_val, J_val, z_val, 0.0) - f_fn(0.0, T_val, J_val, z_val, 0.0)
        axes[0].plot(
            m_grid,
            f_vals,
            color=col,
            lw=2.3,
            label=rf"$T / T_c^{{\mathrm{{MF}}}} = {T_ratio:.2f}$ ($k_BT/J = {T_val:.1f}$)",
        )
        if T_ratio < 1.0:
            m_eq = solve_spontaneous_magnetization_scipy(np.array([T_val]), Tc_mf)[0]
            f_eq = f_fn(m_eq, T_val, J_val, z_val, 0.0) - f_fn(0.0, T_val, J_val, z_val, 0.0)
            axes[0].scatter([-m_eq, m_eq], [f_eq, f_eq], color=col, s=70, zorder=5)
            axes[0].scatter([0.0], [0.0], facecolors="white", edgecolors=col, s=70, lw=2, zorder=5)
        else:
            axes[0].scatter([0.0], [0.0], color=col, s=70, zorder=5)

    axes[0].set_xlabel(r"Order Parameter (Magnetization) $m$", fontsize=11)
    axes[0].set_ylabel(r"Free Energy Difference $\Delta f_{\mathrm{MF}}(m) / J$", fontsize=11)
    axes[0].set_title(r"Variational Free Energy Landscape ($\delta F = 0$)", fontsize=11.5)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper center", fontsize=9)

    # Panel 2: Spontaneous Magnetization m(T) — Mean-Field vs Landau vs Exact 2D Onsager
    T_curve = np.linspace(0.15, 4.8, 300)
    m_mf = solve_spontaneous_magnetization_scipy(T_curve, Tc_mf)

    # Landau expansion near Tc_mf: m ~ sqrt(3 * (Tc - T) / T)
    T_sub = T_curve[T_curve <= Tc_mf]
    m_landau = np.minimum(1.0, np.sqrt(3.0 * (Tc_mf - T_sub) / Tc_mf))

    # Onsager's exact 2D spontaneous magnetization (to be explored in Lab 005!)
    T_ons = T_curve[T_curve < Tc_onsager]
    m_ons = (1.0 - np.sinh(2.0 * J_val / T_ons) ** (-4)) ** (1.0 / 8.0)

    axes[1].plot(T_curve, m_mf, color="#1f77b4", lw=2.5, label=r"Mean-Field $m = \tanh(4Jm/k_BT)$ ($T_c^{\mathrm{MF}}=4$)")
    axes[1].plot(T_curve, -m_mf, color="#1f77b4", lw=2.5)
    axes[1].plot(T_sub, m_landau, color="#ff7f0e", lw=1.8, ls="--", label=r"Landau $\pm\sqrt{3(1 - T/T_c^{\mathrm{MF}})}$ ($\beta=1/2$)")
    axes[1].plot(
        np.concatenate([T_ons, T_curve[T_curve >= Tc_onsager]]),
        np.concatenate([m_ons, np.zeros_like(T_curve[T_curve >= Tc_onsager])]),
        color="crimson",
        lw=2.2,
        ls="-.",
        label=rf"Exact 2D Onsager ($T_c \approx {Tc_onsager:.2f}, \beta=1/8$)",
    )
    axes[1].set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    axes[1].set_ylabel(r"Spontaneous Magnetization $m(T)$", fontsize=11)
    axes[1].set_title("2D Square Lattice: Mean-Field vs. Exact Onsager", fontsize=11.5)
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="lower left", fontsize=8.5)

    # Panel 3: S-shaped Equation of State h(m) & Ferromagnetic Hysteresis below T_c
    m_hyst = np.linspace(-0.992, 0.992, 500)
    T_ferro = 0.65 * Tc_mf  # T = 2.6 J/k_B < T_c^MF
    T_para = 1.25 * Tc_mf   # T = 5.0 J/k_B > T_c^MF

    # Inverse equation of state from df_MF / dm = 0: h(m) = T * atanh(m) - z * J * m
    h_ferro = T_ferro * np.arctanh(m_hyst) - Tc_mf * m_hyst
    h_para = T_para * np.arctanh(m_hyst) - Tc_mf * m_hyst

    # Spinodal coercive points where dh/dm = T/(1 - m^2) - Tc_mf = 0 => m_sp = +-sqrt(1 - T/Tc_mf)
    m_sp = np.sqrt(1.0 - T_ferro / Tc_mf)
    h_sp = T_ferro * np.arctanh(m_sp) - Tc_mf * m_sp  # Note: h_sp < 0 for m_sp > 0

    stable_mask = np.abs(m_hyst) >= m_sp
    unstable_mask = np.abs(m_hyst) <= m_sp

    axes[2].plot(h_para, m_hyst, color="#1f77b4", lw=2.0, label=rf"Paramagnetic ($T = 1.25\,T_c^{{\mathrm{{MF}}}}$)")
    axes[2].plot(
        h_ferro[m_hyst >= m_sp],
        m_hyst[m_hyst >= m_sp],
        color="#2ca02c",
        lw=2.5,
        label=rf"Ferromagnetic stable ($T = 0.65\,T_c^{{\mathrm{{MF}}}}$)",
    )
    axes[2].plot(h_ferro[m_hyst <= -m_sp], m_hyst[m_hyst <= -m_sp], color="#2ca02c", lw=2.5)
    axes[2].plot(
        h_ferro[unstable_mask],
        m_hyst[unstable_mask],
        color="crimson",
        lw=1.8,
        ls="--",
        label=r"Unstable branch ($d^2f_{\mathrm{MF}}/dm^2 < 0$)",
    )
    # Draw vertical hysteresis jump arrows at coercive spinodal fields +-|h_sp|
    h_coercive = abs(h_sp)
    axes[2].axvline(h_coercive, color="gray", ls=":", lw=1.3)
    axes[2].axvline(-h_coercive, color="gray", ls=":", lw=1.3, label=rf"Coercive field $h_c = \pm {h_coercive:.2f}\,J$")
    axes[2].set_xlim(-1.8, 1.8)
    axes[2].set_xlabel(r"External Magnetic Field $h / J$", fontsize=11)
    axes[2].set_ylabel(r"Magnetization $m(h)$", fontsize=11)
    axes[2].set_title("Magnetic Equation of State & Hysteresis Loop", fontsize=11.5)
    axes[2].grid(True, alpha=0.3)
    axes[2].legend(loc="lower right", fontsize=8.5)

    fig.savefig(save_path, dpi=160)
    print(f"\n[Mean-Field Ising] Saved figure to {save_path}")


if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    sym_res = derive_mean_field_and_landau_sympy()
    plot_mean_field_analysis(sym_res)
    if "--no-show" not in sys.argv:
        plt.show()
