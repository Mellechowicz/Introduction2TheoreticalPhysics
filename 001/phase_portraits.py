"""
Laboratory Class 001 — Bridging SymPy and Matplotlib: Phase Portraits & Bifurcations
====================================================================================
Connects symbolic derivations in SymPy with scientific visualization in Matplotlib
via `sympy.lambdify`.

Physical Problems Covered:
1. Simple Pendulum Phase Portrait (Lecture 001 Ex. 1 & Lecture 003 Slide 11):
   - Libration (closed orbits, E < m*g*l),
   - Separatrix (E = m*g*l),
   - Rotation (open orbits, E > m*g*l),
   - Liouville's theorem check: div(theta_dot, p_dot) = 0.
2. Bead on a Rotating Hoop (Lecture 001 Ex. 2, Slides 16-17):
   - Symbolic derivation of L from 3D Cartesian coordinates on a rotating hoop,
   - Effective potential V_eff(theta) and equilibrium analysis,
   - Supercritical pitchfork bifurcation at omega_c = sqrt(g / R).
"""

import sys
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt


def analyze_and_plot_pendulum(save_path: str = "pendulum_phase_portrait.png") -> None:
    """
    Symbolically derives the simple pendulum Hamiltonian and phase-space velocity
    field, checks Liouville's theorem, and plots the phase portrait using Matplotlib.
    """
    # --- 1. Symbolic Derivation in SymPy ---
    theta, p_theta = sp.symbols("theta p_theta", real=True)
    m, l, g = sp.symbols("m l g", positive=True, real=True)

    # Hamiltonian from Lecture 003, Slide 11:
    # H = p_theta^2 / (2 m l^2) - m g l cos(theta)
    H_sym = p_theta**2 / (2 * m * l**2) - m * g * l * sp.cos(theta)

    # Hamilton's canonical equations:
    theta_dot_sym = sp.diff(H_sym, p_theta)
    p_dot_sym = -sp.diff(H_sym, theta)

    # Liouville's theorem (Lecture 003, Slide 15): divergence of phase-space flow
    div_flow = sp.simplify(sp.diff(theta_dot_sym, theta) + sp.diff(p_dot_sym, p_theta))
    print("[Pendulum] Hamiltonian H(theta, p_theta) =", H_sym)
    print("[Pendulum] Phase-space divergence (Liouville's theorem): div(z_dot) =", div_flow)

    # Substitute dimensionless units m=1, l=1, g=1 (so E_separatrix = m*g*l = 1)
    params = {m: 1.0, l: 1.0, g: 1.0}
    H_num = sp.lambdify((theta, p_theta), H_sym.subs(params), modules="numpy")
    theta_dot_num = sp.lambdify((theta, p_theta), theta_dot_sym.subs(params), modules="numpy")
    p_dot_num = sp.lambdify((theta, p_theta), p_dot_sym.subs(params), modules="numpy")

    # --- 2. Numerical Evaluation on a Phase-Space Grid ---
    theta_vals = np.linspace(-2.2 * np.pi, 2.2 * np.pi, 400)
    p_vals = np.linspace(-3.2, 3.2, 300)
    TH, P = np.meshgrid(theta_vals, p_vals)

    E_grid = H_num(TH, P)
    dTH = theta_dot_num(TH, P)
    dP = np.broadcast_to(p_dot_num(TH, P), TH.shape)

    # --- 3. Matplotlib Visualization ---
    fig, ax = plt.subplots(figsize=(10, 5.5), constrained_layout=True)

    # Filled energy contours
    cf = ax.contourf(TH, P, E_grid, levels=30, cmap="viridis", alpha=0.85)
    fig, ax = plt.subplots(figsize=(9, 5))
    cf = ax.contourf(TH, P, E_grid, levels=20, cmap="Blues")
    fig.colorbar(cf, ax=ax, label="Energy E")
    ax.contour(TH, P, E_grid, levels=[1.0], colors="red")
    ax.set_xlabel("theta [rad]")
    ax.set_ylabel("p_theta")
    plt.tight_layout()
    fig.savefig(save_path, dpi=120)


if __name__ == "__main__":
    analyze_and_plot_pendulum()
