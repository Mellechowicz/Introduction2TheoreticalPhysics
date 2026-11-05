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
    cbar = fig.colorbar(cf, ax=ax, label=r"Dimensionless Energy $E / (mg\ell)$")

    # Phase-space streamlines (Hamiltonian vector field)
    ax.streamplot(
        theta_vals,
        p_vals,
        dTH,
        dP,
        color="white",
        linewidth=0.8,
        density=1.4,
        arrowsize=0.9,
    )

    # Highlight the separatrix E = +m*g*l = +1.0 (Lecture 003, Slide 11)
    ax.contour(
        TH,
        P,
        E_grid,
        levels=[1.0],
        colors="crimson",
        linewidths=2.5,
        linestyles="--",
    )
    ax.plot([], [], color="crimson", lw=2.5, ls="--", label=r"Separatrix ($E = +mg\ell$)")

    # Mark stable centers (theta = 2n*pi) and unstable saddles (theta = (2n+1)*pi)
    stable_thetas = [-2 * np.pi, 0.0, 2 * np.pi]
    unstable_thetas = [-np.pi, np.pi]
    ax.scatter(
        stable_thetas,
        np.zeros_like(stable_thetas),
        color="lime",
        edgecolors="black",
        s=80,
        zorder=5,
        label=r"Stable equilibria ($E = -mg\ell$)",
    )
    ax.scatter(
        unstable_thetas,
        np.zeros_like(unstable_thetas),
        color="red",
        edgecolors="black",
        marker="D",
        s=75,
        zorder=5,
        label=r"Unstable saddle points ($E = +mg\ell$)",
    )

    ax.set_xticks(
        [-2 * np.pi, -np.pi, 0, np.pi, 2 * np.pi],
        [r"$-2\pi$", r"$-\pi$", r"$0$", r"$\pi$", r"$2\pi$"],
    )
    ax.set_xlabel(r"Angle $\theta$ [rad]", fontsize=12)
    ax.set_ylabel(r"Canonical Momentum $p_\theta / (m\ell^2\sqrt{g/\ell})$", fontsize=12)
    ax.set_title(
        r"Simple Pendulum Phase Portrait: $H(\theta, p_\theta) = \frac{p_\theta^2}{2m\ell^2} - mg\ell\cos\theta$",
        fontsize=13,
    )
    ax.legend(loc="upper right", framealpha=0.95)
    fig.savefig(save_path, dpi=160)
    print(f"[Pendulum] Saved phase portrait to {save_path}")



if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    analyze_and_plot_pendulum()
    plt.show()
