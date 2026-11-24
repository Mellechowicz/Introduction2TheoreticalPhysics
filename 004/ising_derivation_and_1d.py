"""
Laboratory Class 004 — The Ising Model I: Physical Derivation & Exact 1D Transfer Matrix
========================================================================================
Demonstrates:
1. Symbolic derivation of the Ising Hamiltonian in `SymPy` from two physical systems:
   (A) Classical electrodynamics of localized magnetic dipoles with exchange coupling
       and strong uniaxial crystal anisotropy in an external magnetic field B.
   (B) The Grand Canonical Lattice Gas / Binary Alloy model with occupation numbers
       n_i in {0, 1} via the spin mapping n_i = (1 + s_i) / 2.
2. Exact analytical solution of the 1D Ising ring in `SymPy` via the 2x2 Transfer Matrix:
   - Eigenvalues lambda_+, lambda_-,
   - Partition function Z_N = Tr(T^N) = lambda_+^N + lambda_-^N,
   - Free energy f(T, h), internal energy u(T), specific heat c_V(T),
     magnetization m(T, h), susceptibility chi(T), and correlation length xi(T).
3. Numerical verification comparing the Transfer Matrix formula against exact
   brute-force summation over all 2^N spin microstates, visualized in `Matplotlib`.
"""

import itertools
import sys
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt


def derive_ising_from_physical_cases() -> None:
    """
    Uses SymPy to derive the Ising Hamiltonian from:
      Case A: Anisotropic Heisenberg + Magnetic Dipole-Dipole interaction on an easy-axis lattice.
      Case B: Grand Canonical Lattice Gas (n_i in {0, 1}) -> Ising spin mapping s_i in {-1, +1}.
    """
    print("=== 1. Deriving the Ising Hamiltonian from Physical Cases (SymPy) ===")

    # --- Case A: Magnetic Dipoles + Exchange + Uniaxial Easy-Axis Anisotropy ---
    J_ex, K_dip, D_anis, mu_B, B_z = sp.symbols("J_ex K_dip D_anis mu_B B_z", real=True)
    sx1, sy1, sz1, sx2, sy2, sz2 = sp.symbols("S_{1x} S_{1y} S_{1z} S_{2x} S_{2y} S_{2z}", real=True)

    # Two nearest-neighbor spins along the z-axis with exchange, dipolar, anisotropy, and Zeeman terms:
    H_pair_full = (
        -J_ex * (sx1 * sx2 + sy1 * sy2 + sz1 * sz2)
        - K_dip * (2 * sz1 * sz2 - sx1 * sx2 - sy1 * sy2)
        - D_anis * (sz1**2 + sz2**2)
        - mu_B * B_z * (sz1 + sz2)
    )
    # In the strong uniaxial easy-axis limit (D_anis >> J_ex), transverse components freeze out
    # (S_ix = S_iy = 0) and S_iz = s_i in {-1, +1} (so s_i^2 = 1):
    s1, s2 = sp.symbols("s_1 s_2", real=True)
    H_pair_ising = sp.simplify(
        H_pair_full.subs({sx1: 0, sy1: 0, sx2: 0, sy2: 0, sz1: s1, sz2: s2, s1**2: 1, s2**2: 1})
    )
    print("\n[Case A] Magnetic Dipoles + Exchange in the Uniaxial Easy-Axis Limit (S_x = S_y = 0):")
    print("  Full 2-spin Hamiltonian H_12 =", H_pair_full)
    print("  Reduced Ising form (s_i^2=1) =", H_pair_ising)
    print("  => Effective Ising coupling J = J_ex + 2*K_dip, Zeeman field h = mu_B * B_z")

    # --- Case B: Lattice Gas / Binary Alloy Isomorphism ---
    # Consider a single bond <i, j> on a lattice of coordination number z.
    # Each bond contributes: -eps * n_i * n_j - (mu_chem / z) * (n_i + n_j)
    eps, mu_chem, z = sp.symbols("epsilon mu_chem z", positive=True, real=True)
    n1, n2 = sp.symbols("n_1 n_2", real=True)

    H_bond_lg = -eps * n1 * n2 - (mu_chem / z) * (n1 + n2)
    # Substitute n_i = (1 + s_i) / 2 where s_i in {-1, +1}
    H_bond_spin = sp.expand(H_bond_lg.subs({n1: (1 + s1) / 2, n2: (1 + s2) / 2}))

    # Collect coefficients of (s1 * s2) and linear term s1 (setting s2=0 to exclude s1*s2)
    coeff_s1s2 = H_bond_spin.coeff(s1 * s2)
    coeff_s1 = H_bond_spin.subs(s2, 0).coeff(s1)
    const_bond = H_bond_spin.subs({s1: 0, s2: 0})

    J_eff = -coeff_s1s2
    # Each site belongs to z bonds, so total linear coefficient per site is z * coeff_s1 = -h_eff
    h_eff = sp.simplify(-z * coeff_s1)

    print("\n[Case B] Lattice Gas (n_i in {0, 1}) to Ising (s_i in {-1, +1}) Mapping:")
    print("  Lattice-gas bond Hamiltonian H_bond(n_1, n_2) =", H_bond_lg)
    print("  After substituting n_i = (1 + s_i)/2          =", H_bond_spin)
    print(f"  => Effective Ising exchange J = {J_eff}")
    print(f"  => Effective magnetic field h = {h_eff}  (Liquid-gas coexistence at h = 0 => mu_chem = -z*epsilon/2)")
    print(f"  => Constant energy shift per bond = {const_bond}")


def solve_1d_ising_transfer_matrix() -> dict:
    """
    Symbolically solves the 1D Ising model with periodic boundary conditions
    (s_{N+1} = s_1) using the 2x2 Transfer Matrix method in SymPy.
    """
    print("\n=== 2. Exact Solution of the 1D Ising Model via Transfer Matrix (SymPy) ===")
    beta, J, h = sp.symbols("beta J h", real=True)

    # 2x2 Transfer matrix T_{s, s'} = exp(beta * J * s * s' + beta * h * (s + s') / 2)
    T_mat = sp.Matrix(
        [
            [sp.exp(beta * (J + h)), sp.exp(-beta * J)],
            [sp.exp(-beta * J), sp.exp(beta * (J - h))],
        ]
    )

    print("\n[A] 2x2 Transfer Matrix T:")
    sp.pprint(T_mat)

    # Characteristic eigenvalues of T
    tr_T = sp.simplify(T_mat.trace())
    det_T = sp.simplify(T_mat.det())
    disc = sp.simplify((tr_T / 2) ** 2 - det_T)

    # Express neatly in terms of cosh(beta*h) and sinh(beta*h)
    lam_plus = sp.exp(beta * J) * sp.cosh(beta * h) + sp.sqrt(
        sp.exp(2 * beta * J) * sp.sinh(beta * h) ** 2 + sp.exp(-2 * beta * J)
    )
    lam_minus = sp.exp(beta * J) * sp.cosh(beta * h) - sp.sqrt(
        sp.exp(2 * beta * J) * sp.sinh(beta * h) ** 2 + sp.exp(-2 * beta * J)
    )

    print("\n[B] Transfer Matrix Eigenvalues (lambda_+ > lambda_-):")
    print("  lambda_+ =", lam_plus)
    print("  lambda_- =", lam_minus)

    # Thermodynamic limit (N -> infinity): free energy per spin f = -(1/beta) * ln(lambda_+)
    f_inf = -sp.log(lam_plus) / beta

    # Exact magnetization per spin m(T, h) = -df/dh = (1/beta) * d(ln lambda_+)/dh
    m_exact = sp.simplify(-sp.diff(f_inf, h))

    # Zero-field (h = 0) thermodynamic functions
    lam_p_h0 = sp.simplify(lam_plus.subs(h, 0))  # 2 * cosh(beta * J)
    lam_m_h0 = sp.simplify(lam_minus.subs(h, 0))  # 2 * sinh(beta * J)

    # Internal energy per spin at h = 0: u = -d(ln lambda_+)/d(beta)
    u_h0 = sp.simplify(-sp.diff(sp.log(2 * sp.cosh(beta * J)), beta))
    # Heat capacity per spin at h = 0: c_V / k_B = -beta^2 * du/d(beta)
    cv_h0 = sp.simplify(-beta**2 * sp.diff(u_h0, beta))
    # Zero-field magnetic susceptibility chi = dm/dh |_{h=0}
    chi_h0 = sp.simplify(sp.diff(m_exact, h).subs(h, 0))

    print("\n[C] Exact 1D Thermodynamic Observables (N -> infinity):")
    print("  Magnetization m(beta, h)       =", m_exact)
    print("  Zero-field magnetization m(h=0)=", m_exact.subs(h, 0), " (NO spontaneous magnetization for any T > 0!)")
    print("  Internal energy u(beta, h=0)   =", u_h0)
    print("  Specific heat c_V/k_B (h=0)    =", cv_h0)
    print("  Susceptibility chi(beta, h=0)  =", chi_h0, "= beta * exp(2 * beta * J)")

    return {
        "beta": beta,
        "J": J,
        "h": h,
        "lam_plus": lam_plus,
        "lam_minus": lam_minus,
        "m_exact": m_exact,
        "u_h0": u_h0,
        "cv_h0": cv_h0,
        "chi_h0": chi_h0,
    }


def exact_enumeration_1d_ring(N: int, J_val: float, h_val: float, T_grid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Computes exact partition function Z_N, internal energy per spin u_N(T),
    and magnetization per spin m_N(T, h) by brute-force summation over all
    2^N spin configurations of a 1D ring of length N.
    """
    all_states = np.array(list(itertools.product([-1, 1], repeat=N)), dtype=np.float64)
    # Periodic boundary condition: s_i * s_{(i+1)%N}
    bond_sums = np.sum(all_states * np.roll(all_states, -1, axis=1), axis=1)
    mag_sums = np.sum(all_states, axis=1)

    energies = -J_val * bond_sums - h_val * mag_sums
    E_min = np.min(energies)

    u_list = []
    m_list = []
    for T in T_grid:
        beta_val = 1.0 / T
        weights = np.exp(-beta_val * (energies - E_min))
        Z = np.sum(weights)
        u_list.append(np.sum(energies * weights) / (N * Z))
        m_list.append(np.sum(mag_sums * weights) / (N * Z))

    return np.array(u_list), np.array(m_list)


def plot_1d_ising_results(sym_res: dict, save_path: str = "ising_1d_transfer_matrix.png") -> None:
    beta, J, h = sym_res["beta"], sym_res["J"], sym_res["h"]

    # Convert symbolic SymPy formulas to fast NumPy functions via lambdify
    lam_p_fn = sp.lambdify((beta, J, h), sym_res["lam_plus"], modules="numpy")
    lam_m_fn = sp.lambdify((beta, J, h), sym_res["lam_minus"], modules="numpy")
    m_inf_fn = sp.lambdify((beta, J, h), sym_res["m_exact"], modules="numpy")
    u_inf_fn = sp.lambdify((beta, J), sym_res["u_h0"], modules="numpy")
    cv_inf_fn = sp.lambdify((beta, J), sym_res["cv_h0"], modules="numpy")

    J_val = 1.0
    T_grid = np.linspace(0.25, 4.0, 200)
    beta_grid = 1.0 / T_grid

    # Verify finite-N transfer matrix Z_N = lambda_+^N + lambda_-^N against brute-force enumeration (N = 10)
    N_ring = 10
    h_test = 0.35
    T_pts = np.linspace(0.4, 3.8, 18)
    u_enum, m_enum = exact_enumeration_1d_ring(N_ring, J_val, h_test, T_pts)

    # Transfer matrix finite-N magnetization via central difference of (1/N)*T*ln(lambda_+^N + lambda_-^N)
    dh = 1e-6
    b_pts = 1.0 / T_pts
    Z_plus = lam_p_fn(b_pts, J_val, h_test + dh) ** N_ring + lam_m_fn(b_pts, J_val, h_test + dh) ** N_ring
    Z_minus = lam_p_fn(b_pts, J_val, h_test - dh) ** N_ring + lam_m_fn(b_pts, J_val, h_test - dh) ** N_ring
    m_tm_finite = (np.log(Z_plus) - np.log(Z_minus)) / (2.0 * dh * N_ring * b_pts)

    max_enum_diff = np.max(np.abs(m_enum - m_tm_finite))
    print(f"\n[Verification] Max difference between 2^{N_ring} brute-force sum and Transfer Matrix Tr(T^{N_ring}): {max_enum_diff:.3e}")

    # Plot 3-panel summary
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), constrained_layout=True)

    # Panel 1: Energy u(T) and Specific Heat c_V(T) at h = 0
    axes[0].plot(T_grid, u_inf_fn(beta_grid, J_val), color="#1f77b4", lw=2.3, label=r"Internal energy $u(T)/J = -\tanh(J/k_BT)$")
    axes[0].plot(T_grid, cv_inf_fn(beta_grid, J_val), color="crimson", lw=2.3, label=r"Specific heat $c_V(T)/k_B$ (Schottky peak)")
    axes[0].set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    axes[0].set_ylabel("Energy & Heat Capacity per Spin", fontsize=11)
    axes[0].set_title("1D Ising Model ($h = 0$): Energy & Specific Heat", fontsize=11.5)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="center right", fontsize=9)

    # Panel 2: Magnetization Isotherms m(T, h) & Finite-N Brute-Force Verification
    for h_val, col in [(0.0, "black"), (0.1, "#1f77b4"), (0.35, "#2ca02c"), (0.8, "#ff7f0e")]:
        m_curve = m_inf_fn(beta_grid, J_val, h_val)
        axes[1].plot(T_grid, m_curve, color=col, lw=2.0, label=rf"$N\to\infty$, $h/J = {h_val:.2f}$")
    axes[1].scatter(
        T_pts,
        m_enum,
        color="#2ca02c",
        edgecolors="black",
        s=45,
        zorder=5,
        label=rf"Exact $2^{{{N_ring}}}$ sum ($N={N_ring}, h={h_test}$)",
    )
    axes[1].set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    axes[1].set_ylabel(r"Magnetization per Spin $m(T, h)$", fontsize=11)
    axes[1].set_title("1D Ising Magnetization & Transfer Matrix Verification", fontsize=11.5)
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="upper right", fontsize=8.5)

    # Panel 3: Correlation Length xi(T) = 1 / ln(lambda_+ / lambda_-)
    for h_val, col in [(0.0, "crimson"), (0.15, "#1f77b4"), (0.5, "#2ca02c")]:
        ratio = lam_p_fn(beta_grid, J_val, h_val) / lam_m_fn(beta_grid, J_val, h_val)
        xi_curve = 1.0 / np.log(ratio)
        axes[2].semilogy(T_grid, xi_curve, color=col, lw=2.2, label=rf"$\xi(T)$ at $h/J = {h_val:.2f}$")
    axes[2].set_xlabel(r"Dimensionless Temperature $k_B T / J$", fontsize=11)
    axes[2].set_ylabel(r"Correlation Length $\xi(T)$ [lattice spacings]", fontsize=11)
    axes[2].set_title(r"1D Spin Correlation Length ($\xi \to \infty$ only as $T \to 0$)", fontsize=11.5)
    axes[2].grid(True, which="both", alpha=0.3)
    axes[2].legend(loc="upper right", fontsize=9)

    fig.savefig(save_path, dpi=160)
    print(f"[1D Ising] Saved figure to {save_path}")


if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    derive_ising_from_physical_cases()
    sym_results = solve_1d_ising_transfer_matrix()
    plot_1d_ising_results(sym_results)
    if "--no-show" not in sys.argv:
        plt.show()
