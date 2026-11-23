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

import sympy as sp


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


if __name__ == "__main__":
    derive_ising_from_physical_cases()
