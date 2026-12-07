"""
Laboratory Class 004 — Electromagnetic Field Tensor, Boosts & Relativistic Lagrangian (SymPy)
=============================================================================================
Directly implements Lecture 006 (Slides 7-15) & Lecture 009 (Slides 3, 8-10, 12):
  1. Contravariant electromagnetic tensor F^{mu nu} and dual F_tilde^{mu nu},
  2. Symbolic verification of the two Lorentz invariants:
       I_1 = 1/2 F_{mu nu} F^{mu nu} = B^2 - E^2 / c^2
       I_2 = -(c/4) F_{mu nu} F_tilde^{mu nu} = E . B
  3. Lorentz boost along E x B eliminating E' (for E < cB) or B' (for E > cB),
  4. Relativistic charged-particle Lagrangian L = -m c^2 / gamma - q phi + q v . A
     in Landau gauge, yielding the Lorentz force and conserved Noether invariants.
"""

import sympy as sp


def verify_field_boost_and_invariants() -> None:
    c, psi = sp.symbols("c psi", positive=True, real=True)
    beta, gamma_sym = sp.symbols("beta gamma", real=True, positive=True)
    Ex, Ey, Ez = sp.symbols("Ex Ey Ez", real=True)
    Bx, By, Bz = sp.symbols("Bx By Bz", real=True)

    eta = sp.diag(1, -1, -1, -1)

    # Contravariant F^{mu nu} (Lecture 009, Slide 8)
    F_up = sp.Matrix([
        [0, -Ex / c, -Ey / c, -Ez / c],
        [Ex / c, 0, -Bz, By],
        [Ey / c, Bz, 0, -Bx],
        [Ez / c, -By, Bx, 0],
    ])
    F_down = eta * F_up * eta

    # Dual tensor F_tilde^{mu nu} (Lecture 009, Slide 9)
    F_tilde_up = sp.Matrix([
        [0, -Bx, -By, -Bz],
        [Bx, 0, Ez / c, -Ey / c],
        [By, -Ez / c, 0, Ex / c],
        [Bz, Ey / c, -Ex / c, 0],
    ])

    I1 = sp.simplify(sum(F_down[m, n] * F_up[m, n] for m in range(4) for n in range(4)))
    I2 = sp.simplify(sum(F_down[m, n] * F_tilde_up[m, n] for m in range(4) for n in range(4)))

    # Boost x'^mu = (Lambda^{-1})^mu_nu x^nu for frame S' moving at V = +beta*c x_hat
    Lam_inv = sp.Matrix([
        [sp.cosh(psi), -sp.sinh(psi), 0, 0],
        [-sp.sinh(psi), sp.cosh(psi), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])

    Fp_up = sp.simplify(Lam_inv * F_up * Lam_inv.T)
    Fp_down = sp.simplify(eta * Fp_up * eta)
    Fp_tilde_up = sp.simplify(Lam_inv * F_tilde_up * Lam_inv.T)

    I1_prime = sp.simplify(sum(Fp_down[m, n] * Fp_up[m, n] for m in range(4) for n in range(4)))
    I2_prime = sp.simplify(sum(Fp_down[m, n] * Fp_tilde_up[m, n] for m in range(4) for n in range(4)))

    print("=== 1. Electromagnetic Field Tensor & Boost Invariance (Lecture 009, Slides 8-10) ===")
    print("  F_{mu nu} F^{mu nu}                 =", I1)
    print("  F_{mu nu} F_tilde^{mu nu}           =", I2)
    print("  Invariance check (I1_prime - I1)    =", sp.simplify(I1_prime - I1))
    print("  Invariance check (I2_prime - I2)    =", sp.simplify(I2_prime - I2))

    # Crossed perpendicular fields: E = (0, Ey, 0), B = (0, 0, Bz) -> E x B along +x
    crossed = {Ex: 0, Ez: 0, Bx: 0, By: 0}
    Ey_p = sp.simplify((-c * Fp_up[0, 2]).subs(crossed))
    Bz_p = sp.simplify((-Fp_up[1, 2]).subs(crossed))

    Ey_p_beta = Ey_p.subs({sp.cosh(psi): gamma_sym, sp.sinh(psi): gamma_sym * beta})
    Bz_p_beta = Bz_p.subs({sp.cosh(psi): gamma_sym, sp.sinh(psi): gamma_sym * beta})

    beta_no_E = sp.solve(sp.Eq(Ey_p_beta, 0), beta)[0]
    beta_no_B = sp.solve(sp.Eq(Bz_p_beta, 0), beta)[0]

    print("\n=== 2. Crossed Fields E = (0, Ey, 0), B = (0, 0, Bz) Under Boost Along +x ===")
    print("  Transformed E'_y =", Ey_p_beta)
    print("  Transformed B'_z =", Bz_p_beta)
    print("  Pure-magnetic frame (E'_y = 0 when Ey < c*Bz): beta = V/c =", beta_no_E)
    print("  Pure-electric frame (B'_z = 0 when Ey > c*Bz): beta = V/c =", beta_no_B)


def derive_relativistic_lorentz_equations() -> None:
    """
    Derives the equations of motion and Noether invariants for a relativistic
    charge q in crossed fields E = (0, Ey, 0), B = (0, 0, Bz) using Landau gauge:
      phi(x, y, z) = -Ey * y,   A(x, y, z) = (-Bz * y, 0, 0).
    Check: E = -grad(phi) = (0, Ey, 0) and B = curl(A) = (0, 0, Bz).
    """
    t = sp.symbols("t", real=True)
    m, q, c, Ey, Bz = sp.symbols("m q c Ey Bz", real=True, positive=True)

    x = sp.Function("x")(t)
    y = sp.Function("y")(t)
    z = sp.Function("z")(t)
    vx, vy, vz = sp.diff(x, t), sp.diff(y, t), sp.diff(z, t)

    v_sq = vx**2 + vy**2 + vz**2
    inv_gamma = sp.sqrt(1 - v_sq / c**2)

    phi = -Ey * y
    Ax, Ay, Az = -Bz * y, sp.Integer(0), sp.Integer(0)

    # Relativistic Lagrangian (Lecture 006 Slide 7 + Lecture 009 Slide 12)
    L = -m * c**2 * inv_gamma - q * phi + q * (vx * Ax + vy * Ay + vz * Az)

    Px = sp.simplify(sp.diff(L, vx))
    Py = sp.simplify(sp.diff(L, vy))
    Pz = sp.simplify(sp.diff(L, vz))

    # Cyclic coordinates: L does not depend on x, z, or t explicitly!
    dL_dx = sp.simplify(sp.diff(L, x))
    dL_dz = sp.simplify(sp.diff(L, z))

    # Total conserved energy (Hamiltonian) E_tot = v . P - L
    E_tot = sp.simplify(vx * Px + vy * Py + vz * Pz - L)

    # Euler-Lagrange forces dp/dt:
    # Since P_x = p_x - q*Bz*y = const => dp_x/dt = q*Bz*vy = q*(v x B)_x
    el_y_rhs = sp.simplify(sp.diff(L, y))  # d(Py)/dt = d(p_y)/dt = q*(Ey - vx*Bz)

    print("\n=== 3. Relativistic Lagrangian & Noether Invariants (Landau Gauge) ===")
    print("  Canonical momentum P_x = dL/dv_x =", Px, " (conserved since dL/dx =", dL_dx, ")")
    print("  Canonical momentum P_z = dL/dv_z =", Pz, " (conserved since dL/dz =", dL_dz, ")")
    print("  Euler-Lagrange y-force dp_y/dt   =", el_y_rhs)
    print("  Conserved total energy H         =", E_tot)


if __name__ == "__main__":
    verify_field_boost_and_invariants()
    derive_relativistic_lorentz_equations()
