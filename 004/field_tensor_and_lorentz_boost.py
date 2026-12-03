"""
Laboratory Class 004 — Electromagnetic Field Tensor & Lorentz Field Boosts (SymPy)
==================================================================================
Follows Lecture 009, Slides 3, 8-10:
  1. Contravariant field tensor F^{mu nu} and dual tensor F_tilde^{mu nu},
  2. Lorentz transformation F'^{mu nu} = (Lambda^{-1})^mu_a (Lambda^{-1})^nu_b F^{a b}
     under a boost along x with velocity V = beta * c = c * tanh(psi),
  3. Solving for the frame S' where E' = 0 (when E < cB) or B' = 0 (when E > cB).
"""

import sympy as sp


def verify_field_boost_and_invariants() -> None:
    c, psi = sp.symbols("c psi", positive=True, real=True)
    beta = sp.symbols("beta", real=True)
    Ex, Ey, Ez = sp.symbols("Ex Ey Ez", real=True)
    Bx, By, Bz = sp.symbols("Bx By Bz", real=True)

    eta = sp.diag(1, -1, -1, -1)

    F_up = sp.Matrix([
        [0, -Ex / c, -Ey / c, -Ez / c],
        [Ex / c, 0, -Bz, By],
        [Ey / c, Bz, 0, -Bx],
        [Ez / c, -By, Bx, 0],
    ])
    F_down = eta * F_up * eta

    F_tilde_up = sp.Matrix([
        [0, -Bx, -By, -Bz],
        [Bx, 0, Ez / c, -Ey / c],
        [By, -Ez / c, 0, Ex / c],
        [Bz, Ey / c, -Ex / c, 0],
    ])

    I1 = sp.simplify(sum(F_down[m, n] * F_up[m, n] for m in range(4) for n in range(4)))
    I2 = sp.simplify(sum(F_down[m, n] * F_tilde_up[m, n] for m in range(4) for n in range(4)))

    # Inverse boost matrix: x'^mu = (Lambda^{-1})^mu_nu x^nu for S' moving at +V x_hat
    Lam_inv = sp.Matrix([
        [sp.cosh(psi), -sp.sinh(psi), 0, 0],
        [-sp.sinh(psi), sp.cosh(psi), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])

    Fp_up = sp.simplify(Lam_inv * F_up * Lam_inv.T)
    Fp_down = sp.simplify(eta * Fp_up * eta)
    I1_prime = sp.simplify(sum(Fp_down[m, n] * Fp_up[m, n] for m in range(4) for n in range(4)))

    print("=== 1. Electromagnetic Field Tensor & Boost Invariance (Lecture 009, Slides 8-10) ===")
    print("  F_{mu nu} F^{mu nu}                 =", I1)
    print("  F_{mu nu} F_tilde^{mu nu}           =", I2)
    print("  Invariance check (I1_prime - I1)    =", sp.simplify(I1_prime - I1))

    # Specialize to crossed fields E = (0, Ey, 0), B = (0, 0, Bz) -> E x B along +x
    crossed = {Ex: 0, Ez: 0, Bx: 0, By: 0}
    Ey_p = sp.simplify((-c * Fp_up[0, 2]).subs(crossed))
    Bz_p = sp.simplify((-Fp_up[1, 2]).subs(crossed))
    print("\n=== 2. Crossed Fields E = Ey y_hat, B = Bz z_hat Under Boost Along +x ===")
    print("  E'_y(psi) =", Ey_p)
    print("  B'_z(psi) =", Bz_p)

    # Express in terms of beta = tanh(psi), cosh(psi) = gamma, sinh(psi) = gamma * beta
    gamma_sym = sp.Symbol("gamma", positive=True)
    Ey_p_beta = Ey_p.subs({sp.cosh(psi): gamma_sym, sp.sinh(psi): gamma_sym * beta})
    Bz_p_beta = Bz_p.subs({sp.cosh(psi): gamma_sym, sp.sinh(psi): gamma_sym * beta})

    beta_no_E = sp.solve(sp.Eq(Ey_p_beta, 0), beta)[0]
    beta_no_B = sp.solve(sp.Eq(Bz_p_beta, 0), beta)[0]
    print("  Boost eliminating E'_y (valid when Ey < c*Bz): beta =", beta_no_E)
    print("  Boost eliminating B'_z (valid when Ey > c*Bz): beta =", beta_no_B)


if __name__ == "__main__":
    verify_field_boost_and_invariants()
