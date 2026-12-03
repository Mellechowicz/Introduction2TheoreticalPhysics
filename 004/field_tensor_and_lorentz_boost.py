"""
Laboratory Class 004 — Electromagnetic Field Tensor & Lorentz Invariants (SymPy)
================================================================================
Follows Lecture 009, Slides 3, 8-10:
  - Minkowski metric eta = diag(1, -1, -1, -1),
  - Contravariant field tensor F^{mu nu} and dual tensor F_tilde^{mu nu},
  - Symbolic proof of the two Lorentz invariants:
      F_{mu nu} F^{mu nu} = 2 (B^2 - E^2 / c^2)
      F_{mu nu} F_tilde^{mu nu} = -(4 / c) (E . B)
"""

import sympy as sp


def build_field_tensors():
    c = sp.symbols("c", positive=True, real=True)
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

    # Dual tensor F_tilde^{mu nu} (Lecture 009, Slide 9: E/c -> B, B -> -E/c)
    F_tilde_up = sp.Matrix([
        [0, -Bx, -By, -Bz],
        [Bx, 0, Ez / c, -Ey / c],
        [By, -Ez / c, 0, Ex / c],
        [Bz, Ey / c, -Ex / c, 0],
    ])

    I1 = sp.simplify(sum(F_down[m, n] * F_up[m, n] for m in range(4) for n in range(4)))
    I2 = sp.simplify(sum(F_down[m, n] * F_tilde_up[m, n] for m in range(4) for n in range(4)))

    print("=== 1. Electromagnetic Field Tensor & Invariants (Lecture 009, Slides 8-10) ===")
    print("  F_{mu nu} F^{mu nu}       =", I1)
    print("  F_{mu nu} F_tilde^{mu nu} =", I2)
    return c, (Ex, Ey, Ez), (Bx, By, Bz), eta, F_up, F_tilde_up


if __name__ == "__main__":
    build_field_tensors()
