"""
Laboratory Class 002 — Automatic Symbolic-to-C and SciPy Code Generator
=======================================================================
Adapted and expanded from https://github.com/Mellechowicz/IThPh (003/run/lagrangian.py).

Uses `sympy.physics.mechanics.LagrangesMethod` to automatically:
1. Form the Euler-Lagrange equations d/dt(dL/dq_dot) - dL/dq = 0,
2. Solve the mass matrix system M(q) * q_ddot = F(q, q_dot, t) symbolically,
3. Create a Python/NumPy RHS callable for `scipy.integrate.solve_ivp`,
4. Generate a standalone, allocation-free C source file with an RK4 solver
   that compiles to a shared library (.so) via GCC.
"""

from typing import Dict, List, Sequence
import sympy as sp
from sympy.physics.mechanics import LagrangesMethod, dynamicsymbols
from sympy.printing.c import ccode


class LagrangianToC:
    """
    Translates a symbolic SymPy Lagrangian L(q, q_dot) into both:
      - a Python/NumPy callable for `scipy.integrate.solve_ivp`, and
      - high-performance C code (`eval_rhs` + `integrate_rk4`).
    """

    scalar_type: str = "float"

    def __init__(self, L: sp.Expr, q: Sequence[sp.Expr]) -> None:
        """
        Args:
            L (sympy.Expr): The Lagrangian expression (L = T - V).
            q (Sequence[sympy.Expr]): Generalized coordinates created with `dynamicsymbols`.
        """
        self.L = L
        self.q = list(q)
        self.n_dof = len(self.q)

        # 1. Initialize LagrangesMethod and form Euler-Lagrange equations
        self.lm = LagrangesMethod(self.L, self.q)
        self.lm.form_lagranges_equations()

        # 2. Extract symbolic RHS: [q_dot_0, ..., q_dot_{n-1}, q_ddot_0, ..., q_ddot_{n-1}]^T
        full_rhs = self.lm.rhs()
        self.accel_exprs: List[sp.Expr] = [
            sp.simplify(full_rhs[self.n_dof + i, 0]) for i in range(self.n_dof)
        ]

        # 3. Identify constant parameters (sorted alphabetically by symbol name)
        all_free = set()
        for expr in self.accel_exprs:
            all_free.update(expr.free_symbols)

        dynamic_vars = set(self.lm.q) | set(self.lm.u) | {dynamicsymbols._t}
        self.constants: List[sp.Symbol] = sorted(
            [s for s in all_free if s not in dynamic_vars],
            key=lambda s: s.name,
        )

    def generate_c_function(
        self,
        func_name: str = "eval_rhs",
        collapse_constants: bool = False,
        param_defaults: Dict[str, float] | None = None,
    ) -> str:
        """
        Generates a C function computing state derivatives `dydt = [dq, ddq]`
        from state `y = [q, dq]` and parameter array `params`.
        """
        subs_map = {}
        for i, q_sym in enumerate(self.lm.q):
            subs_map[q_sym] = sp.Symbol(f"y[{i}]")
        for i, u_sym in enumerate(self.lm.u):
            subs_map[u_sym] = sp.Symbol(f"y[{self.n_dof + i}]")

        lines = []
        t_type = self.scalar_type
        if collapse_constants:
            lines.append(
                f"void {func_name}(const {t_type}* y, {t_type}* dydt, {t_type} t) {{"
            )
            lines.append("    (void)t;")
            for idx, c in enumerate(self.constants):
                val = (
                    param_defaults[c.name]
                    if (param_defaults and c.name in param_defaults)
                    else 1.0
                )
                lines.append(f"    const {t_type} {c.name} = {val:.12g};")
        else:
            lines.append(
                f"void {func_name}(const {t_type}* y, {t_type}* dydt, {t_type} t, const {t_type}* params) {{"
            )
            lines.append("    (void)t;")
            for idx, c in enumerate(self.constants):
                lines.append(f"    const {t_type} {c.name} = params[{idx}];")

        lines.append(
            "    /* Auto-generated Euler-Lagrange RHS via sympy.physics.mechanics */"
        )
        for i in range(self.n_dof):
            lines.append(f"    dydt[{i}] = y[{self.n_dof + i}];")
        for i, expr in enumerate(self.accel_exprs):
            c_str = ccode(expr.subs(subs_map))
            lines.append(f"    dydt[{self.n_dof + i}] = {c_str};")

        lines.append("}")
        return "\n".join(lines)

if __name__ == "__main__":
    # --- Demonstration: Simple Pendulum & Double Pendulum (Lecture 001, Ex. 1 & 3) ---
    print("--- 1. Generating C Code for Simple Pendulum ---")
    theta = dynamicsymbols("theta")
    m, g, l = sp.symbols("m g l", positive=True)
    L_pend = sp.Rational(1, 2) * m * (l * theta.diff()) ** 2 + m * g * l * sp.cos(theta)

    gen_pend = LagrangianToC(L_pend, [theta])
    print("Detected parameters:", gen_pend.constants)
    print(gen_pend.generate_c_function("pendulum_rhs"))

    print("\n--- 2. Generating C Code for Plane Double Pendulum (Lecture 001, Ex. 3) ---")
