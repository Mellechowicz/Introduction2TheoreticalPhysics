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

from typing import Callable, Dict, List, Sequence
import numpy as np
import sympy as sp
from sympy.physics.mechanics import LagrangesMethod, dynamicsymbols
from sympy.printing.c import ccode


class LagrangianToC:
    """
    Translates a symbolic SymPy Lagrangian L(q, q_dot) into both:
      - a Python/NumPy callable for `scipy.integrate.solve_ivp`, and
      - high-performance C code (`eval_rhs` + `integrate_rk4`).
    """

    scalar_type: str = "double"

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

    def get_scipy_rhs(self, param_values: Dict[sp.Symbol | str, float]) -> Callable:
        """
        Returns a function `f(t, y)` compatible with `scipy.integrate.solve_ivp`,
        where state vector `y = [q_0, ..., q_{n-1}, dq_0, ..., dq_{n-1}]`.
        """
        subs_params = {}
        for c in self.constants:
            if c in param_values:
                subs_params[c] = param_values[c]
            elif c.name in param_values:
                subs_params[c] = param_values[c.name]
            else:
                raise KeyError(f"Missing numerical value for parameter '{c.name}'")

        q_syms = [sp.Symbol(f"_q{i}") for i in range(self.n_dof)]
        u_syms = [sp.Symbol(f"_u{i}") for i in range(self.n_dof)]

        var_map = {}
        for i, q_dyn in enumerate(self.lm.q):
            var_map[q_dyn] = q_syms[i]
        for i, u_dyn in enumerate(self.lm.u):
            var_map[u_dyn] = u_syms[i]

        acc_substituted = [
            expr.subs(subs_params).subs(var_map) for expr in self.accel_exprs
        ]
        all_args = [dynamicsymbols._t, *q_syms, *u_syms]
        acc_fn = sp.lambdify(all_args, acc_substituted, modules="numpy")

        n = self.n_dof

        def scipy_rhs(t: float, y: np.ndarray) -> np.ndarray:
            ddq = acc_fn(t, *y)
            return np.concatenate([y[n:], np.asarray(ddq, dtype=float)])

        return scipy_rhs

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

    def generate_c_solver_source(self, func_prefix: str = "system") -> str:
        """
        Generates a complete C source file containing:
          1. `<math.h>` and `<stddef.h>` headers,
          2. `{func_prefix}_rhs(y, dydt, t, params)`,
          3. `{func_prefix}_integrate_rk4(y0, dt, n_steps, params, traj_out)`
             which performs the entire RK4 trajectory loop in C without heap allocations.
        """
        t_type = self.scalar_type
        n_state = 2 * self.n_dof
        rhs_code = self.generate_c_function(
            func_name=f"{func_prefix}_rhs",
            collapse_constants=False,
        )
        param_comment = ", ".join(
            f"params[{i}] = {c.name}" for i, c in enumerate(self.constants)
        )

        return f"""/* Auto-generated C solver from SymPy LagrangianToC */
#include <math.h>
#include <stddef.h>

#define N_DOF {self.n_dof}
#define N_STATE {n_state}
/* Parameter order: {param_comment} */

{rhs_code}

void {func_prefix}_integrate_rk4(
    const {t_type}* y0,
    {t_type} dt,
    int n_steps,
    const {t_type}* params,
    {t_type}* traj_out
) {{
    {t_type} y[N_STATE];
    {t_type} y_tmp[N_STATE];
    {t_type} k1[N_STATE], k2[N_STATE], k3[N_STATE], k4[N_STATE];

    for (int j = 0; j < N_STATE; ++j) {{
        y[j] = y0[j];
        traj_out[j] = y0[j];
    }}

    for (int step = 1; step <= n_steps; ++step) {{
        {t_type} t = (step - 1) * dt;
        {func_prefix}_rhs(y, k1, t, params);

        for (int j = 0; j < N_STATE; ++j)
            y_tmp[j] = y[j] + 0.5 * dt * k1[j];
        {func_prefix}_rhs(y_tmp, k2, t + 0.5 * dt, params);

        for (int j = 0; j < N_STATE; ++j)
            y_tmp[j] = y[j] + 0.5 * dt * k2[j];
        {func_prefix}_rhs(y_tmp, k3, t + 0.5 * dt, params);

        for (int j = 0; j < N_STATE; ++j)
            y_tmp[j] = y[j] + dt * k3[j];
        {func_prefix}_rhs(y_tmp, k4, t + dt, params);

        for (int j = 0; j < N_STATE; ++j) {{
            y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            traj_out[step * N_STATE + j] = y[j];
        }}
    }}
}}
"""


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
    q1, q2 = dynamicsymbols("q1 q2")
    m1, m2, l1, l2 = sp.symbols("m1 m2 l1 l2", positive=True)

    x1 = l1 * sp.sin(q1)
    y1 = -l1 * sp.cos(q1)
    x2 = x1 + l2 * sp.sin(q2)
    y2 = y1 - l2 * sp.cos(q2)

    t_sym = dynamicsymbols._t
    v1_sq = x1.diff(t_sym) ** 2 + y1.diff(t_sym) ** 2
    v2_sq = x2.diff(t_sym) ** 2 + y2.diff(t_sym) ** 2

    T_dp = sp.Rational(1, 2) * m1 * v1_sq + sp.Rational(1, 2) * m2 * v2_sq
    V_dp = m1 * g * y1 + m2 * g * y2
    L_dp = T_dp - V_dp

    gen_dp = LagrangianToC(L_dp, [q1, q2])
    print("Detected parameters:", gen_dp.constants)
    print(gen_dp.generate_c_function("double_pendulum_rhs"))
