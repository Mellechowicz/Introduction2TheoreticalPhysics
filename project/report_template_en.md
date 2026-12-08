# Final Project Report — Introduction to Theoretical Physics (`JCMPS.Ii10.14455.26`)

* **Title of the Problem:** *[Insert Title of Your Physical Problem]*
* **Author:** *[First Name, Last Name, Student ID]*
* **Field of Study:** Computer Physics, Semester 5 (2026/2027)
* **Instructor:** Dr. Andrzej P. Kądzielawa
* **Date:** *[YYYY-MM-DD]*

---

## 1. Physical Problem & Theoretical Formulation (Learning Outcome `W1`)

### 1.1 Description of the System, Practical Motivation & Degrees of Freedom
*Describe the physical system, its geometry, imposed constraints $f_k(q, t) = 0$, choice of generalized or curvilinear coordinates $q = (q_1, \dots, q_s)$, physical parameters, and brief physical/engineering relevance (e.g. robotics, space propulsion, quantum traps, or sensors).*

### 1.2 Action Principle, Lagrangian / Hamiltonian, or Field Equations
*State the action functional $S = \int L(q, \dot{q}, t)\,dt$ (or electromagnetic four-potential $A^\mu$ / Poisson / Biot–Savart equation) governing the system:*
$$L(q, \dot{q}, t) = \dots$$

### 1.3 Symmetries and Conservation Laws (Noether's Theorem / Poisson Brackets)
*Identify continuous symmetries (time-translation invariance, cyclic coordinates, Lorentz/gauge invariance) and write the explicit analytical formula for at least one conserved quantity ($E, p_\varphi, P_x, \dots$) that you will track numerically.*

---

## 2. Symbolic Derivation in `SymPy` (Learning Outcomes `U1`, `U2`)

### 2.1 Symbolic Equations of Motion or Field Relations
*Present the Euler–Lagrange equations $\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = 0$ (or Hamilton's / field equations) obtained with `SymPy`:*
$$\ddot{q}_i = \dots$$

### 2.2 Equilibria, Linearization, or Analytical Limiting Cases
*Provide at least one analytical check derived in `SymPy` (e.g., small-angle oscillation frequency, effective potential $V_{\text{eff}}(q)$, critical parameter threshold, on-axis exact field, or non-relativistic limit $v/c \ll 1$) used to validate your numerical code.*

---

## 3. Numerical Implementation: `SciPy` & Compiled `C` Library (`U1`, `U2`)

### 3.1 Discretization, Integrator Choice & `ctypes` Interface
*State the numerical scheme compiled into your `.so` library (e.g., 4th-order Runge–Kutta RK4, symplectic Velocity Verlet, Relativistic Boris, or Gauss–Seidel/SOR relaxation), the time step $\Delta t$ or grid spacing $h$, and the `SciPy` reference solver (`solve_ivp` / `spsolve` / `quad`) used for validation.*

### 3.2 Performance & Accuracy Benchmark (`SciPy` vs. Compiled `C`)

| Metric | `SciPy` Reference Solver | Compiled `C` Shared Library (`gcc -O3`) |
| :--- | :--- | :--- |
| **Algorithm / Tolerance** | e.g. `DOP853` (`rtol=1e-9, atol=1e-11`) | e.g. `Verlet` / `Boris` / `RK4` ($\Delta t = 10^{-3}$) |
| **Number of Steps / Grid Size** | $N = \dots$ | $N = \dots$ |
| **Wall-Clock Execution Time [ms]** | $\dots\text{ ms}$ | $\dots\text{ ms}$ |
| **Speedup Factor (`t_scipy / t_c`)** | $1.0\times$ | **$\dots\times$ faster** |
| **Max Trajectory / Grid Difference vs. `SciPy`** | $0$ (reference) | $\dots$ |
| **Max Relative Conservation Error ($\max_t |\Delta E| / |E_0|$)** | $\dots$ | $\dots$ |

---

## 4. Physical Results & Visualizations (`Matplotlib`)

*Embed 2–4 figures (`![Caption](./figure_name.png)`) with labeled axes, units, and legends, and explain what each figure demonstrates physically:*

1. **Figure 1 — Trajectory / Field Distribution & Analytical Benchmark:** *[Explain agreement with the analytical limit from Section 2.2]*
2. **Figure 2 — Phase Space / Parameter Scan & Conservation-Law Stability:** *[Explain qualitative regime changes and conservation-law error]*

---

## 5. Conclusions (`K1`)

*Summarize in 4–6 sentences the main physical findings, confirm whether analytical limits and conservation laws were satisfied, and explain what parameter scan or high-resolution calculation became practical thanks to the compiled C library.*
