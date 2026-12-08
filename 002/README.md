# Laboratory Class 002 — Numerical Integration (`SciPy`) & Accelerating Python with Compiled C Libraries (`gcc` + `ctypes`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class

In Meeting 001 we derived equations of motion symbolically in `SymPy`. Most nonlinear systems in theoretical physics (such as the plane double pendulum from **Lecture 001, Example 3** or chaotic Hamiltonians from **Lecture 003, Slide 16**) have no closed-form analytical formula and must be integrated numerically.

During this 2-hour class, you will learn a clean **two-tier numerical workflow** and complete **2 self-contained problems**:

1. **Rapid Prototyping in `SciPy` (`scipy.integrate.solve_ivp`)**:
   * Turning symbolic `SymPy` equations into a Python right-hand-side function `f(t, y)` via `sympy.lambdify`,
   * Solving initial-value problems with adaptive Runge–Kutta methods (`RK45`, `DOP853`).
2. **High-Speed Acceleration with Compiled C Shared Libraries (`gcc` + `ctypes`)**:
   * Compiling [`solver/solver.c`](./solver/solver.c) into a shared library `libsolver.so` (`gcc -O3 -shared -fPIC -lm`) automatically on script startup,
   * Passing contiguous `NumPy` `float64` arrays directly to C pointers via `ctypes` (`np.ctypeslib.ndpointer`) for a **50x–150x speedup** over pure Python/`SciPy`.

> **Why this matters in practice:** The exact `Python orchestration + compiled C/C++ numerical kernel` architecture taught here is how real scientific and engineering software (`SciPy`, `NumPy`, `MuJoCo` robotics physics engines, and industrial flight/orbital simulators) achieves both developer productivity and native C speed.

---

## 2. Files in `002/`

| File | Purpose |
| :--- | :--- |
| [`solver/solver.c`](./solver/solver.c) | C library implementing: (1) 1D oscillator integrators (`integrate_euler_1d`, `integrate_verlet_1d`, `integrate_rk4_1d`), and (2) 2-DOF Plane Double Pendulum RK4 trajectory and Poincaré section solvers. |
| [`ccompiler.py`](./ccompiler.py) | `CSharedLibraryCompiler` class that runs `gcc -O3 -Wall -Wextra -pedantic -shared -fPIC -lm` from Python and returns the absolute path to `libsolver.so`. |
| [`lagrangian_to_c.py`](./lagrangian_to_c.py) | `LagrangianToC` class: converts a symbolic `SymPy` Lagrangian $L(\mathbf{q}, \dot{\mathbf{q}})$ into both a `SciPy` RHS function and standalone C code (`ccode`). |
| [`oscillator_integrators.py`](./oscillator_integrators.py) | Compiles `solver/solver.c`, provides `simulate_1d_oscillator_c(...)` and `total_energy_1d(...)`, and compares Explicit Euler, Velocity Verlet, C RK4, and `SciPy` `solve_ivp`. |
| [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) | Benchmarks `SciPy` vs. compiled C on the Plane Double Pendulum (`simulate_double_pendulum_c(...)`) and plots regular vs. chaotic **Poincaré sections** (Lecture 003, Slide 16). |

---

## 3. Step-by-Step First Run & `ctypes` Cheat Sheet

### Step 1 — Run the Three Demonstration Scripts First
Open a terminal, enter `002/`, and run each script once to confirm that `gcc` and `ctypes` work on your machine:
```bash
cd 002
python3 lagrangian_to_c.py
python3 oscillator_integrators.py --no-show
python3 double_pendulum_benchmark.py --no-show
```
*(Omit `--no-show` on a local desktop if you want interactive `Matplotlib` windows to pop up; keep `--no-show` over SSH on `taurus` and inspect the saved `.png` files `oscillator_stability.png` and `double_pendulum_benchmark.png`.)*

### Step 2 — How the 4-Line Python-to-C Bridge Works
Every script in this course connects to C using the same four steps:
```python
from ctypes import c_double, c_int, cdll
import numpy as np
from ccompiler import CSharedLibraryCompiler

# 1. Compile solver/solver.c -> solver/libsolver.so (gcc -O3 -shared -fPIC -lm)
lib_path = CSharedLibraryCompiler("solver/solver.c").compile()
lib = cdll.LoadLibrary(lib_path)

# 2. Declare the exact C argument types (prevents segmentation faults!)
f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.integrate_verlet_1d.argtypes = [
    c_double, c_double, c_double, c_double, c_double,
    c_double, c_int, f64_1d, f64_1d
]
lib.integrate_verlet_1d.restype = None

# 3. Pre-allocate contiguous float64 output buffers of length (n_steps + 1)
n_steps = 2500
x_out = np.zeros(n_steps + 1, dtype=np.float64)
v_out = np.zeros(n_steps + 1, dtype=np.float64)

# 4. Run all 2500 time steps inside C in a single function call
lib.integrate_verlet_1d(1.0, 0.0, 1.0, 1.0, 0.0, 0.04, n_steps, x_out, v_out)
```

### Common `ctypes` Pitfalls & Quick Fixes

| Symptom / Error | Cause | Exact Fix |
| :--- | :--- | :--- |
| `ctypes.ArgumentError: argument 8: TypeError: array must have data type float64` | Passed a Python `list` or integer `np.array([1, 2])` (`int64`). | Always allocate with `dtype=np.float64` (or wrap with `np.ascontiguousarray(arr, dtype=np.float64)`). |
| `TypeError: array must have flags ['C_CONTIGUOUS']` | Passed a non-contiguous slice such as `arr[:, 0]` or `arr[::2]`. | Call `np.ascontiguousarray(slice_arr, dtype=np.float64)` before passing to C. |
| Crash / Segmentation fault or trailing zeros | Output buffer allocated with length `n_steps` instead of `n_steps + 1`. | C writes index `0` (initial condition) through `n_steps` inclusive: allocate `n_steps + 1` rows! |
| Wrong physics when using `LagrangianToC` | Parameter array `params` passed in wrong order. | `LagrangianToC` sorts symbols **alphabetically** (e.g., `[g, l1, l2, m1, m2]`). Check `gen.constants`! |

---

## 4. Physical & Numerical Concepts

### A. Why Explicit Euler Fails for Hamiltonian Systems
For a 1D harmonic oscillator ($\ddot{x} = -\omega_0^2 x$), one step of **Explicit Euler** reads:
$$\begin{pmatrix} x_{n+1} \\ v_{n+1} \end{pmatrix} = \begin{pmatrix} 1 & \Delta t \\ -\omega_0^2 \Delta t & 1 \end{pmatrix} \begin{pmatrix} x_n \\ v_n \end{pmatrix}.$$
The determinant of the transition matrix is $1 + (\omega_0 \Delta t)^2 > 1$: phase-space area expands at every step (violating **Liouville's theorem**, Lecture 003 Slide 15), so total energy blows up exponentially as $E_n = E_0[1 + (\omega_0 \Delta t)^2]^n$ for any $\Delta t > 0$.

By contrast, **Velocity Verlet**:
$$x_{n+1} = x_n + v_n \Delta t + \frac{1}{2}a(x_n)\Delta t^2, \qquad v_{n+1} = v_n + \frac{1}{2}\big[a(x_n) + a(x_{n+1})\big]\Delta t,$$
is **symplectic**: each step is a canonical transformation, so its Jacobian $M$ satisfies $M^{T} J M = J$ ($J$: the standard symplectic matrix). With one degree of freedom, as here, this is the same as $\det M = 1$; with more degrees of freedom it is stronger than volume preservation. Energy oscillates boundedly around $E_0$ with global error $\mathcal{O}(\Delta t^2)$ and no secular drift, as long as $\Delta t$ is fixed. Meanwhile, **4th-order Runge–Kutta (RK4)** has much higher single-step accuracy $\mathcal{O}(\Delta t^4)$, making it ideal for smooth trajectories over moderate times.

### B. Plane Double Pendulum & Poincaré Sections (Lecture 001 Ex. 3 & Lecture 003 Slide 16)
For two bobs $m_1, m_2$ on rods $\ell_1, \ell_2$ with angles $q_1, q_2$ measured from the downward vertical:
$$L = \frac{1}{2}(m_1 + m_2)\ell_1^2\dot{q}_1^2 + \frac{1}{2}m_2\ell_2^2\dot{q}_2^2 + m_2\ell_1\ell_2\dot{q}_1\dot{q}_2\cos(q_1 - q_2) + (m_1 + m_2)g\ell_1\cos q_1 + m_2 g\ell_2\cos q_2.$$
With $s = 2$ degrees of freedom, trajectories live in 4D phase space $(q_1, q_2, p_1, p_2)$ on a 3D constant-energy hypersurface $H = E$. Following **Lecture 003, Slide 16**, recording $(q_2, p_2)$ whenever $q_1 = 0$ with $\dot{q}_1 > 0$ reveals smooth closed curves (quasi-periodic KAM tori) at low energy ($E = -2.5\,mg\ell$) and an area-filling scatter of points (Hamiltonian chaos) at higher energy ($E = -1.2\,mg\ell$).

---

## 5. Problems for Students (2 Problems)

Create a new script (e.g. `my_lab002.py` inside `002/`) or add functions to the existing scripts to solve the two problems below.

### Problem 1: Energy-Error Scaling of Velocity Verlet vs. RK4 in the Anharmonic (Duffing) Oscillator

In [`oscillator_integrators.py`](./oscillator_integrators.py), `solver/solver.c` already supports the quartic anharmonic (Duffing) potential:
$$V(x) = \frac{1}{2}kx^2 + \frac{1}{4}m\alpha x^4, \qquad a(x) = -\frac{k}{m}x - \alpha x^3.$$

**Step-by-step instructions:**
1. Import `load_solver_library`, `simulate_1d_oscillator_c`, and `total_energy_1d` from `oscillator_integrators.py` (or add a new function `run_duffing_scaling()` at the bottom of `oscillator_integrators.py`).
2. Fix the physical parameters to:
   * `x0 = 1.0`, `v0 = 0.0`, `k = 1.0`, `m = 1.0`, `alpha = 0.5` (notice that initial energy is $E_0 = \frac{1}{2}(1)(1)^2 + \frac{1}{4}(1)(0.5)(1)^4 = 0.625$),
   * Total integration time `t_max = 100.0` s.
3. Loop over the 5 time steps `dt_list = [0.05, 0.025, 0.01, 0.005, 0.002]`. For each `dt`:
   * Compute `n_steps = int(round(t_max / dt))`.
   * Run `x_v, v_v = simulate_1d_oscillator_c(lib, "verlet", x0, v0, k, m, alpha, dt, n_steps)` and compute the maximum relative energy error over the entire trajectory:
     `err_v = np.max(np.abs(total_energy_1d(x_v, v_v, k, m, alpha) - E0)) / E0`.
   * Run `x_r, v_r = simulate_1d_oscillator_c(lib, "rk4", x0, v0, k, m, alpha, dt, n_steps)` and compute `err_r` in the same way.
4. Create a log–log plot (`plt.loglog`) showing:
   * Numerical `err_verlet` vs. `dt` (markers + solid line),
   * Numerical `err_rk4` vs. `dt` (markers + solid line),
   * Dashed reference guide lines `err_verlet[0] * (dt_arr / dt_arr[0])**2` ($\propto \Delta t^2$) and `err_rk4[0] * (dt_arr / dt_arr[0])**4` ($\propto \Delta t^4$), with labeled axes, grid, legend, and save to `problem1_duffing_scaling.png`.
5. **Sanity check:** Reducing `dt` by a factor of `10` (from `0.05` to `0.005`) reduces the Velocity Verlet energy error by almost exactly `100x` ($10^2$, fitted slope $\approx 2.0$) and the RK4 energy error by `> 10,000x` ($10^4\text{–}10^5$, fitted energy slope $\approx 4.5\text{–}5.0$ because RK4's leading $\mathcal{O}(\Delta t^4)$ global error on a conservative 1D oscillator is tangential phase error while amplitude dissipation enters at $\mathcal{O}(\Delta t^5)$). Print the fitted log–log slopes using `np.polyfit(np.log(dt_list), np.log(errs), 1)[0]`.

---

### Problem 2: Sensitivity to Initial Conditions ("Butterfly Effect") in the Double Pendulum

Use the compiled C double-pendulum integrator `simulate_double_pendulum_c(...)` from [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) to measure how fast two nearly identical initial conditions diverge in the regular regime vs. the chaotic regime.

**Step-by-step instructions:**
1. Import `load_double_pendulum_c_lib` and `simulate_double_pendulum_c` from `double_pendulum_benchmark.py`.
2. Set `dt = 0.002`, `n_steps = 25000` (so dimensionless `t_max = 50.0` and `t = np.linspace(0.0, 50.0, n_steps + 1)`), `params_arr = np.array([1.0, 1.0, 1.0, 1.0, 1.0])`, and initial perturbation `eps = 1e-6` rad.
3. Run **4 C simulations** (takes `< 5 ms` total in compiled C!):
   * **Case A (Regular low-energy motion):**
     * `traj_A1 = simulate_double_pendulum_c(lib, [0.25, 0.25, 0.0, 0.0], dt, n_steps, params_arr)`
     * `traj_A2 = simulate_double_pendulum_c(lib, [0.25 + eps, 0.25, 0.0, 0.0], dt, n_steps, params_arr)`
   * **Case B (Chaotic high-energy motion):**
     * `traj_B1 = simulate_double_pendulum_c(lib, [2.0, 2.0, 0.0, 0.0], dt, n_steps, params_arr)`
     * `traj_B2 = simulate_double_pendulum_c(lib, [2.0 + eps, 2.0, 0.0, 0.0], dt, n_steps, params_arr)`
4. For each pair, compute the Euclidean angular separation at every step:
   ```python
   delta_q = np.hypot(traj2[:, 0] - traj1[:, 0], traj2[:, 1] - traj1[:, 1])
   ```
5. Create a 2-panel figure (`problem2_butterfly_effect.png`):
   * **Left / Top panel:** Plot $q_1^{(1)}(t)$ and $q_1^{(2)}(t)$ for the chaotic pair (Case B) over $t \in [0, 50]$ so you can see the exact moment (around $t \approx 34\text{–}42$) where two macroscopically indistinguishable trajectories split completely apart.
   * **Right / Bottom panel:** Plot `plt.semilogy(t, delta_q_A)` and `plt.semilogy(t, delta_q_B)` on the same axes. Fit a straight line to `np.log(delta_q_B)` on the exponential-growth window (e.g. `mask = (t >= 5.0) & (t <= 38.0)`) via `lam_max, intercept = np.polyfit(t[mask], np.log(delta_q_B[mask]), 1)`, overlay the fitted exponential curve `np.exp(intercept + lam_max * t[mask])`, and report the estimated maximal Lyapunov exponent $\lambda_{\max} > 0$ in the legend/title.
6. **Sanity check:** In Case A, $\Delta q(t)$ stays bounded near $10^{-6}\text{–}10^{-5}\text{ rad}$ for the entire $t \in [0, 50]$; in Case B, $\Delta q(t)$ grows by >6 orders of magnitude ($\lambda_{\max} \approx 0.35\text{–}0.45$) until saturating at $\mathcal{O}(1\text{–}10)\text{ rad}$.
