# Laboratory Class 002 — Numerical Integration (`SciPy`) & Accelerating Python with Compiled C Libraries (`gcc` + `ctypes`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class

In Meeting 001 we derived equations of motion symbolically in `SymPy`. Most nonlinear systems in theoretical physics (such as the plane double pendulum from **Lecture 001, Example 3** or chaotic Hamiltonians from **Lecture 003, Slide 16**) have no closed-form analytical formula and must be integrated numerically.

During this 2-hour class, you will master a clean **two-tier numerical workflow** and solve **2 focused problems**:

1. **Rapid Prototyping in `SciPy` (`scipy.integrate.solve_ivp`)**:
   * Turning symbolic `SymPy` equations into a Python right-hand-side function `f(t, y)` via `sympy.lambdify`,
   * Integrating initial-value problems with adaptive Runge–Kutta methods (`RK45`, `DOP853`).
2. **High-Speed Acceleration with Compiled C Shared Libraries (`gcc` + `ctypes`)**:
   * Compiling [`solver/solver.c`](./solver/solver.c) into a shared library `libsolver.so` (`gcc -O3 -shared -fPIC -lm`) automatically from Python,
   * Passing contiguous `NumPy` `float64` arrays directly to C pointers via `ctypes` (`np.ctypeslib.ndpointer`) to obtain a **50x–150x speedup** over pure Python/`SciPy`.

---

## 2. Files in `002/`

| File | Purpose |
| :--- | :--- |
| [`solver/solver.c`](./solver/solver.c) | C library implementing: (1) 1D oscillator integrators (`integrate_euler_1d`, `integrate_verlet_1d`, `integrate_rk4_1d`), and (2) 2-DOF Plane Double Pendulum RK4 trajectory and Poincaré section solvers. |
| [`ccompiler.py`](./ccompiler.py) | `CSharedLibraryCompiler` class that invokes `gcc -O3 -shared -fPIC -lm` from Python and returns the path to `libsolver.so`. |
| [`lagrangian_to_c.py`](./lagrangian_to_c.py) | `LagrangianToC` class: converts a symbolic `SymPy` Lagrangian $L(\mathbf{q}, \dot{\mathbf{q}})$ into both a `SciPy` RHS function and C code (`ccode`). |
| [`oscillator_integrators.py`](./oscillator_integrators.py) | Compiles `solver/solver.c`, provides the helper `simulate_1d_oscillator_c(...)`, and compares Explicit Euler, Velocity Verlet, C RK4, and `SciPy` `solve_ivp`. |
| [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) | Benchmarks `SciPy` vs. compiled C on the Plane Double Pendulum (`simulate_double_pendulum_c(...)`) and plots regular vs. chaotic **Poincaré sections** (Lecture 003, Slide 16). |

---

## 3. Compiling and Calling a C Shared Library in Python

### Manual Compilation Command
```bash
gcc -O3 -Wall -Wextra -pedantic -shared -fPIC solver/solver.c -o solver/libsolver.so -lm
```

### Running the Starter Scripts
```bash
cd 002
python3 lagrangian_to_c.py
python3 oscillator_integrators.py
python3 double_pendulum_benchmark.py
```

---

## 4. Physical & Numerical Concepts

### A. Why Explicit Euler Fails for Hamiltonian Systems
For a 1D harmonic oscillator ($\ddot{x} = -\omega_0^2 x$), one step of **Explicit Euler** multiplies phase-space area by $1 + (\omega_0 \Delta t)^2 > 1$ (violating **Liouville's theorem**, Lecture 003 Slide 15), causing total energy $E_n = E_0[1 + (\omega_0 \Delta t)^2]^n$ to grow exponentially.

By contrast, **Velocity Verlet**:
$$x_{n+1} = x_n + v_n \Delta t + \frac{1}{2}a(x_n)\Delta t^2, \qquad v_{n+1} = v_n + \frac{1}{2}\big[a(x_n) + a(x_{n+1})\big]\Delta t,$$
is **symplectic** (phase-space Jacobian $= 1$): energy oscillates around $E_0$ with bounded $\mathcal{O}(\Delta t^2)$ error even over millions of steps. Meanwhile, **4th-order Runge–Kutta (RK4)** achieves much smaller short-term local error $\mathcal{O}(\Delta t^4)$, though over huge integration horizons it is not strictly symplectic.

### B. Plane Double Pendulum & Poincaré Sections (Lecture 001 Ex. 3 & Lecture 003 Slide 16)
For two bobs $m_1, m_2$ on rods $\ell_1, \ell_2$ at angles $q_1, q_2$ from the vertical:
$$L = \frac{1}{2}(m_1 + m_2)\ell_1^2\dot{q}_1^2 + \frac{1}{2}m_2\ell_2^2\dot{q}_2^2 + m_2\ell_1\ell_2\dot{q}_1\dot{q}_2\cos(q_1 - q_2) + (m_1 + m_2)g\ell_1\cos q_1 + m_2 g\ell_2\cos q_2.$$
Recording $(q_2, p_2)$ every time $q_1 = 0$ with $\dot{q}_1 > 0$ produces a **Poincaré section**: smooth closed KAM curves at low energy ($E = -2.5\,mg\ell$) versus a area-filling chaotic sea at high energy ($E = -1.2\,mg\ell$).

---

## 5. Problems to Solve (2 Problems)

### Problem 1: Energy-Error Scaling of Symplectic Verlet vs. RK4 in the Anharmonic (Duffing) Oscillator
Verify numerically how the global energy error scales with the time step $\Delta t$ in [`oscillator_integrators.py`](./oscillator_integrators.py) for the quartic Duffing potential $V(x) = \frac{1}{2}kx^2 + \frac{1}{4}m\alpha x^4$:
1. Fix physical parameters $m = 1.0$, $k = 1.0$, $\alpha = 0.5$, initial state $x_0 = 1.0, v_0 = 0.0$, and total simulation time $t_{\max} = 100.0\text{ s}$.
2. Loop over four time steps `dt_list = [0.05, 0.02, 0.01, 0.005]` (with `n_steps = int(round(t_max / dt))`), run both `"verlet"` and `"rk4"` via `simulate_1d_oscillator_c(...)`, and record `max_err = np.max(np.abs(E - E0)) / E0`.
3. Plot `max_err` vs. `dt` on a `plt.loglog` plot alongside reference slopes $\propto \Delta t^2$ and $\propto \Delta t^4$.

### Problem 2: Sensitivity to Initial Conditions ("Butterfly Effect") in the Double Pendulum
Use the compiled C solver `simulate_double_pendulum_c(...)` in [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) to compare two nearby trajectories separated initially by $\delta q_1(0) = 10^{-6}\text{ rad}$:
1. Integrate over $t \in [0, 50]$ with `dt = 0.002` (`n_steps = 25000`, `params_arr = [1, 1, 1, 1, 1]`):
   * **Case A (Regular regime):** `y0 = [0.25, 0.25, 0.0, 0.0]` vs. `[0.25 + 1e-6, 0.25, 0.0, 0.0]`.
   * **Case B (Chaotic regime):** `y0 = [2.0, 2.0, 0.0, 0.0]` vs. `[2.0 + 1e-6, 2.0, 0.0, 0.0]`.
2. Compute the angular distance $\Delta q(t) = \sqrt{[q_1^{(2)}(t) - q_1^{(1)}(t)]^2 + [q_2^{(2)}(t) - q_2^{(1)}(t)]^2}$ and plot $\Delta q(t)$ on a logarithmic vertical scale (`plt.semilogy`) for both cases, estimating the chaotic Lyapunov growth rate $\lambda_{\max}$ from the linear slope on $\ln \Delta q(t)$.
