# Laboratory Class 002 — Numerical Integration (`SciPy`) & Accelerating Python with Compiled C Libraries (`gcc` + `ctypes`)


## 1. Goals of the Class

In Meeting 001 we derived equations of motion symbolically in `SymPy`. Most nonlinear systems in theoretical physics (such as the plane double pendulum from **Lecture 001, Example 3** or chaotic Hamiltonians from **Lecture 003, Slide 16**) admit no closed-form analytical solution and require numerical integration.

During this class, you will learn the **two-tier numerical workflow** used throughout the rest of the course:

1. **Rapid Prototyping in `SciPy` (`scipy.integrate.solve_ivp`)**:
   * Converting `SymPy` equations into a fast Python right-hand-side function $f(t, \mathbf{y})$ using `sympy.lambdify`,
   * Solving initial-value problems with adaptive Runge–Kutta solvers (`RK45`, `DOP853`).
2. **High-Performance Acceleration with Compiled C Shared Libraries (`gcc` + `ctypes`)**:
   * Understanding why Python callbacks inside time-stepping loops bottleneck performance,
   * Generating C code automatically from a `SymPy` Lagrangian via `LagrangianToC` (`sympy.physics.mechanics.LagrangesMethod` + `ccode`),
   * Compiling C source files (`solver.c`) into position-independent shared libraries (`libsolver.so`) using `gcc -O3 -shared -fPIC` (or automatically via `CSharedLibraryCompiler`),
   * Passing contiguous `NumPy` arrays directly to C pointers via `ctypes` (`np.ctypeslib.ndpointer`) to achieve a **50x–150x speedup** over pure Python/SciPy!

---

## 2. Files in `002/`

| File | Purpose |
| :--- | :--- |
| [`solver/solver.c`](./solver/solver.c) | C library implementing: (1) 1D oscillator integrators (Explicit Euler, Symplectic Velocity Verlet, and RK4), and (2) 2-DOF Plane Double Pendulum RK4 trajectory and Poincaré section solvers. |
| [`ccompiler.py`](./ccompiler.py) | `CSharedLibraryCompiler` class that compiles `.c` files into `.so` shared libraries from Python using `gcc -O3 -shared -fPIC -lm`. |
| [`lagrangian_to_c.py`](./lagrangian_to_c.py) | `LagrangianToC` class: takes any symbolic `SymPy` Lagrangian $L(\mathbf{q}, \dot{\mathbf{q}})$ and generates both a `SciPy`-compatible RHS callable and a complete, allocation-free C RK4 solver. |
| [`oscillator_integrators.py`](./oscillator_integrators.py) | Compiles `solver/solver.c` and compares Explicit Euler, Velocity Verlet, C RK4, and `scipy.integrate.solve_ivp` on phase-space stability and long-term energy conservation. |
| [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) | Benchmarks `scipy.integrate.solve_ivp` against the compiled C library on the Plane Double Pendulum (Lecture 001, Ex. 3) and computes the regular vs. chaotic **Poincaré sections** (Lecture 003, Slide 16). |

---

## 3. Compiling and Calling a C Shared Library in Python

### Manual Compilation with `gcc`
You can compile [`solver/solver.c`](./solver/solver.c) into a shared library `libsolver.so` in one command:
```bash
gcc -O3 -Wall -Wextra -pedantic -shared -fPIC solver/solver.c -o solver/libsolver.so -lm
```
* `-fPIC`: Generates *Position-Independent Code* required for dynamically loaded shared objects.
* `-shared`: Produces a shared library (`.so` on Linux) instead of an executable binary.
* `-O3`: Enables aggressive compiler optimizations and loop vectorization.
* `-lm`: Links the standard C math library (`<math.h>`).

### Automatic Compilation and Zero-Copy `NumPy` Interfacing via `ctypes`
All Python scripts in this directory compile `solver.c` automatically on startup using [`ccompiler.py`](./ccompiler.py) and pass `NumPy` arrays directly by pointer:
```python
from ctypes import c_double, c_int, cdll
import numpy as np
from ccompiler import CSharedLibraryCompiler

lib_path = CSharedLibraryCompiler("solver/solver.c").compile()
lib = cdll.LoadLibrary(lib_path)

f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.integrate_verlet_1d.argtypes = [
    c_double, c_double, c_double, c_double, c_double,
    c_double, c_int, f64_1d, f64_1d
]
lib.integrate_verlet_1d.restype = None
```
> **Key Design Principle:** Never call a C function from Python inside a Python `for step in range(N):` loop if performance matters! Instead, pass the output buffer `traj_out` to C and run the time-stepping loop inside C (`integrate_rk4`).

### Running the Scripts
```bash
python3 lagrangian_to_c.py
python3 oscillator_integrators.py
python3 double_pendulum_benchmark.py
```

---

## 4. Physical & Numerical Concepts

### A. Why Explicit Euler Fails for Hamiltonian Systems
For a 1D harmonic oscillator ($\ddot{x} = -\omega_0^2 x$), one step of the **Explicit Euler** method reads:
$$\begin{pmatrix} x_{n+1} \\ v_{n+1} \end{pmatrix} = \begin{pmatrix} 1 & \Delta t \\ -\omega_0^2 \Delta t & 1 \end{pmatrix} \begin{pmatrix} x_n \\ v_n \end{pmatrix}.$$
The determinant of the transition matrix is $1 + (\omega_0 \Delta t)^2 > 1$: phase-space area expands at every step (violating **Liouville's theorem**, Lecture 003 Slide 15), causing total mechanical energy $E_n = E_0 [1 + (\omega_0 \Delta t)^2]^n$ to grow exponentially for any $\Delta t > 0$.

By contrast, **Velocity Verlet**:
$$x_{n+1} = x_n + v_n \Delta t + \frac{1}{2}a(x_n)\Delta t^2, \qquad v_{n+1} = v_n + \frac{1}{2}\big[a(x_n) + a(x_{n+1})\big]\Delta t,$$
is a **symplectic integrator**: its Jacobian determinant in phase space is identically $1$, so energy oscillates around the exact value $E_0$ without secular drift over millions of steps.

### B. Plane Double Pendulum & Poincaré Sections (Lecture 001 Ex. 3 & Lecture 003 Slide 16)
For two masses $m_1, m_2$ on rods $\ell_1, \ell_2$ with angles $q_1, q_2$ from the vertical:
$$L = \frac{1}{2}(m_1 + m_2)\ell_1^2\dot{q}_1^2 + \frac{1}{2}m_2\ell_2^2\dot{q}_2^2 + m_2\ell_1\ell_2\dot{q}_1\dot{q}_2\cos(q_1 - q_2) + (m_1 + m_2)g\ell_1\cos q_1 + m_2 g\ell_2\cos q_2.$$
Because this system has $s = 2$ degrees of freedom (4D phase space $(q_1, q_2, p_1, p_2)$) and only one conserved quantity ($H = E$), trajectories move on a 3D energy hypersurface. Following **Lecture 003, Slide 16**, we slice this 3D surface with the **Poincaré section** $q_1 = 0$ with $\dot{q}_1 > 0$ and plot the points $(q_2, p_2)$:
* At low energy ($E = -2.5\,mg\ell$, close to the ground state $E_{\min} = -3\,mg\ell$ for $m_1=m_2=1, \ell_1=\ell_2=1$), points trace smooth **closed curves** (quasi-periodic motion on invariant KAM tori).
* At higher energy ($E = -1.2\,mg\ell$, Lecture 003 Slide 16), the tori break down and a single trajectory fills a 2D area with **scattered points** — the signature of deterministic Hamiltonian chaos.

---
