# Laboratory Class 005 — Charged Particle in Crossed E and B Fields II: Compiled C Relativistic Boris Pusher, Confinement Breakdown & $\nabla B$ Drift (`gcc` + `ctypes`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Industrial Context

In Meeting 004 we proved symbolically (`SymPy`) and verified in `SciPy` that crossed uniform electromagnetic fields ($\mathbf{E} \perp \mathbf{B}$) trap charges in cycloidal $\mathbf{E}\times\mathbf{B}$ drift whenever $E < cB$ and accelerate them without bound when $E \ge cB$ (**Lecture 009, Slide 10**).

In real industrial plasma devices — such as **Hall-effect satellite thrusters**, **semiconductor magnetron sputtering chambers**, and **magnetic fusion / radiation-belt traps** — engineers must integrate millions of particle steps across parameter scans and spatially varying magnetic fields $B_z(y)$. In Meeting 005 (`005/`), we move the relativistic integrator into a compiled C shared library (`solver/lorentz_pusher.c`), achieving a **60x–140x speedup** over `SciPy`, and solve **2 focused problems**.

---

## 2. Files in `005/`

| File | Purpose |
| :--- | :--- |
| [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c) | Compiled C library providing 3D relativistic `integrate_lorentz_rk4`, volume-preserving `integrate_lorentz_boris`, and multi-particle `batch_drift_boris` with optional magnetic gradient $B_z(y) = B_0(1 + \alpha y)$. |
| [`lorentz_c_benchmark.py`](./lorentz_c_benchmark.py) | Compiles `lorentz_pusher.c`, exposes the clean Python wrapper `simulate_lorentz_c(...)`, benchmarks `SciPy` vs. C `RK4` and `Boris`, and plots 3D trajectories, long-term energy stability, and 24-particle universal drift. |

---

## 3. Problems for Students (2 Problems)

### Problem 1: Magnetic Confinement Breakdown Scan Across $\eta = E_y / (cB_z) \in [0.1, 1.4]$
Scan 25 field ratios $\eta = E_y / (cB_z) \in [0.1, 1.4]$ starting from rest using `simulate_lorentz_c(..., method="boris")`, comparing numerical average drift $\langle v_x \rangle / c$ and maximum transverse excursion $y_{\max}(\eta)$ against the exact relativistic formula $y_{\max} = \frac{2mc}{qB_z}\frac{\eta}{1 - \eta^2}$ for $\eta < 1$.

### Problem 2: Charge-Blind $\mathbf{E}\times\mathbf{B}$ Drift vs. Charge-Separating $\nabla B$ Drift
Use `simulate_lorentz_c(..., grad_B=...)` for a positive charge ($q = +1$) and negative charge ($q = -1$) to contrast uniform $\mathbf{E}\times\mathbf{B}$ drift (`Ey = 0.25, grad_B = 0.0` — both charges drift in the **same** direction $+x$, producing zero net current) against magnetic-gradient drift (`Ey = 0.0, grad_B = 0.15` — $+q$ and $-q$ drift in **opposite** directions $\pm x$, generating a net electric current!).
