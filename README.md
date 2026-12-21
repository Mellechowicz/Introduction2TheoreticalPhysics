# Introduction to Theoretical Physics — Computer Laboratory Plan & Materials

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Course Overview & Syllabus Alignment

* **Course Name:** Introduction to theoretical physics (*Podstawy fizyki teoretycznej*)
* **Course Code:** `JCMPS.Ii10.14455.26` (Academic Cycle 2026/2027)
* **Unit:** Faculty of Physics and Applied Computer Science, AGH University of Krakow
* **Field of Study:** Computer Physics (*Fizyka Komputerowa*), First-cycle (engineer), Semester 5
* **Coordinator & Lecturer:** Dr. Andrzej P. Kądzielawa (`akadzielawa@agh.edu.pl`)
* **Laboratory Workload:** 10 hours (5 meetings $\times$ 2 academic hours) + 15 hours for the individual capstone project & report

### Learning Outcomes Verified in the Laboratory

| Code | Outcome Description | Verification Method |
| :--- | :--- | :--- |
| **W1** | Knows and understands the significance of the principle of stationary action, Lagrange and Hamilton formalisms, special relativity, and Maxwell's equations in classical and modern physics. | Execution of exercises, Final Project Report |
| **U1** | Can solve basic problems of theoretical physics analytically (symbolically) or numerically. | Activity during classes, Execution of exercises, Final Project Report |
| **U2** | Can derive equations of motion within the framework of Lagrange or Hamilton formalisms for classical systems of particles, solve them analytically or numerically, and analyze the obtained results. | Activity during classes, Execution of exercises, Final Project Report |
| **K1** | Is ready to take part in group discussions utilizing their knowledge and skills, reasonably justifying proposed physical and computational solutions. | Activity during classes, Code & Report Defense |

---

## 2. Pedagogical Workflow & Architecture

Instead of starting directly with low-level C memory management and manual pointer arithmetic on Day 1, this laboratory course follows a **progressive four-stage computational physics pipeline**:

```
[1. Action / Lagrangian / Field Equation]
                 │
                 ▼
[2. Symbolic Derivation in SymPy]  ──► Euler–Lagrange / Hamilton Eqs., Conservation Laws, C Code Generation
                 │
         ┌───────┴───────┐
         ▼               ▼
[3a. SciPy Prototyping] [3b. Compiled C Library (gcc -O3 -shared -fPIC + ctypes)]
  solve_ivp / eigh        50x–150x speedup for long trajectories, ensembles & N-body
         └───────┬───────┘
                 ▼
[4. Physical Analysis & Visualization in Matplotlib]
  Phase portraits, Poincaré sections, 3D trajectories, Lorentz boosts & animations
```

---

## 3. Plan of the 5 Laboratory Meetings

| Meeting | Directory | Title & Core Focus | Lecture Alignment | Syllabus Laboratory Topic Covered |
| :---: | :--- | :--- | :--- | :--- |
| **001** | [`001/`](./001/README.md) | **Symbolic Theoretical Physics & Phase-Space Visualization (`SymPy` + `Matplotlib`)** | Lectures 001–003 (Euler–Lagrange eqs., simple pendulum, bead on a rotating hoop, Legendre transform, phase portraits) | Analytical/symbolic derivation of EOMs, effective potentials, bifurcation analysis, and phase portraits |
| **002** | [`002/`](./002/README.md) | **Numerical Integration (`SciPy`) & Accelerating Calculations with Compiled C Libraries (`gcc` + `ctypes`)** | Lectures 001, 003, 004 (Double pendulum, Hamilton's eqs., Liouville's theorem, chaos & Poincaré sections) | Bridging `SymPy` (`ccode` / `LagrangesMethod`) with `scipy.integrate.solve_ivp` and compiled C shared libraries (`libsolver.so`); 2 focused student problems |
| **003** | [`003/`](./003/README.md) | **Physical Problems I: Constrained Single-Particle Motion & Many Interacting Particles** | Lectures 002–004 (Lagrange multipliers, particle sliding off a sphere, Swinging Atwood Machine, coupled systems) | *(1)* Solving EOM of a single particle with imposed spatial constraints; *(3)* Solving EOMs of many interacting particles ($N$ coupled 2D oscillators); 2 focused student problems |
| **004** | [`004/`](./004/README.md) | **Physical Problems II: Relativistic Particle in EM Fields I — Field Tensor, 3D Lorentz Boosts & Observer Equivalence** | Lectures 006 & 009 (Relativistic action, field tensor $F^{\mu\nu}$, invariants $c^2 B^2 - E^2$ & $c\thinspace\mathbf{E}\cdot\mathbf{B}$, arbitrary 3D boosts, parallel frame $\mathbf{E}^{\star}\parallel\mathbf{B}^{\star}$) | *(2)* Charged particle in general uniform $\mathbf{E}, \mathbf{B}$ (`SymPy` + `SciPy`), trajectory covariance across 3D observers & parallel-field boost; 2 focused student problems |
| **005** | [`005/`](./005/README.md) | **Physical Problems III: Relativistic Particle in EM Fields II — Compiled C Covariant Proper-Time & Boris Pushers** | Lectures 003, 006 & 009 (Covariant $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$, mass-shell $u _ \mu u^\mu = c^2$, volume-preserving Boris pusher, high-$\gamma$ dilation) | *(2)* Compiled C proper-time & Boris pushers (`liblorentz_pusher.so`, 50x–500x speedup), 9-observer boost sweep on shared $\tau$ grid & ultra-relativistic regimes; 2 focused student problems |
| **Final** | [`project/`](./project/README.md) | **Capstone Project & Final Report on an Original Physical Problem** | Lectures 001–010 & Lab Modules 001–005 | Independent formulation, symbolic derivation (`SymPy`), high-performance numerical solution (`SciPy` + `C`), visualization (`Matplotlib`), and academic report |

---

## 4. Detailed Breakdown of Each Meeting

### Meeting 1: [`001/README.md`](./001/README.md) — `SymPy` and `Matplotlib`
* **Goals:** Learn how to translate a Lagrangian $L(q, \dot{q}, t) = T - V$ directly into symbolic Euler–Lagrange equations and a Hamiltonian $H(q, p, t) = \sum_i p_i \dot{q} _ i - L$ using `SymPy`, find equilibrium points and analytical small-angle solutions (`dsolve`), bridge symbolic expressions to fast NumPy arrays via `sympy.lambdify`, and plot phase portraits and effective potentials in `Matplotlib`.
* **Physics Examples from Lectures:**
  1. *Simple Pendulum* (Lecture 001 Ex. 1 & Lecture 003 Slide 11): Phase portrait showing closed libration orbits ($E < mg\ell$), the separatrix ($E = mg\ell$), and open rotation trajectories ($E > mg\ell$).
  2. *Bead on a Rotating Hoop* (Lecture 001 Ex. 2): Symbolic derivation of the effective potential $V _ {\text{eff}}(\theta)$, critical angular velocity $\omega_c = \sqrt{g/R}$, and pitchfork bifurcation of equilibria.
  3. *Particle on a Sphere & Atwood Machine* (Lectures 002–004): Symbolic treatment of holonomic constraints with Lagrange multipliers $\lambda$ and canonical Poisson brackets $\lbrace q_i, p_j\rbrace = \delta _ {ij}$.

### Meeting 2: [`002/README.md`](./002/README.md) — `SciPy` and Compiling C Libraries for Python (2 Explicit Problems)
* **Goals:** Master numerical ODE integration with `scipy.integrate.solve_ivp` (`RK45`, `DOP853`), compile C source files into shared libraries (`.so`) using `gcc -O3 -shared -fPIC`, pass contiguous `float64` `NumPy` arrays directly to C pointers via `ctypes` (`50x–150x` speedup), and follow an explicit `ctypes` troubleshooting guide.
* **Physics Examples & 2 Student Problems:**
  1. *Harmonic & Quartic Duffing Oscillator*: Stability comparison of Explicit Euler, symplectic Velocity Verlet, and RK4 in C (`simulate_1d_oscillator_c`), plus **Problem 1** verifying $\mathcal{O}(\Delta t^2)$ vs. $\mathcal{O}(\Delta t^4)$ energy-error scaling.
  2. *Plane Double Pendulum & Poincaré Sections* (Lecture 001 Ex. 3 & Lecture 003 Slide 16): Automated `SymPy`-to-C pipeline, `SciPy` vs. C benchmark, regular/chaotic Poincaré sections, plus **Problem 2** measuring trajectory divergence ("butterfly effect") and the maximal Lyapunov exponent.

### Meeting 3: [`003/README.md`](./003/README.md) — Constrained Single Particle & Many Interacting Particles (2 Explicit Problems)
* **Goals:** Combine the numerical workflow from Meetings 1 and 2 (`SymPy`/`lambdify` phase portraits + `SciPy` `solve_ivp` prototyping + compiled `C` symplectic Verlet) on unilateral spatial constraints (robotic contact liftoff) and $N$-body spring networks.
* **Physics Examples & 2 Student Problems:**
  1. *Particle Sliding off a Sphere & Swinging Atwood Machine* (Lectures 002–004): Lagrange multiplier normal reaction $\lambda(\theta, \dot{\theta}) = mg\cos\theta - mR\dot{\theta}^2$ with `solve_ivp` terminal event detection, plus **Problem 1** combining `SymPy`/`lambdify` energy & $N = 0$ phase-space contours with `solve_ivp` detachment trajectories across four initial push speeds $v_0$.
  2. *2D Ring of $N$ Coupled Oscillators (`SymPy`/`SciPy` vs. Compiled C)*: `particles_solver.c` exposed through the plain-`NumPy` wrapper `simulate_ring_c(...)`, plus **Problem 2** cross-checking a `SymPy`/`lambdify` `solve_ivp` prototype against C Velocity Verlet (`100x–600x` faster) and verifying $\mathcal{O}(\Delta t^2)$ energy-error scaling for $N = 8$ coupled particles.

### Meeting 4: [`004/README.md`](./004/README.md) — Relativistic Particle in EM Fields I (`SymPy` + `SciPy`, 2 Explicit Problems)
* **Goals:** Master covariant field-tensor transformations $F^{\prime\mu\nu} = B^\mu{} _ \alpha F^{\alpha\beta} (B^T) _ \beta{}^\nu$ for arbitrary 3D Lorentz boosts $\boldsymbol{\beta}$ (**Lectures 006 & 009**) and verify relativistic trajectory equivalence across inertial observers in `SciPy`.
* **Physics Examples & 2 Student Problems:**
  1. *3D Field Tensor, Invariants & Parallel Frame in `SymPy`*: Symbolic proof of $B^T\eta B = \eta$, invariance of $I_1 = c^2 B^2 - E^2$ and $I_2 = c\thinspace\mathbf{E}\cdot\mathbf{B}$, the parallel-field boost condition, and covariant force $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$.
  2. *Observer Equivalence in `SciPy`*: **Problem 1** tests trajectory covariance and proper-time invariance of a pure-$\mathbf{B}$ helix across transverse, parallel, and oblique 3D boosts; **Problem 2** transforms general non-orthogonal fields ($\mathbf{E}\cdot\mathbf{B}\neq 0$) into the parallel frame $\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$.

### Meeting 5: [`005/README.md`](./005/README.md) — Relativistic Particle in EM Fields II (`gcc` + `ctypes`, 2 Explicit Problems)
* **Goals:** Compile a high-speed C library (`solver/lorentz_pusher.c` $\to$ `liblorentz_pusher.so`, **50x–500x faster** than `SciPy`) combining a manifestly covariant **proper-time $\tau$ RK4 pusher** (shared $\tau$ grid across all observers) with the volume-preserving **Relativistic Boris Pusher**.
* **Physics Examples & 2 Student Problems:**
  1. *Shared-$\tau$ Covariant Pusher & Boris Benchmark*: Point-by-point 4-vector covariance $\lVert\Lambda x_S(\tau) - x _ {S'}(\tau)\rVert \sim 10^{-12}$, mass-shell check $u _ \mu u^\mu = c^2$, and `SciPy` vs. C Boris speedup.
  2. *2 Student Problems*: **Problem 1** sweeps 9 relativistic observers ($\beta_x \in [-0.6, 0.8]$) on a shared proper-time grid, mapping cycloid-to-circle collapse and coordinate period time dilation; **Problem 2** compares ultra-relativistic ($\gamma_0 = 10$) Boris vs. RK4 confinement and $E > cB$ hyperbolic runaway $t(\tau)$ dilation across two observers.

---

## 5. Capstone Project & Final Report ([`project/`](./project/README.md))

To complete the laboratory course, each student selects (or proposes) an **original physical problem** grounded in Classical Mechanics, Special Relativity, or Classical Electrodynamics (Lectures 001–010), solves it using the four-stage computational toolkit (`SymPy` + `SciPy` + compiled `C` library + `Matplotlib`), and submits a concise, self-contained **Final Report** within one week of the final class.

* Explicit 5-step execution checklist, grading rubric, and 15 lecture-derived project topics (with industrial applications): [`project/README.md`](./project/README.md)
* Ready-to-use report templates: [`project/report_template_en.md`](./project/report_template_en.md) and [`project/report_template_pl.md`](./project/report_template_pl.md)
* End-to-end starter code template (Kapitza inverted pendulum): [`project/starter_pipeline.py`](./project/starter_pipeline.py)

---

## 6. Workspace Setup (AGH Lab Server `taurus` & Personal Computers)

### Prerequisites
* **C Compiler:** `gcc` (supporting C11/C17/C23 and `-shared -fPIC`)
* **Python:** `python3 >= 3.10`
* **Python Packages:** `numpy`, `scipy`, `sympy`, `matplotlib`

---

### A. Working on the AGH Faculty Lab Server (`taurus`)

On the faculty server (`taurus`, Debian 13), the system administrator has already pre-installed `numpy` (2.2.4), `scipy` (1.15.3), `sympy` (1.13.3), `matplotlib` (3.10.1), and `gcc` (14.2.0) globally in `/usr/lib/python3/dist-packages`.

However, the Debian packages `python3-venv` (`ensurepip`) and `python3-pip` are **not installed** system-wide, and users do not have `sudo` privileges. As a result, running a plain `python3 -m venv .venv` fails with:
> `The virtual environment was not created successfully because ensurepip is not available.`

Use one of the **three verified solutions** below on `taurus`:

#### Solution 1: Run Directly with System `python3` (No Virtual Environment Needed)
Because all four required libraries (`numpy`, `scipy`, `sympy`, `matplotlib`) are installed globally on `taurus`, you can run every script directly:
```bash
python3 001/phase_portraits.py --no-show
```

#### Solution 2 (Recommended Virtual Environment): Install `uv` Locally in User-Space (`~/.local/bin`)
`uv` is a standalone static binary that does **not** require `sudo`, `pip`, or `python3-venv` (`ensurepip`).
1. Install `uv` locally into `~/.local/bin`:
   ```bash
   curl -LsSf https://astral.sh/uv/install.sh | sh
   source $HOME/.local/bin/env   # or: export PATH="$HOME/.local/bin:$PATH"
   ```
2. Create and activate a virtual environment (passing `--system-site-packages` reuses the system's pre-installed `numpy`, `scipy`, `sympy`, `matplotlib` instantaneously):
   ```bash
   uv venv --system-site-packages .venv
   source .venv/bin/activate
   ```
3. *(Optional)* To install any additional Python packages inside `.venv`:
   ```bash
   uv pip install <package_name>
   ```

#### Solution 3: Standard `python3 -m venv` Workaround (`--without-pip`) + Local `get-pip.py` Bootstrap
If you prefer the standard library `venv` module on a machine without `ensurepip`:
1. Pass `--without-pip --system-site-packages` so `venv` skips `ensurepip` and still generates `.venv/bin/activate`:
   ```bash
   python3 -m venv --without-pip --system-site-packages .venv
   source .venv/bin/activate
   ```
2. *(Optional)* If you need `pip` inside this virtual environment to install third-party packages, bootstrap `pip` directly from PyPA:
   ```bash
   curl -sSL https://bootstrap.pypa.io/get-pip.py | python3
   pip --version
   ```

---

### B. Setting up a Virtual Environment on Personal Computers

#### Option 1: Using standard `venv`
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy sympy matplotlib
```

#### Option 2: Using `uv`
```bash
uv venv .venv
source .venv/bin/activate
uv pip install numpy scipy sympy matplotlib
```

To deactivate any virtual environment at any time, run:
```bash
deactivate
```

### Tested Environment
All scripts and C libraries in this repository were verified on both the local workstation and the AGH server `taurus` (Debian 13, Linux `6.12.113+deb13-amd64`) with:
* `GCC` 14.2.0
* `Python` 3.13.5
* `NumPy` 2.2.4
* `SciPy` 1.15.3
* `SymPy` 1.13.3
* `Matplotlib` 3.10.1
* `uv` 0.13.10 (installed in `~/.local/bin`)
