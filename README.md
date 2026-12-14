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
| **004** | [`004/`](./004/README.md) | **Physical Problems II: Charged Particle in Crossed E and B Fields I — Field Tensor, Lorentz Boosts & Wien Velocity Filter** | Lectures 006 & 009 (Relativistic action, field tensor $F^{\mu\nu}$, invariants $B^2 - E^2/c^2$, $\mathbf{E}\cdot\mathbf{B}$, Lorentz field transformation & $\mathbf{E}\times\mathbf{B}$ drift) | *(2)* Relativistic charged particle in external electromagnetic fields (`SymPy` + `SciPy`), Wien ion-beam filter & pure-magnetic boost frame $S^\prime$; 2 focused student problems |
| **005** | [`005/`](./005/README.md) | **Physical Problems III: Charged Particle in Crossed E and B Fields II — Compiled C Relativistic Boris Pusher, Confinement Breakdown & $\nabla B$ Drift** | Lectures 003, 006 & 009 (Liouville volume preservation, relativistic Lorentz dynamics, $E = cB$ confinement limit & inhomogeneous magnetic drift) | *(2)* High-speed 3D relativistic trajectories & ensembles in compiled C (`liblorentz_pusher.so`, 60x–140x speedup), Hall-thruster / magnetron breakdown & $\nabla B$ charge separation; 2 focused student problems |
| **Final** | [`project/`](./project/README.md) | **Capstone Project & Final Report on an Original Physical Problem** | Lectures 001–010 & Lab Modules 001–005 | Independent formulation, symbolic derivation (`SymPy`), high-performance numerical solution (`SciPy` + `C`), visualization (`Matplotlib`), and academic report |

---

## 4. Detailed Breakdown of Each Meeting

### Meeting 1: [`001/README.md`](./001/README.md) — `SymPy` and `Matplotlib`
* **Goals:** Learn how to translate a Lagrangian $L(q, \dot{q}, t) = T - V$ directly into symbolic Euler–Lagrange equations and a Hamiltonian $H(q, p, t) = \sum_i p_i \dot{q}_i - L$ using `SymPy`, find equilibrium points and analytical small-angle solutions (`dsolve`), bridge symbolic expressions to fast NumPy arrays via `sympy.lambdify`, and plot phase portraits and effective potentials in `Matplotlib`.
* **Physics Examples from Lectures:**
  1. *Simple Pendulum* (Lecture 001 Ex. 1 & Lecture 003 Slide 11): Phase portrait showing closed libration orbits ($E < mg\ell$), the separatrix ($E = mg\ell$), and open rotation trajectories ($E > mg\ell$).
  2. *Bead on a Rotating Hoop* (Lecture 001 Ex. 2): Symbolic derivation of the effective potential $V_{\text{eff}}(\theta)$, critical angular velocity $\omega_c = \sqrt{g/R}$, and pitchfork bifurcation of equilibria.
  3. *Particle on a Sphere & Atwood Machine* (Lectures 002–004): Symbolic treatment of holonomic constraints with Lagrange multipliers $\lambda$ and canonical Poisson brackets $\{q_i, p_j\} = \delta_{ij}$.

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

### Meeting 4: [`004/README.md`](./004/README.md) — Charged Particle in Crossed E and B Fields I (`SymPy` + `SciPy`, 2 Explicit Problems)
* **Goals:** Connect covariant electrodynamics from **Lecture 006** and **Lecture 009 (Slide 10)** directly to industrial Hall-effect space thrusters, magnetron sputtering, and Wien ion-beam velocity filters.
* **Physics Examples & 2 Student Problems:**
  1. *Field Tensor $F^{\mu\nu}$, Lorentz Invariants & Landau-Gauge Lagrangian in `SymPy`*: Symbolic proof of invariance of $B^2 - E^2/c^2$ and $\mathbf{E}\cdot\mathbf{B}$, derivation of the boost $\beta = E/(cB)$ (or $cB/E$) eliminating $\mathbf{E}^\prime$ (or $\mathbf{B}^\prime$), and conservation of canonical momentum $P_x = \gamma m\dot{x} - qB_z y$.
  2. *Three Crossed-Field Regimes in `SciPy`*: Comparing bounded $\mathbf{E}\times\mathbf{B}$ drift ($E < cB$), the light-like threshold ($E = cB$), and electric runaway ($E > cB$), followed by **Problem 1** (Wien velocity filter & charge/mass independence) and **Problem 2** (Lorentz-boosting the lab cycloid into an exact circle of radius $R^\prime = \gamma_B^2 m\beta c / (|q|B_z)$ in frame $S^\prime$).

### Meeting 5: [`005/README.md`](./005/README.md) — Charged Particle in Crossed E and B Fields II (`gcc` + `ctypes`, 2 Explicit Problems)
* **Goals:** Compile a high-speed 3D relativistic particle pusher in C (`solver/lorentz_pusher.c` $\to$ `liblorentz_pusher.so`, **60x–140x faster** than `SciPy`), understand why industrial plasma/thruster simulators use the volume-preserving **Relativistic Boris Pusher** instead of non-symplectic RK4, and analyze inhomogeneous $\nabla B$ drifts.
* **Physics Examples & 2 Student Problems:**
  1. *Compiled C Relativistic Boris vs. RK4 Benchmark*: 3D helical $\mathbf{E}\times\mathbf{B}$ drift validation against `SciPy`, long-term coarse-step energy conservation, and a 24-particle C ensemble proving universal guiding-center drift $v_d = E_y/B_z$.
  2. *2 Student Problems*: **Problem 1** maps magnetic-insulation confinement breakdown $y_{\max}(\eta) = \frac{2mc}{|q|B_z}\frac{\eta}{1-\eta^2}$ across $\eta = E_y/(cB_z) \in [0.08, 1.35]$; **Problem 2** contrasts charge-blind uniform $\mathbf{E}\times\mathbf{B}$ drift against charge-separating magnetic-gradient $\nabla B$ drift for $+q$ and $-q$.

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
