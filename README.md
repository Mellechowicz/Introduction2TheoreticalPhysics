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
  solve_ivp / sparse      50x–150x speedup for long trajectories, N-body & PDEs
         └───────┬───────┘
                 ▼
[4. Physical Analysis & Visualization in Matplotlib]
  Phase portraits, Poincaré sections, 3D trajectories, vector fields & animations
```

---

## 3. Plan of the 5 Laboratory Meetings

| Meeting | Directory | Title & Core Focus | Lecture Alignment | Syllabus Laboratory Topic Covered |
| :---: | :--- | :--- | :--- | :--- |
| **001** | [`001/`](./001/README.md) | **Symbolic Theoretical Physics & Phase-Space Visualization (`SymPy` + `Matplotlib`)** | Lectures 001–003 (Euler–Lagrange eqs., simple pendulum, bead on a rotating hoop, Legendre transform, phase portraits) | Analytical/symbolic derivation of EOMs, effective potentials, bifurcation analysis, and phase portraits |
| **002** | [`002/`](./002/README.md) | **Numerical Integration (`SciPy`) & Accelerating Calculations with Compiled C Libraries (`gcc` + `ctypes`)** | Lectures 001, 003, 004 (Double pendulum, Hamilton's eqs., energy conservation, chaos & Poincaré sections) | Bridging `SymPy` (`ccode` / `LagrangesMethod`) with `scipy.integrate.solve_ivp` and compiled C shared libraries (`libsolver.so`) |
| **003** | [`003/`](./003/README.md) | **Physical Problems I: Constrained Single-Particle Motion & Many Interacting Particles** | Lectures 002–004 (Lagrange multipliers, particle sliding off a sphere, Swinging Atwood Machine, coupled systems) | *(1)* Solving EOM of a single particle with imposed spatial constraints; *(3)* Solving EOMs of many interacting particles ($N$ coupled 2D oscillators) |
| **004** | [`004/`](./004/README.md) | **Physical Problems II: The Ising Model I — Physical Derivation, Exact 1D Transfer Matrix & Variational Mean-Field Theory** | Lectures 001–003, 009 (Magnetic dipoles in external fields, lattice-gas isomorphism, variational principle $\delta F = 0$, bifurcation & Landau theory) | Deriving the Ising Hamiltonian from dipole electrodynamics & lattice gases (`SymPy`), exact 1D Transfer Matrix solution, and variational Curie–Weiss / Landau mean-field theory (`SciPy` + `Matplotlib`) |
| **005** | [`005/`](./005/README.md) | **Physical Problems III: The Ising Model II — 2D Phase Transition, Compiled C Monte Carlo (`Metropolis` & `Wolff`), Onsager Solution & Critical Phenomena** | Lectures 002, 003, 009 (Symmetry breaking, statistical ensembles, spatial correlations & field fluctuations) | Solving the 2D Ising Model via high-speed compiled C libraries (`libising_c.so`, $>230\times$ speedup), Metropolis & Wolff cluster algorithms, Onsager's exact $T_c$, and critical exponents ($\beta, \gamma, \nu, \eta$) |
| **Final** | [`project/`](./project/README.md) | **Capstone Project & Final Report on an Original Physical Problem** | Lectures 001–009 & Lab Modules 001–005 | Independent formulation, symbolic derivation (`SymPy`), high-performance numerical solution (`SciPy` + `C`), visualization (`Matplotlib`), and academic report |

---

## 4. Detailed Breakdown of Each Meeting

### Meeting 1: [`001/README.md`](./001/README.md) — `SymPy` and `Matplotlib`
* **Goals:** Learn how to translate a Lagrangian $L(q, \dot{q}, t) = T - V$ directly into symbolic Euler–Lagrange equations and a Hamiltonian $H(q, p, t) = \sum_i p_i \dot{q}_i - L$ using `SymPy`, find equilibrium points and analytical small-angle solutions (`dsolve`), bridge symbolic expressions to fast NumPy arrays via `sympy.lambdify`, and plot phase portraits and effective potentials in `Matplotlib`.
* **Physics Examples from Lectures:**
  1. *Simple Pendulum* (Lecture 001 Ex. 1 & Lecture 003 Slide 11): Phase portrait showing closed libration orbits ($E < mg\ell$), the separatrix ($E = mg\ell$), and open rotation trajectories ($E > mg\ell$).
  2. *Bead on a Rotating Hoop* (Lecture 001 Ex. 2): Symbolic derivation of the effective potential $V_{\text{eff}}(\theta)$, critical angular velocity $\omega_c = \sqrt{g/R}$, and pitchfork bifurcation of equilibria.
  3. *Particle on a Sphere & Atwood Machine* (Lectures 002–004): Symbolic treatment of holonomic constraints with Lagrange multipliers $\lambda$ and canonical Poisson brackets $\{q_i, p_j\} = \delta_{ij}$.

### Meeting 2: [`002/README.md`](./002/README.md) — `SciPy` and Compiling C Libraries for Python
* **Goals:** Master numerical ODE integration with `scipy.integrate.solve_ivp` (`RK45`, `DOP853`, event detection), understand why pure Python loops and callback overhead limit performance, automatically generate C code from `SymPy` (`sympy.physics.mechanics.LagrangesMethod` + `ccode`), compile shared libraries (`.so`) using `gcc -O3 -shared -fPIC`, and invoke them from Python via `ctypes` (`np.ctypeslib.ndpointer`) for a **50x–150x speedup**.
* **Physics Examples from Lectures:**
  1. *Harmonic & Anharmonic Oscillator*: Stability comparison of explicit Euler, symplectic Velocity Verlet, 4th-order Runge–Kutta (RK4) in C, and adaptive `solve_ivp`.
  2. *Plane Double Pendulum & Poincaré Sections* (Lecture 001 Ex. 3 & Lecture 003 Slide 16): Automated symbolic-to-C pipeline for the strongly coupled $2\times 2$ mass matrix $\mathbf{M}(\mathbf{q})\ddot{\mathbf{q}} = \mathbf{F}(\mathbf{q}, \dot{\mathbf{q}})$, wall-clock benchmark (`SciPy` vs. compiled C RK4), energy conservation verification, and generating a Poincaré section $(\theta_2, p_2)$ at $\theta_1 = 0, \dot{\theta}_1 > 0$ contrasting quasi-periodic and chaotic regimes.

### Meeting 3: [`003/README.md`](./003/README.md) — Constrained Single Particle & Many Interacting Particles
* **Goals:** Apply the `SymPy` + `SciPy` + compiled `C` + `Matplotlib` toolkit to two core classical mechanics problem classes from the syllabus: (A) single particles subject to non-trivial spatial constraints and detachment conditions, and (B) many-body systems of $N$ coupled oscillators in 2D.
* **Physics Problems:**
  1. *Particle Sliding off a Sphere* (Lecture 002 Slide 18 & Lecture 003 Slide 5–6): Combining Lagrange multipliers $\lambda(\theta, \dot{\theta}) = mg\cos\theta - mR\dot{\theta}^2$ with `solve_ivp` root-finding events to detect the exact detachment angle $\cos\theta^* = 2/3$ ($\theta^* \approx 48.19^\circ$) and transition smoothly to free flight.
  2. *Swinging Atwood Machine* (Lecture 004 Slide 12): Exploring the 2-DOF system in polar coordinates $(r, \theta)$, contrasting the integrable mass ratio $M/m = 3$ with chaotic orbits.
  3. *Ring of $N$ Coupled 2D Oscillators*: Simulating $N$ masses connected by springs of equilibrium length $l_0$ and stiffness $k_i$ using a compiled C library (`particles_solver.c`) and `Matplotlib` animation (`animation.py`), plus normal-mode eigenfrequency analysis with `scipy.linalg.eigh`.

### Meeting 4: [`004/README.md`](./004/README.md) — The Ising Model I: Physical Derivation, Exact 1D Transfer Matrix & Variational Mean-Field Theory
* **Goals:** Derive the Ising Hamiltonian $\mathcal{H} = -J\sum_{\langle i,j \rangle} s_i s_j - h\sum_i s_i$ from microscopic physical models in `SymPy`, solve the 1D chain exactly via the Transfer Matrix method, and apply the variational principle ($\delta F = 0$) to analyze the ferromagnetic phase transition in dimensions $d \ge 2$.
* **Physics Problems:**
  1. *Physical Derivations in `SymPy`*: (A) From classical electrodynamics of magnetic dipoles with exchange coupling and strong uniaxial easy-axis crystal anisotropy in an external field $\mathbf{B}$; and (B) from the Grand Canonical Lattice Gas ($n_i \in \{0, 1\}$) via the mapping $n_i = (1 + s_i)/2$.
  2. *Exact 1D Transfer Matrix Solution*: Diagonalizing the $2\times 2$ transfer matrix $\mathbf{T}$ in `SymPy` to obtain $Z_N = \text{Tr}(\mathbf{T}^N) = \lambda_+^N + \lambda_-^N$, internal energy $u(T)$, Schottky specific heat $c_V(T)$, magnetization $m(T, h)$, susceptibility $\chi(T)$, and correlation length $\xi(T)$, cross-checked against brute-force summation over $2^N$ microstates.
  3. *Variational Mean-Field & Landau Theory*: Minimizing the Bragg–Williams free energy $f_{\text{MF}}(m) = u(m) - T s(m)$ in `SymPy` ($\partial f_{\text{MF}}/\partial m = 0 \implies m = \tanh(\beta(zJm + h))$), deriving the Landau expansion (`sp.series`) and critical exponents ($\beta = 1/2, \gamma = 1$), and solving for the double-well bifurcation and hysteresis loop with `scipy.optimize.brentq`.

### Meeting 5: [`005/README.md`](./005/README.md) — The Ising Model II: 2D Phase Transition, Compiled C Monte Carlo, Onsager Solution & Critical Phenomena
* **Goals:** Solve the full 2D square-lattice Ising Model using a compiled C Markov Chain Monte Carlo library (`solver/ising_c.c` $\to$ `libising_c.so`, achieving $>230\times$ speedup over pure Python), compare single-spin Metropolis updates with nonlocal Wolff cluster updates, and confront numerical results with Onsager's exact 2D analytical solution.
* **Physics Problems:**
  1. *Kramers–Wannier Duality & Onsager's Exact Solution in `SymPy`*: Deriving the exact 2D critical temperature $k_B T_c / J = \frac{2}{\ln(1+\sqrt{2})} \approx 2.2692$ from $\sinh(2J/k_B T_c) = 1$ and the exact spontaneous magnetization $m_{\text{Onsager}}(T) = [1 - \sinh^{-4}(2J/k_B T)]^{1/8}$ ($\beta = 1/8 = 0.125$ vs. Mean-Field $\beta_{\text{MF}} = 1/2$).
  2. *High-Speed 2D Metropolis & Wolff Cluster Monte Carlo in C*: Measuring $\langle e \rangle(T)$, $\langle |m| \rangle(T)$, specific heat $c_V(T)$ ($\alpha = 0$ logarithmic peak), magnetic susceptibility $\chi(T)$ ($\gamma = 7/4$ divergence), and Binder's fourth-order cumulant $U_4(L, T)$.
  3. *Spin Domains & Correlation Length $\xi(T)$*: Visualizing 2D spin domains below, at, and above $T_c$, computing the connected spin–spin correlation function $G(r) = \langle s_0 s_r \rangle - \langle s \rangle^2$ in C, and extracting $\xi(T)$ with `scipy.optimize.curve_fit`.

---

## 5. Capstone Project & Final Report ([`project/`](./project/README.md))

To complete the laboratory course, each student selects (or proposes) an **original physical problem** grounded in Classical Mechanics, Special Relativity, or Classical Electrodynamics, solves it using the full computational toolkit learned during the 5 meetings (`SymPy` + `SciPy` + compiled `C` library + `Matplotlib`), and submits a concise, self-contained **Final Report** within one week of the final class.

* Full instructions, grading rubric, and 15 suggested project topics: [`project/README.md`](./project/README.md)
* Ready-to-use report templates: [`project/report_template_en.md`](./project/report_template_en.md) and [`project/report_template_pl.md`](./project/report_template_pl.md)
* End-to-end starter code template: [`project/starter_pipeline.py`](./project/starter_pipeline.py)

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
Because all four required libraries (`numpy`, `scipy`, `sympy`, `matplotlib`) are installed globally on `taurus`, you can run every script in `001/`–`005/` and `project/` directly:
```bash
python3 001/phase_portraits.py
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
