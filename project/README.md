# Capstone Project & Final Report — Introduction to Theoretical Physics

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Overview & Course Completion Requirements

In accordance with the course syllabus (`JCMPS.Ii10.14455.26`), the 10-hour computer laboratory concludes with an **individual capstone project and a concise academic report** on an **original physical problem** solved by the student using the computational techniques mastered during Meetings 001–005.

* **Submission Deadline:** Within **one week** after the final laboratory meeting (sent to the instructor, Dr. Andrzej P. Kądzielawa, `akadzielawa@agh.edu.pl`).
* **Deliverables:**
  1. **Concise Report** (Markdown/PDF based on [`report_template_en.md`](./report_template_en.md) or [`report_template_pl.md`](./report_template_pl.md)),
  2. **Reproducible Source Code** (`.py` scripts and `.c` library source that compile and run cleanly).

---

## 2. Mandatory Technical Toolkit (The 4 Course Pillars)

Every final project must integrate the four techniques learned in this course:

1. **Symbolic Formulation & Derivation (`SymPy` — Meeting 001):**
   * Start from a fundamental variational principle (Action $S = \int L\,dt$, Lagrangian $L(q, \dot{q}, t)$, Hamiltonian $H(q, p, t)$, relativistic four-potential $A^\mu$, or Maxwell/Poisson equation).
   * Use `SymPy` to derive the equations of motion, verify conservation laws (Noether invariants or Poisson brackets), analyze equilibria/limiting cases, or generate C expressions via `ccode`.
2. **Reference Numerical Solution (`SciPy` — Meeting 002):**
   * Prototype and verify your equations using `scipy.integrate.solve_ivp`, `scipy.sparse.linalg.spsolve`, `scipy.linalg.eigh`, or `scipy.integrate.quad`.
3. **High-Performance Compiled C Library (`gcc` + `ctypes` — Meeting 002):**
   * Compile the core numerical solver (RK4, Velocity Verlet, or PDE relaxation) into a shared library (`.so`) using `gcc -O3 -shared -fPIC` (or [`CSharedLibraryCompiler`](../002/ccompiler.py)), invoke it from Python via `ctypes`, and include a wall-clock speedup benchmark against `SciPy` / pure Python.
4. **Scientific Visualization & Physical Analysis (`Matplotlib` — Meetings 001–005):**
   * Produce clear, well-labeled figures (phase portraits, Poincaré sections, 3D trajectories, effective potentials, vector fields, and conservation-law error plots) and interpret the physical phenomena.

### Starter Template
Run [`starter_pipeline.py`](./starter_pipeline.py) to see a complete, self-contained example of all four steps applied to the **Kapitza Vibrating-Pivot Inverted Pendulum**:
```bash
python3 starter_pipeline.py
```

---

## 3. Grading Rubric (Mapped to Syllabus Learning Outcomes)

| Criterion | Syllabus Outcome | Weight | What Is Evaluated |
| :--- | :---: | :---: | :--- |
| **1. Theoretical Formulation** | **W1** | **20%** | Correct Lagrangian / Hamiltonian / field equation, generalized or curvilinear coordinates, constraints, and identification of symmetries & conserved quantities. |
| **2. Symbolic Analysis (`SymPy`)** | **U1, U2** | **25%** | Clean symbolic derivation of EOMs, canonical momenta, small-oscillation or limiting-case analysis, and automated expression export. |
| **3. Numerical Solution (`SciPy` + Compiled `C`)** | **U1, U2** | **30%** | Proper choice of numerical integrator, compilation of the C shared library via `ctypes`, agreement between `SciPy` and C, conservation-law accuracy ($\Delta E / E_0$), and speedup benchmark. |
| **4. Visualization (`Matplotlib`) & Physical Conclusions** | **U2, K1** | **25%** | Clarity and completeness of figures (phase space, trajectories/fields, parameter comparison) and sound physical justification of results in the report. |

---

## 4. Suggested Original Project Topics

You may choose one of the **15 curated topics** below (each goes beyond the in-class examples while using the same toolkit) or propose your own original problem to the instructor:

### Branch I: Classical Mechanics, Constraints & Nonlinear Dynamics (Lectures 001–004)

1. **The Kapitza Pendulum — Dynamic Stabilization of an Inverted Pendulum** *(demonstrated in [`starter_pipeline.py`](./starter_pipeline.py); extend to phase portraits and stability diagrams in the $(a/\ell, \omega/\omega_0)$ parameter plane)*.
2. **Bead on a Rotating Paraboloid or Ellipsoid with Frictionless/Coulomb Constraint:**
   * Formulate $L(\rho, \varphi, \dot{\rho}, \dot{\varphi})$ for a particle constrained to $z = \alpha \rho^2$ rotating at $\Omega$ (or stationary with angular momentum $p_\varphi$), derive the normal reaction force $\lambda$ via Lagrange multipliers, and map stable circular orbits and radial oscillations.
3. **The Restricted Three-Body Problem (Lagrange Points $L_1$–$L_5$ & Halo/Trojan Orbits):**
   * Formulate the planar corotating Lagrangian of a test mass in the gravitational field of two massive primaries ($M_1, M_2$), find the 5 Lagrange equilibrium points symbolically/numerically, and use a compiled C RK4 solver to map tadpole and horseshoe orbits around $L_4, L_5$ and verify the **Jacobi integral**.
4. **Fermi–Pasta–Ulam–Tsingou (FPUT) Nonlinear Chain & Recurrence:**
   * Extend the $N$-particle oscillator chain from Meeting 003 by adding cubic or quartic spring anharmonicity $V = \sum_i \left[\frac{1}{2}k(\Delta x_i)^2 + \frac{1}{3}\alpha(\Delta x_i)^3\right]$. Excite the fundamental normal mode ($n = 1$) in C and track the Fourier mode energies $E_n(t)$ over long times to observe **FPUT recurrence** instead of immediate thermal equipartition!
5. **Double Pendulum on a Movable Cart (3-DOF Coupled System):**
   * A double pendulum suspended from a cart of mass $M$ free to slide horizontally without friction. Use `SymPy` (`LagrangesMethod`) to confirm conservation of total horizontal momentum $P_x$, eliminate the cart coordinate or solve the $3\times 3$ mass matrix in C, and compare Poincaré sections for heavy vs. light carts ($M/m \to \infty$ vs. $M/m = 1$).

### Branch II: Special Relativity & Relativistic Particle Dynamics (Lectures 005–006)

6. **Relativistic Kepler Problem — Perihelion Precession from Special Relativity:**
   * For a relativistic particle in an attractive Coulomb/Kepler potential $V(r) = -\kappa / r$, the Lagrangian in polar coordinates $(r, \varphi)$ is $L = -mc^2\sqrt{1 - (\dot{r}^2 + r^2\dot{\varphi}^2)/c^2} + \kappa/r$. Derive the EOMs in `SymPy`, prove that angular momentum $p_\varphi = \gamma mr^2\dot{\varphi}$ is conserved, and integrate in C to show that bound elliptical orbits precess at $\Delta\varphi = 2\pi\left(\frac{1}{\sqrt{1 - \kappa^2/(p_\varphi c)^2}} - 1\right)$ per revolution!
7. **Relativistic Harmonic Oscillator — Amplitude-Dependent Period:**
   * Formulate $L = -mc^2\sqrt{1 - \dot{x}^2/c^2} - \frac{1}{2}kx^2$, derive the relativistic Hamiltonian $H = \sqrt{m^2c^4 + p^2c^2} + \frac{1}{2}kx^2 = E$, plot the relativistic vs. classical phase portraits, and benchmark the period $T(E)$ as maximum velocity approaches $c$.
8. **Relativistic Compton Scattering & Two-Body Decay Kinematics Visualizer (Lecture 006, Slides 19–22):**
   * Use `SymPy` four-vector algebra ($p^\mu p_\mu = m^2c^2$) to derive the Compton wavelength shift $\Delta\lambda = \frac{h}{mc}(1 - \cos\theta)$ and relativistic Doppler/headlight angular distributions (Lecture 006, Slides 12–13), and simulate a Monte Carlo relativistic beam decay $M \to m_1 + m_2$ in C + `Matplotlib`.
9. **Relativistic Charged Particle in an Electromagnetic Standing Wave (Ponderomotive Trap):**
   * Integrate the 3D relativistic Lorentz equations for a particle in $\mathbf{E} = E_0\cos(kz)\cos(\omega t)\hat{\mathbf{x}}$, $\mathbf{B} = (E_0/c)\sin(kz)\sin(\omega t)\hat{\mathbf{y}}$ in C, demonstrating figure-eight relativistic quiver motion and ponderomotive trapping at field nodes.
10. **Thomas Precession & Relativistic Boost Composition (Lectures 005–006):**
    * Symbolically verify in `SymPy` that the product of two non-collinear Lorentz boosts $\Lambda(\mathbf{v}_2)\Lambda(\mathbf{v}_1)$ is not a pure boost but includes a spatial Wigner rotation, and numerically integrate the spin/velocity precession along a relativistic circular orbit in C.

### Branch III: Classical Electrodynamics, Lattice Spin Systems & The Ising Model (Lecture 009 & Meetings 004–005)

11. **Geometric Frustration in the 2D Antiferromagnetic Ising Model on a Triangular Lattice:**
    * On a triangular lattice (coordination number $z = 6$), antiferromagnetic interactions ($J < 0$) cannot be simultaneously satisfied on every elementary triangle (**geometric frustration**). Derive the mean-field equations and ground-state degeneracy in `SymPy`, implement a triangular-lattice C Monte Carlo library (`ising_c.c` extension), and map the magnetization plateaus ($m = 1/3$ ferrimagnetic state!) in an external magnetic field $h$.
12. **3D Simple-Cubic Ising Model — Critical Temperature & Universality Class in Compiled C:**
    * Extend the 2D compiled C Metropolis & Wolff cluster library ([`../005/solver/ising_c.c`](../005/solver/ising_c.c)) to a 3D simple cubic lattice $L \times L \times L$ ($z = 6$). Compare your 3D Monte Carlo critical temperature ($k_B T_c^{3\text{D}}/J \approx 4.5115$) and critical exponents ($\beta \approx 0.326, \gamma \approx 1.237$) against the 3D variational Mean-Field prediction ($k_B T_c^{\text{MF}}/J = 6, \beta_{\text{MF}} = 1/2$) derived in `SymPy`.
13. **The Spin-1 Blume–Capel Model ($s_i \in \{-1, 0, +1\}$) & Tricritical Phase Diagram:**
    * Generalize the Ising model to spin-1 variables with crystal-field splitting $\Delta$: $\mathcal{H} = -J\sum_{\langle i,j \rangle} s_i s_j + \Delta\sum_i s_i^2 - h\sum_i s_i$. Derive the variational Bragg–Williams Landau expansion in `SymPy` to locate the **tricritical point** $(\Delta_t, T_t)$ separating second-order and first-order phase transitions, and verify the phase diagram via a compiled C Monte Carlo solver.
14. **Penning Trap — 3D Quadrupole Electrostatic + Uniform Magnetic Confinement (Lecture 009):**
    * Combine the quadrupole electrostatic potential $\Phi(\rho, z) = \frac{V_0}{2d^2}\left(z^2 - \frac{1}{2}\rho^2\right)$ (satisfying Laplace's equation $\nabla^2\Phi = 0$) with a uniform axial magnetic field $\mathbf{B} = B_0\hat{\mathbf{z}}$ ($A_\varphi = \frac{1}{2}\rho B_0$). Derive the cylindrical EOMs in `SymPy`, integrate in C, and decompose the 3D trajectory into the three characteristic eigenmotions: **cyclotron**, **axial**, and **magnetron** oscillations!
15. **Kawasaki Spin-Exchange Dynamics & Phase Separation in a Binary Alloy (Conserved Order Parameter Ising Model):**
    * Using the Lattice Gas / Binary Alloy isomorphism derived in Meeting 004 ($n_i = (1 + s_i)/2$), implement **Kawasaki two-spin exchange dynamics** in C (which conserves total magnetization $\sum_i s_i = \text{const.}$), quench the system from $T > T_c$ to $T < T_c$, and measure the domain coarsening power law $R(t) \propto t^{1/3}$ (Lifshitz–Slyozov law)!
