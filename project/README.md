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
   * Compile the core numerical solver (RK4, Velocity Verlet, Relativistic Boris, or PDE relaxation) into a shared library (`.so`) using `gcc -O3 -shared -fPIC` (or [`CSharedLibraryCompiler`](../002/ccompiler.py)), invoke it from Python via `ctypes`, and include a wall-clock speedup benchmark against `SciPy` / pure Python.
4. **Scientific Visualization & Physical Analysis (`Matplotlib` — Meetings 001–005):**
   * Produce clear, well-labeled figures (phase portraits, Poincaré sections, 3D trajectories, effective potentials, vector fields, and conservation-law error plots) and interpret the physical phenomena.

### Starter Template
Run [`starter_pipeline.py`](./starter_pipeline.py) to see a complete, self-contained example of all four steps applied to the **Kapitza Vibrating-Pivot Inverted Pendulum**:
```bash
python3 starter_pipeline.py --no-show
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

## 4. Suggested Original Project Topics (15 Lecture-Derived Models)

You may choose one of the **15 curated topics** below (each comes directly from Lectures 001–010 while going beyond the in-class exercises) or propose your own original problem to the instructor:

### Branch I: Classical Mechanics, Constraints & Nonlinear Dynamics (Lectures 001–004)

1. **The Kapitza Pendulum — Dynamic Stabilization of an Inverted Pendulum** *(demonstrated in [`starter_pipeline.py`](./starter_pipeline.py); extend to phase portraits and stability diagrams in the $(a/\ell, \omega/\omega_0)$ parameter plane; **Industrial link:** dynamic stabilization in precision vibration control & Paul traps)*.
2. **Bead on a Rotating Paraboloid or Ellipsoid with Frictionless Constraint:**
   * Formulate $L(\rho, \varphi, \dot{\rho}, \dot{\varphi})$ for a particle constrained to $z = \alpha \rho^2$ rotating at $\Omega$ (or stationary with angular momentum $p_\varphi$), derive the normal reaction force $\lambda$ via Lagrange multipliers, and map stable circular orbits and radial oscillations (**Industrial link:** centrifugal liquid-mirror telescopes & rotary separators).
3. **The Restricted Three-Body Problem (Lagrange Points $L_1$–$L_5$ & Halo/Trojan Orbits):**
   * Formulate the planar corotating Lagrangian of a test mass in the gravitational field of two massive primaries ($M_1, M_2$), find the 5 Lagrange equilibrium points symbolically/numerically, and use a compiled C RK4 solver to map tadpole and horseshoe orbits around $L_4, L_5$ and verify the **Jacobi integral** (**Industrial link:** deep-space station-keeping at Sun–Earth $L_2$, e.g. JWST & ESA Euclid).
4. **Fermi–Pasta–Ulam–Tsingou (FPUT) Nonlinear Chain & Recurrence:**
   * Extend the $N$-particle oscillator chain from Meeting 003 by adding cubic or quartic spring anharmonicity $V = \sum_i \left[\frac{1}{2}k(\Delta x_i)^2 + \frac{1}{3}\alpha(\Delta x_i)^3\right]$. Excite the fundamental normal mode ($n = 1$) in C and track Fourier mode energies $E_n(t)$ over long times to observe **FPUT recurrence** (**Industrial link:** nonlinear acoustic waveguides & mechanical metamaterials).
5. **Double Pendulum on a Movable Cart (3-DOF Coupled System):**
   * A double pendulum suspended from a cart of mass $M$ free to slide horizontally without friction. Use `SymPy` (`LagrangesMethod`) to confirm conservation of total horizontal momentum $P_x$, solve the $3\times 3$ mass matrix in C, and compare Poincaré sections for heavy vs. light carts (**Industrial link:** underactuated robotics, gantry crane payload sway control & humanoid balance).

### Branch II: Special Relativity & Relativistic Particle Dynamics (Lectures 005–006)

6. **Relativistic Kepler/Coulomb Problem — Perihelion Precession from Special Relativity (Lecture 002 Slide 10 & Lecture 006 Slide 14):**
   * For a relativistic particle in an attractive potential $V(r) = -\kappa / r$, write $L = -mc^2\sqrt{1 - (\dot{r}^2 + r^2\dot{\varphi}^2)/c^2} + \kappa/r$ in polar coordinates. Derive the EOMs in `SymPy`, prove conservation of $p_\varphi = \gamma mr^2\dot{\varphi}$, and integrate rosette orbits in C to verify the precession angle $\Delta\varphi = 2\pi\left(\frac{1}{\sqrt{1 - \kappa^2/(p_\varphi c)^2}} - 1\right)$ (**Industrial link:** relativistic heavy-element battery/catalyst chemistry & GNSS orbital corrections).
7. **Relativistic Harmonic Oscillator & Longitudinal vs. Transverse Inertia (Lecture 006, Slides 14–18):**
   * Formulate $L = -mc^2\sqrt{1 - \dot{x}^2/c^2} - \frac{1}{2}kx^2$, derive $H = \sqrt{m^2c^4 + p^2c^2} + \frac{1}{2}kx^2 = E$, compare relativistic vs. Newtonian phase portraits, and benchmark the amplitude-dependent period $T(E)$ in C as $v_{\max} \to c$ (**Industrial link:** compact hospital radiotherapy electron linacs).
8. **Relativistic Compton Scattering & Two-Body Decay Kinematics in Flight (Lecture 006, Slides 12–13, 19–22):**
   * Use `SymPy` four-vector algebra ($p^\mu p_\mu = m^2c^2$) to derive two-body decay energies ($\pi^+ \to \mu^+\nu_\mu$) and the Compton shift $\Delta\lambda = \frac{h}{mc}(1 - \cos\theta)$, then compile a C four-vector Lorentz-boost kernel to map lab-frame angular cones and energy spectra (**Industrial link:** PET medical scanners, Compton gamma cameras & industrial muon tomography of blast furnaces).
9. **Relativistic Charged Particle in an Electromagnetic Standing Wave (Ponderomotive Trap):**
   * Integrate the 3D relativistic Lorentz/Boris equations in C for $\mathbf{E} = E_0\cos(kz)\cos(\omega t)\hat{\mathbf{x}}$, $\mathbf{B} = (E_0/c)\sin(kz)\sin(\omega t)\hat{\mathbf{y}}$, demonstrating figure-eight quiver motion and ponderomotive trapping at field nodes (**Industrial link:** high-intensity laser wakefield accelerators & optical dipole traps).
10. **Hamiltonian Phase-Space Flow & Direct Numerical Test of Liouville's Theorem (Lecture 003 Slide 15 & Lecture 004 Slide 6):**
    * Prove symbolically in `SymPy` that $\partial_q \dot{q} + \partial_p \dot{p} = 0$ holds even for explicitly time-dependent Hamiltonians $H(q, p, t)$, and compile a C ensemble integrator evolving a 2000-vertex phase-space polygon to verify exact area conservation via the shoelace formula (**Industrial link:** symplectic robotics simulators & particle-beam emittance optics).

### Branch III: Classical Electrodynamics, Static Fields, Waves & Radiation (Lectures 009–010)

11. **Biot–Savart Law & Helmholtz Coils — Uniform Magnetic Field Cage Design (Lecture 010, Slide 7):**
    * Derive the on-axis field $B_z(z) = \frac{\mu_0 I R^2}{2(R^2 + z^2)^{3/2}}$ of a circular loop in `SymPy`, prove that $B_z'(0) = B_z''(0) = 0$ fixes the Helmholtz spacing $d = R$, and compile a C 3D Biot–Savart wire-superposition library to map $\mathbf{B}(x, y, z)$ streamlines and the `1%` uniform-field volume for Helmholtz vs. anti-Helmholtz coils (**Industrial link:** 3-axis magnetic shielding cages for trapped-ion/neutral-atom quantum computers, CubeSat ADCS magnetorquer testbeds & MRI shimming).
12. **2D Poisson Equation ($\nabla^2\phi = -\rho/\epsilon_0$) for Capacitor & Ion-Trap Electrodes (Lecture 009 Slide 14 & Lecture 010 Slides 5–6):**
    * Derive multipole far-field expansions in `SymPy`, prototype a coarse 2D Dirichlet/Neumann boundary-value solver in `SciPy`, and compile a fast C Gauss–Seidel / SOR relaxation solver for finite parallel-plate capacitor or quadrupole trap electrodes inside a grounded shield, plotting equipotentials and $\mathbf{E} = -\nabla\phi$ (**Industrial link:** surface-electrode quantum-computing chips, semiconductor TCAD & robotic capacitive proximity skins).
13. **Charged Particle in Cylindrical Coordinates — Axisymmetric Magnetic Mirror (Lecture 002 Slide 8 & Lecture 009 Slides 3, 12):**
    * Formulate $L(\rho, \varphi, z, \dot{\rho}, \dot{\varphi}, \dot{z})$ for an axisymmetric vector potential $A_\varphi(\rho, z)$ in `SymPy`, prove Noether conservation of $p_\varphi = m\rho^2\dot{\varphi} + q\rho A_\varphi$, and compile a C solver to map adiabatic reflection vs. loss-cone escape in a converging magnetic bottle (**Industrial link:** SpaceX/ESA Hall-effect & ion thrusters, Van Allen satellite radiation shielding & HTS magnetic-mirror fusion).
14. **Penning Trap — 3D Quadrupole Electrostatic + Uniform Magnetic Confinement (Lecture 009):**
    * Combine the quadrupole potential $\phi(\rho, z) = \frac{V_0}{2d^2}\left(z^2 - \frac{1}{2}\rho^2\right)$ ($\nabla^2\phi = 0$) with uniform $\mathbf{B} = B_0\hat{\mathbf{z}}$ ($A_\varphi = \frac{1}{2}\rho B_0$). Derive the cylindrical EOMs in `SymPy`, integrate in C, and decompose the 3D trajectory into **cyclotron**, **axial**, and **magnetron** eigenmodes (**Industrial link:** trapped-ion quantum processors & ultra-high-resolution FT-ICR pharmaceutical mass spectrometry).
15. **Liénard–Wiechert Retarded Fields, Synchrotron Headlight Cone & Relativistic Light Sail (Lecture 010, Slides 10–16):**
    * Choose either: *(a)* compiling a C 2D retarded-time & Liénard–Wiechert field solver ($c(t - t_r) = |\mathbf{r} - \mathbf{r}_q(t_r)|$) to visualize the expanding causal radiation kink of a stopped relativistic charge and the $1/\gamma$ synchrotron headlight cone (**Industrial link:** industrial X-ray CT tubes & SOLARIS synchrotron beamlines); or *(b)* combining Poynting radiation pressure $2\langle S\rangle/c$ with relativistic Doppler shift in C to simulate a laser-pushed spacecraft light sail (**Industrial link:** solar-sail astrodynamics & GNSS solar-pressure orbit corrections).

---

## 5. Explicit 5-Step Project Execution Checklist

Follow these five concrete steps so your project stays clean, fast, and stress-free:

1. **Step 1 — Pick and Narrow Your Model (15 min):**
   * Pick one topic from Section 4 (or confirm your own idea with the instructor) and fix concrete dimensionless parameters (e.g. $m = 1, g = 1, \ell = 1$ or $m = 1, q = 1, c = 1, B_0 = 1$) before writing C code.
2. **Step 2 — Write the `SymPy` Derivation Script (~30–50 lines):**
   * Derive the equations of motion (or field relations) symbolically, print at least one conserved quantity (energy $E$, canonical momentum $p_\varphi / P_x$, or field invariant) or analytical limiting case, and verify dimensions/signs.
3. **Step 3 — Prototype One Reference Run in `SciPy` (~30 lines):**
   * Solve one trajectory or coarse grid using `scipy.integrate.solve_ivp` (`DOP853`, `rtol=1e-9`) or `scipy.sparse.linalg.spsolve`, and check that your conserved quantity stays constant (`< 1e-8`).
4. **Step 4 — Move the Core Loop to Compiled C (`gcc -O3 -shared -fPIC` + `ctypes`):**
   * Copy [`../002/ccompiler.py`](../002/ccompiler.py) (or import it via `sys.path`), compile your `.c` solver into a `.so` library, verify that the C output agrees with `SciPy` on the same initial condition, and time both with `time.perf_counter()` to fill in the benchmark table.
5. **Step 5 — Generate 2–4 Figures & Fill Out the Report Template:**
   * Save publication-quality figures (`dpi=160`, labeled axes with units, clear legends, grid), copy [`report_template_en.md`](./report_template_en.md) or [`report_template_pl.md`](./report_template_pl.md), fill in the five sections, and verify everything runs cleanly from a fresh terminal:
     ```bash
     python3 your_project_script.py --no-show
     ```
