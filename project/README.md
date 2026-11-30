# Capstone Project & Final Report — Introduction to Theoretical Physics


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
