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

---

## 4. Detailed Breakdown of Each Meeting

### Meeting 1: [`001/README.md`](./001/README.md) — `SymPy` and `Matplotlib`
* **Goals:** Learn how to translate a Lagrangian $L(q, \dot{q}, t) = T - V$ directly into symbolic Euler–Lagrange equations and a Hamiltonian $H(q, p, t) = \sum_i p_i \dot{q}_i - L$ using `SymPy`, find equilibrium points and analytical small-angle solutions (`dsolve`), bridge symbolic expressions to fast NumPy arrays via `sympy.lambdify`, and plot phase portraits and effective potentials in `Matplotlib`.
* **Physics Examples from Lectures:**
  1. *Simple Pendulum* (Lecture 001 Ex. 1 & Lecture 003 Slide 11): Phase portrait showing closed libration orbits ($E < mg\ell$), the separatrix ($E = mg\ell$), and open rotation trajectories ($E > mg\ell$).
  2. *Bead on a Rotating Hoop* (Lecture 001 Ex. 2): Symbolic derivation of the effective potential $V_{\text{eff}}(\theta)$, critical angular velocity $\omega_c = \sqrt{g/R}$, and pitchfork bifurcation of equilibria.
  3. *Particle on a Sphere & Atwood Machine* (Lectures 002–004): Symbolic treatment of holonomic constraints with Lagrange multipliers $\lambda$ and canonical Poisson brackets $\{q_i, p_j\} = \delta_{ij}$.

---

## 5. Workspace Setup

### Prerequisites
* **C Compiler:** `gcc` (`-shared -fPIC`)
* **Python:** `python3 >= 3.10` with `numpy`, `scipy`, `sympy`, `matplotlib`

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy sympy matplotlib
```
