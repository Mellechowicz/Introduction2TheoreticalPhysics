# Laboratory Class 004 — Charged Particle in Crossed E and B Fields I: Field Tensor, Lorentz Boosts & Wien Velocity Filter (`SymPy` + `SciPy`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Industrial Motivation

Meetings 004 and 005 investigate one of the richest and most practically important models in relativistic mechanics and classical electrodynamics — **a relativistic charged particle moving in crossed electric and magnetic fields ($\mathbf{E} \perp \mathbf{B}$)**, derived directly on **Lecture 006 (Slides 7–15)** and **Lecture 009 (Slides 3, 8–10, 12)**.

> **Why this model matters in industry:**
> * **Space Industry (Hall-Effect Satellite Thrusters):** Electric engines keeping SpaceX Starlink, ESA BepiColombo, and NASA Psyche on station use crossed axial $\mathbf{E}$ and radial $\mathbf{B}$ fields ($E < cB$) to trap electrons in a closed azimuthal $\mathbf{E}\times\mathbf{B}$ drift loop while accelerating propellant ions.
> * **Semiconductor Manufacturing (Magnetron Sputtering):** Thin metal and oxide layers on microchips and solar cells are deposited using planar magnetrons where $\mathbf{E}\times\mathbf{B}$ cycloid drift confines plasma electrons in a closed racetrack over the target.
> * **Nanofabrication & Mass Spectrometry (Wien Velocity Filters):** The undeflected trajectory $\mathbf{v} = \mathbf{E}\times\mathbf{B}/B^2$ derived on **Lecture 009, Slide 10** selects mono-energetic ion beams for silicon wafer ion implanters and Focused Ion Beam (FIB) microscopes.

In Meeting 004 (`004/`), we derive the exact Lorentz transformations and invariants symbolically in `SymPy`, prototype relativistic trajectories in `SciPy`, and solve **2 focused problems**. (In Meeting 005, we accelerate 3D ensembles and inhomogeneous $\nabla B$ drifts in compiled C!)

---

## 2. Files in `004/`

| File | Purpose |
| :--- | :--- |
| [`field_tensor_and_lorentz_boost.py`](./field_tensor_and_lorentz_boost.py) | Symbolic `SymPy` construction of $F^{\mu\nu}$, $\tilde{F}^{\mu\nu}$, Lorentz invariants $B^2 - E^2/c^2$ and $\mathbf{E}\cdot\mathbf{B}$, boost to the pure-$\mathbf{B}'$ or pure-$\mathbf{E}'$ frame, and Landau-gauge relativistic Lagrangian. |
| [`crossed_fields_scipy.py`](./crossed_fields_scipy.py) | `SciPy` `DOP853` relativistic integrator `integrate_crossed_fields_scipy(...)` and Lorentz coordinate transformer `lorentz_boost_trajectory_x(...)` demonstrating all three regimes ($E < cB$, $E = cB$, $E > cB$). |

---

## 3. Problems for Students (2 Problems)

### Problem 1: The Wien Velocity Filter — Undeflected Ion Beam & Velocity Dispersion
Use `integrate_crossed_fields_scipy` with $E_y = 0.35, B_z = 1.0, c = 1.0$ ($v_W = E_y/B_z = 0.35$) to launch 5 particles along $+\hat{\mathbf{x}}$ with speeds $v_0 \in \{0.20, 0.28, 0.35, 0.42, 0.50\}$, plot their $(x, y)$ paths up to a collimator slit at $x = 8.0$, and verify that $v_0 = v_W$ passes straight through undeflected regardless of charge sign $q$ or mass $m$.

### Problem 2: Numerical Verification of the Lorentz Boost to Pure Magnetic Field $S'$
Simulate a particle starting from rest at $(0, 0, 0)$ in $E_y = 0.6, B_z = 1.0, c = 1.0$, transform its world line $(t, x(t), y(t))$ into the drift frame $S'$ moving at $\beta = E_y/(cB_z) = 0.6$ using `lorentz_boost_trajectory_x`, and verify that the lab cycloid collapses onto an exact circle in $S'$.
