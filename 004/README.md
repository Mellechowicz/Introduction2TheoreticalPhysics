# Laboratory Class 004 — Charged Particle in Crossed E and B Fields I: Field Tensor, Lorentz Boosts & Wien Velocity Filter (`SymPy` + `SciPy`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Industrial Motivation

Meetings 004 and 005 investigate a cornerstone model of relativistic mechanics and classical electrodynamics — **a relativistic charged particle in crossed electric and magnetic fields ($\mathbf{E} \perp \mathbf{B}$)**, following **Lecture 006 (Slides 7–15)** and **Lecture 009 (Slides 3, 8–10, 12)** and covering **Syllabus Lab Topic 2** (*solving equation of motion of charged particle in external fields*).

> **Why this model matters in industry:**
> * **Space Industry (Hall-Effect Thrusters):** Electric propulsion engines on SpaceX Starlink, OneWeb, ESA BepiColombo, and NASA Psyche apply crossed axial $\mathbf{E}$ and radial $\mathbf{B}$ fields ($E \ll cB$) to trap electrons in a closed azimuthal $\mathbf{E}\times\mathbf{B}$ drift loop while accelerating xenon/krypton ions for thrust.
> * **Semiconductor Manufacturing (Magnetron Sputtering):** Microchip interconnect and solar-cell thin-film coaters trap plasma electrons above the sputtering target in an $\mathbf{E}\times\mathbf{B}$ cycloid racetrack.
> * **Nanofabrication & Mass Spectrometry (Wien Velocity Filters):** The undeflected condition $\mathbf{v} = \mathbf{E}\times\mathbf{B}/B^2$ derived on **Lecture 009, Slide 10** filters mono-energetic ion beams in wafer ion implanters and Focused Ion Beam (FIB) systems.

In **Meeting 004** (`004/`), you will verify the covariant field transformations symbolically in `SymPy`, prototype relativistic trajectories in `SciPy`, and solve **2 self-contained problems**. (In **Meeting 005**, you will accelerate 3D ensembles and inhomogeneous $\nabla B$ drifts in compiled C.)

---

## 2. Files in `004/`

| File | Purpose |
| :--- | :--- |
| [`field_tensor_and_lorentz_boost.py`](./field_tensor_and_lorentz_boost.py) | Symbolic `SymPy` construction of $F^{\mu\nu}$ and $\tilde{F}^{\mu\nu}$, proof of Lorentz invariants $B^2 - E^2/c^2$ and $\mathbf{E}\cdot\mathbf{B}$, boost to the pure-$\mathbf{B}'$ or pure-$\mathbf{E}'$ frame, and Landau-gauge relativistic Lagrangian derivation. |
| [`crossed_fields_scipy.py`](./crossed_fields_scipy.py) | `SciPy` `DOP853` relativistic integrator `integrate_crossed_fields_scipy(...)` and world-line Lorentz booster `lorentz_boost_trajectory_x(...)` comparing all three regimes ($E < cB$, $E = cB$, $E > cB$). |

---

## 3. Step-by-Step First Run & Sanity Check

Run both starter scripts inside `004/` first:
```bash
cd 004
python3 field_tensor_and_lorentz_boost.py
python3 crossed_fields_scipy.py --no-show
```

| Script | Expected Console Sanity-Check Output | Saved Figure |
| :--- | :--- | :--- |
| `field_tensor_and_lorentz_boost.py` | `Invariance check = 0`; `Pure-magnetic frame: beta = Ey/(Bz*c)` | *(symbolic output)* |
| `crossed_fields_scipy.py` | `Max energy error ~ 1e-13`; `Max canonical P_x error ~ 1e-13` | `crossed_fields_regimes.png` |

---

## 4. Theoretical Formulation (Lectures 006 & 009)

### A. Relativistic Lagrangian & Momentum-Space ODEs
From **Lecture 006, Slide 7** and **Lecture 009, Slides 3 & 12**, a point charge $q$ of rest mass $m$ in potentials $(\phi, \mathbf{A})$ has Lagrangian:
$$L(\mathbf{r}, \mathbf{v}) = -\frac{mc^2}{\gamma} - q\phi(\mathbf{r}, t) + q\,\mathbf{v}\cdot\mathbf{A}(\mathbf{r}, t), \qquad \gamma = \frac{1}{\sqrt{1 - v^2/c^2}}.$$
For uniform crossed fields $\mathbf{E} = (0, E_y, 0)$ and $\mathbf{B} = (0, 0, B_z)$ in **Landau gauge** $\phi = -E_y y$, $\mathbf{A} = (-B_z y, 0, 0)$, coordinates $x, z$ and time $t$ are cyclic, yielding conserved canonical momenta $P_x = p_x - qB_z y$, $P_z = p_z$, and conserved total energy $\mathcal{E} = \gamma mc^2 - qE_y y$.

Numerically, we evolve position $\mathbf{r}$ and relativistic mechanical momentum $\mathbf{p} = \gamma m\mathbf{v}$ directly:
$$\frac{d\mathbf{r}}{dt} = \mathbf{v} = \frac{\mathbf{p}}{m\gamma(\mathbf{p})}, \qquad \frac{d\mathbf{p}}{dt} = q\left(\mathbf{E} + \mathbf{v}\times\mathbf{B}\right), \qquad \gamma(\mathbf{p}) = \sqrt{1 + \frac{|\mathbf{p}|^2}{(mc)^2}},$$
which automatically guarantees $|\mathbf{v}| < c$ for any finite $|\mathbf{p}|$!

### B. Lorentz Field Transformation & The Three Regimes (Lecture 009, Slide 10)
Under a boost along $+\hat{\mathbf{x}}$ ($\mathbf{E}\times\mathbf{B}$ direction) with velocity $\mathbf{V} = \beta c\,\hat{\mathbf{x}}$ and $\gamma_B = (1 - \beta^2)^{-1/2}$:
$$E_y' = \gamma_B(E_y - \beta c B_z), \qquad cB_z' = \gamma_B(cB_z - \beta E_y), \qquad B'^2 - \frac{E'^2}{c^2} = B_z^2 - \frac{E_y^2}{c^2} = \text{invariant}.$$

1. **Magnetic Regime ($E_y < cB_z$):** Choosing $\beta = E_y / (cB_z) < 1$ gives $\mathbf{E}' = \mathbf{0}$ and $B_z' = B_z / \gamma_B$! In frame $S'$, the particle executes pure circular cyclotron motion; in the lab frame $S$, this circle boosts into a **cycloid / trochoid drifting along $+\hat{\mathbf{x}}$** at the universal speed $v_d = E_y / B_z$.
2. **Critical Threshold ($E_y = cB_z$):** Null invariant $B^2 - E^2/c^2 = 0$ ("like light"); magnetic trapping breaks down.
3. **Electric Regime ($E_y > cB_z$):** Choosing $\beta = cB_z / E_y < 1$ gives $\mathbf{B}' = \mathbf{0}$; in $S'$ the particle undergoes pure electric hyperbolic acceleration, approaching speed $c$.

---

## 5. Problems for Students (2 Problems)

Work in dimensionless units $c = 1, B_z = 1$ (where lengths are in units of $mc/(qB_z)$ and times in $m/(qB_z)$). Create `my_lab004.py` inside `004/` to solve both problems below.

### Problem 1: The Wien Velocity Filter — Undeflected Beam & Mass/Charge Independence

Model an industrial **Wien velocity selector** (*Lecture 009, Slide 10*) with uniform crossed fields $\mathbf{E} = (0, 0.35, 0)$ and $\mathbf{B} = (0, 0, 1.0)$ ($c = 1.0$), whose theoretical pass-through speed is $v_W = E_y / B_z = 0.35$.

**Step-by-step instructions:**
1. Import `integrate_crossed_fields_scipy` from `crossed_fields_scipy.py`.
2. **Part A — Velocity dispersion:** For a reference ion ($q = 1.0, m = 1.0$), loop over 5 initial speeds launched horizontally from the origin (`r0 = [0, 0, 0]`, `v0 = [speed, 0, 0]`):
   `speeds = [0.20, 0.28, 0.35, 0.42, 0.50]`
   Integrate each trajectory up to `t_max = 26.0` (`n_eval = 1500`).
3. **Part B — Charge & mass independence at $v_0 = v_W = 0.35$:** Run two additional simulations at the exact Wien velocity `v0 = [0.35, 0.0, 0.0]`:
   * An **electron / negative ion** (`q = -1.0, m = 1.0`),
   * A **heavy ion** (`q = +1.0, m = 5.0`).
4. Print `np.max(np.abs(res["r"][:, 1]))` for all three $v_0 = 0.35$ runs to confirm that transverse deflection vanishes to machine precision (`< 1e-12`).
5. **Visualization (`Matplotlib`):** Create a 2-panel figure (`problem1_wien_filter.png`):
   * **Left panel:** Plot $(x(t), y(t))$ for the 5 speeds in Part A over $x \in [0, 10]$, drawing a vertical collimator slit wall at $x = 8.0$ with a narrow pass window $y \in [-0.08, +0.08]$ (`plt.axvline` or two vertical segments) showing that only $v_0 = 0.35$ passes through the aperture.
   * **Right panel:** Plot $y(t)$ vs. $t$ for the three $v_0 = 0.35$ species ($(q=+1, m=1)$, $(q=-1, m=1)$, $(q=+1, m=5)$) alongside an off-resonance heavy ion (`v0 = [0.42, 0, 0], q = 1, m = 5`) to show that off-resonance curvature *does* depend on $q/m$, whereas the null condition $v_0 = E_y/B_z$ is universal.

---

### Problem 2: Transforming the Lab Cycloid into an Exact Circle in the Boosted Frame $S'$

Verify numerically **Lecture 009, Slide 10**: a particle released from rest in crossed fields with $E_y < cB_z$ follows a pure circle once Lorentz-boosted into frame $S'$ moving at $\beta = E_y / (cB_z)$!

**Step-by-step instructions:**
1. Import `integrate_crossed_fields_scipy` and `lorentz_boost_trajectory_x` from `crossed_fields_scipy.py`.
2. Set `q = 1.0, m = 1.0, c = 1.0, Ey = 0.6, Bz = 1.0`, and integrate a particle starting **from rest at the origin** (`r0 = [0, 0, 0], v0 = [0, 0, 0]`) for `t_max = 35.0`, `n_eval = 3000`.
3. Compute the exact Lorentz boost parameters from Lecture 009, Slide 10:
   * `beta = Ey / (c * Bz)` (`= 0.6`),
   * `gamma_B = 1.0 / np.sqrt(1.0 - beta**2)` (`= 1.25`),
   * Transformed magnetic field in $S'$: `Bz_prime = Bz / gamma_B` (`= 0.8`, while `Ey_prime = 0.0`).
4. Transform the lab trajectory `(res["t"], res["r"])` into $S'$ with one function call:
   ```python
   t_prime, r_prime = lorentz_boost_trajectory_x(res["t"], res["r"], beta=beta, c=c)
   ```
5. **Analytical check of the circle radius in $S'$:**
   * Because the particle starts at rest in $S$, in frame $S'$ (which moves at $+\beta c\,\hat{\mathbf{x}}$) its initial velocity is $\mathbf{v}'(0) = (-\beta c, 0, 0)$ with Lorentz factor $\gamma' = \gamma_B = 1.25$ and initial magnetic force $q\,\mathbf{v}'(0)\times\mathbf{B}' = +q\beta c B_z'\,\hat{\mathbf{y}}$.
   * Therefore, the orbit in $S'$ is a circle centered at $(x'_c, y'_c) = (0, R')$ with relativistic Larmor radius:
     $$R' = \frac{\gamma_B m \beta c}{|q| B_z'} = \frac{\gamma_B^2 m \beta c}{|q| B_z}.$$
   * For $\beta = 0.6, \gamma_B = 1.25$: compute `R_theory = gamma_B**2 * m * beta * c / (abs(q) * Bz)` and check that `R_theory == 0.9375` and `max_y_lab == 2 * R_theory == 1.875`!
   * Compute the numerical radial deviation from this circle across all 3000 points:
     `circle_err = np.max(np.abs(np.hypot(r_prime[:, 0], r_prime[:, 1] - R_theory) - R_theory))`
     and print it (sanity check: `circle_err < 1e-9`!).
6. **Visualization (`Matplotlib`):** Create a 2-panel figure (`problem2_lorentz_boost_circle.png`):
   * **Left panel:** Lab-frame cycloid $(x(t), y(t))$ in $S$ with horizontal dashed line at $y_{\max} = 2R' = 1.875$.
   * **Right panel:** Boosted trajectory $(x'(t'), y'(t'))$ in $S'$ (`ax.set_aspect("equal")`) overlaid on a dashed analytical circle of radius $R' = 0.9375$ centered at $(0, 0.9375)$.
