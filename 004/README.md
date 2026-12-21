# Laboratory Class 004 — Relativistic Particle in Electromagnetic Fields I: Field Tensor, 3D Lorentz Boosts & Observer Equivalence (`SymPy` + `SciPy`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Syllabus Alignment

Meetings `004` and `005` apply our computational toolkit (`SymPy` + `SciPy` + compiled `C` + `Matplotlib`) to **a relativistic charged particle in general uniform electromagnetic fields ($\mathbf{E}, \mathbf{B}$ at arbitrary angle) viewed by multiple moving inertial observers**, covering **Lectures 006 & 009** and **Syllabus Lab Topic 2** (*solving equation of motion of charged particle in external fields*).

> **Why relativistic observer frames matter in physics & industry:**
> * **Particle Accelerators & Synchrotron Light Sources (CERN LHC, XFEL, SOLARIS):** Beam-rest-frame optics transform lab magnetic undulators into near-plane-wave electromagnetic fields via $F'^{\mu\nu} = B^\mu{} _ \alpha F^{\alpha\beta} (B^T) _ \beta{}^\nu$, simplifying radiation and stability calculations.
> * **Space Propulsion & Magnetospheres (Hall Thrusters, Solar Wind):** Boosting into the $\mathbf{E}\times\mathbf{B}$ drift frame eliminates $\mathbf{E}'$ (when $E < cB$ and $\mathbf{E}\cdot\mathbf{B} = 0$), turning complicated drifting cycloids into pure circular gyration.
> * **Relativistic Astrophysics (Pulsar Magnetospheres & Jets):** When $\mathbf{E}\cdot\mathbf{B} \neq 0$, no observer sees purely electric or purely magnetic fields — boosting to the **parallel frame** ($\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$) decouples transverse gyration from longitudinal acceleration.

In **Meeting `004`**, you will prove field-tensor covariance symbolically in `SymPy`, verify trajectory equivalence across arbitrary 3D relativistic observers in `SciPy`, and solve **2 self-contained problems**. (In **Meeting `005`**, you will compile C coordinate-time and proper-time pushers for fast multi-observer sweeps and ultra-relativistic regimes.)

---

## 2. Files in `004/`

| File | Purpose |
| :--- | :--- |
| [`field_tensor_and_lorentz_boost.py`](./field_tensor_and_lorentz_boost.py) | Symbolic `SymPy` proofs of $B^T \eta B = \eta$, Lorentz invariance of $I_1 = c^2 B^2 - E^2$ and $I_2 = c\thinspace\mathbf{E}\cdot\mathbf{B}$, the parallel-field boost condition, and covariant force $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$. Also exports plain-`NumPy` utilities: `lorentz_boost_matrix`, `boost_em_fields`, `field_invariants`, `parallel_frame_boost`, `boost_velocity`, and `boost_worldline`. |
| [`relativistic_em_scipy.py`](./relativistic_em_scipy.py) | `SciPy` `DOP853` integrator `integrate_em_scipy(...)` (tracking $(\mathbf{r}, \mathbf{p}, \tau)$ in any uniform 3D $\mathbf{E}, \mathbf{B}$) and observer-equivalence checker `compare_in_observer_frame(...)`. |

---

## 3. Step-by-Step First Run & Sanity Check

Run both starter scripts inside `004/` first:
```bash
cd 004
python3 field_tensor_and_lorentz_boost.py
python3 relativistic_em_scipy.py --no-show
```

| Script | Expected Console Sanity-Check Output | Saved Figure |
| :--- | :--- | :--- |
| `field_tensor_and_lorentz_boost.py` | `Metric check B^T eta B - eta = 0 : True`; `Boost check ... : 0 0`; `Rotation check ... : 0 0` | *(symbolic output)* |
| `relativistic_em_scipy.py` | `Max \|r'_boosted - r'_direct_S'\| ~ 5.6e-10`; `Max \|tau_S - tau_S'\| ~ 2.2e-10` | `relativistic_em_observers.png` |

---

## 4. Theoretical Formulation (Lectures 006 & 009)

Using metric signature $\eta _ {\mu\nu} = \mathrm{diag}(+1, -1, -1, -1)$, 4-position $x^\mu = (ct, \mathbf{r})$, and 4-velocity $u^\mu = dx^\mu/d\tau = (\gamma c, \gamma\mathbf{v})$:

### A. General 3D Lorentz Boost & Electromagnetic Field Tensor
An observer $S'$ moving at arbitrary velocity $\mathbf{V} = \boldsymbol{\beta} c$ ($\beta = \lVert\boldsymbol{\beta}\rVert < 1$, $\gamma = (1-\beta^2)^{-1/2}$) relative to lab frame $S$ transforms 4-vectors via $x'^\mu = B^\mu{} _ \nu(\boldsymbol{\beta})\thinspace x^\nu$ and the contravariant field tensor $F^{\mu\nu}$ (*Lecture 009, Slide 8*) via $F'^{\mu\nu} = B^\mu{} _ \alpha F^{\alpha\beta} (B^T) _ \beta{}^\nu$:

$$
\mathbf{E}' _ \parallel = \mathbf{E} _ \parallel, \quad \mathbf{E}' _ \perp = \gamma(\mathbf{E} _ \perp + \boldsymbol{\beta}\times c\mathbf{B}), \qquad \mathbf{B}' _ \parallel = \mathbf{B} _ \parallel, \quad c\mathbf{B}' _ \perp = \gamma(c\mathbf{B} _ \perp - \boldsymbol{\beta}\times\mathbf{E}).
$$

Two scalar combinations are identical for **every** inertial observer:

$$
I_1 = \frac{c^2}{2} F _ {\mu\nu} F^{\mu\nu} = c^2 B^2 - E^2, \qquad I_2 = -\frac{c^2}{4} F _ {\mu\nu} \tilde{F}^{\mu\nu} = c\thinspace\mathbf{E}\cdot\mathbf{B}.
$$

### B. Relativistic Equations of Motion & Parallel-Field Frame
In any inertial frame, a particle of charge $q$ and rest mass $m$ obeys the covariant equation $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$, equivalent in coordinate time $t$ to:

$$
\frac{d\mathbf{r}}{dt} = \mathbf{v} = \frac{\mathbf{p}}{m\gamma}, \qquad \frac{d\mathbf{p}}{dt} = q(\mathbf{E} + \mathbf{v}\times\mathbf{B}), \qquad \frac{d\tau}{dt} = \frac{1}{\gamma}, \qquad \gamma = \sqrt{1 + \frac{|\mathbf{p}|^2}{(mc)^2}}.
$$

For any non-null field, boosting along $\mathbf{E}\times\mathbf{B}$ with speed $\beta^{\star} \in [0, 1)$ satisfying

$$
\frac{\beta^{\star}}{1 + (\beta^{\star})^2} = \frac{\lVert\mathbf{E}\times c\mathbf{B}\rVert}{E^2 + c^2 B^2}
$$

reaches the **parallel frame $S^{\star}$** where $\mathbf{E}^{\star} \times \mathbf{B}^{\star} = \mathbf{0}$ (reducing to $\mathbf{E}^{\star} = \mathbf{0}$ if $I_2 = 0, I_1 > 0$, or $\mathbf{B}^{\star} = \mathbf{0}$ if $I_2 = 0, I_1 < 0$).

---

## 5. Problems for Students (2 Problems)

Work in natural dimensionless units $q = 1.0, m = 1.0, c = 1.0$. Create `my_lab004.py` inside `004/` to solve both problems below.

### Problem 1: Relativistic Covariance Across Three Observers (Transverse, Parallel & Oblique 3D Boosts)

In lab frame $S$, a charge moves in a **pure magnetic field** $\mathbf{E} _ S = (0, 0, 0)$, $\mathbf{B} _ S = (0, 0, 1)$ starting from $\mathbf{r} _ 0 = (0, 0, 0)$ with $\mathbf{v} _ 0 = (0, 0.5, 0.2)$ up to `t_max = 20.0` (`n_eval = 1200`).

**Step-by-step instructions:**
1. Import `compare_in_observer_frame` from `relativistic_em_scipy.py`.
2. Define the lab parameters and three moving observers:
   ```python
   E_S, B_S = [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]
   r0, v0, t_max = [0.0, 0.0, 0.0], [0.0, 0.5, 0.2], 20.0
   observers = [
       ("Transverse (0.4, 0, 0)", [0.4, 0.0, 0.0]),
       ("Parallel (0, 0, 0.6)",   [0.0, 0.0, 0.6]),
       ("Oblique (0.4, 0.3, 0.3)", [0.4, 0.3, 0.3]),
   ]
   ```
3. For each observer, call `cmp = compare_in_observer_frame(r0, v0, E_S, B_S, beta, t_max=t_max, n_eval=1200)` and print a neat summary table showing:
   * Transformed field magnitudes $\lVert\mathbf{E}'\rVert$, $\lVert\mathbf{B}'\rVert$,
   * Invariant errors $|I_1' - I_1|$ and $|I_2' - I_2|$,
   * Trajectory covariance error `cmp["max_pos_diff"]` (*solve in $S$ then boost* vs. *boost fields & ICs then solve in $S'$*),
   * Proper-time invariance error `cmp["max_tau_diff"]`, plus final times `t_end_S`, `t_end_Sp`, and `tau_end`.
4. **Visualization (`Matplotlib`):** Create a 2x2 figure (`problem1_observer_equivalence.png`):
   * **Top-left:** Lab frame $S$ helix projected onto $(x, y)$ (clean pure-magnetic circle).
   * **Top-right & bottom-left:** Observer trajectories $(x', y')$ for the **transverse** and **oblique 3D** boosts, overlaying `cmp["r_p_boost"]` (solid) and `cmp["sol_Sp"]["r"]` (dashed) to show visual & numerical coincidence.
   * **Bottom-right:** Coordinate time $t(\tau)$ (lab $S$) and $t'(\tau)$ (all 3 observers) plotted against invariant proper time $\tau$, demonstrating that all four observers agree on $\tau _ {\text{end}}$ while disagreeing on coordinate elapsed time!
5. **Sanity check:**
   * All three boosts preserve $I_1 = 1.0, I_2 = 0.0$ to `< 1e-14`, trajectory covariance `max_pos_diff < 1e-8`, and `tau_end = 16.8523` identically across all frames.
   * Transformed fields and final observer times:
     * Transverse `[0.4, 0, 0]`: $\lVert\mathbf{E}'\rVert = 0.4364,\quad \lVert\mathbf{B}'\rVert = 1.0911,\quad t' _ {\text{end}} = 21.456$,
     * Parallel `[0, 0, 0.6]`: $\lVert\mathbf{E}'\rVert = 0.0000,\quad \lVert\mathbf{B}'\rVert = 1.0000,\quad t' _ {\text{end}} = 22.000$,
     * Oblique `[0.4, 0.3, 0.3]`: $\lVert\mathbf{E}'\rVert = 0.6155,\quad \lVert\mathbf{B}'\rVert = 1.1742,\quad t' _ {\text{end}} = 22.928$.

---

### Problem 2: General Non-Orthogonal Fields ($\mathbf{E}\cdot\mathbf{B} \neq 0$) — Boosting to the Parallel Frame ($\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$)

Consider a general uniform EM field where $\mathbf{E}$ and $\mathbf{B}$ are neither perpendicular nor parallel:

$$
\mathbf{E} _ S = (0.0, 0.4, 0.3), \qquad \mathbf{B} _ S = (0.0, 0.0, 1.0), \qquad \mathbf{r} _ 0 = (0, 0, 0), \qquad \mathbf{v} _ 0 = (0.0, 0.3, 0.0), \qquad t _ {\max} = 14.0.
$$

Because $I_2 = c\thinspace\mathbf{E}\cdot\mathbf{B} = 0.30 \neq 0$, **no** observer can eliminate either $\mathbf{E}'$ or $\mathbf{B}'$ — the simplest possible frame is the **parallel frame $S^{\star}$** where $\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$.

**Step-by-step instructions:**
1. **Symbolic verification (`SymPy`):**
   * Define positive symbol `beta` and solve the quadratic $\frac{\beta}{1 + \beta^2} = \kappa$ for the physical root $0 < \beta^{\star} < 1$, where:

     $$
     \kappa = \frac{\lVert\mathbf{E} _ S \times \mathbf{B} _ S\rVert}{E_S^2 + B_S^2} = \frac{0.4}{0.4^2 + 0.3^2 + 1.0^2} = \frac{0.4}{1.25} = 0.32.
     $$

   * Check that your `SymPy` root matches `parallel_frame_boost(E_S, B_S)` from `field_tensor_and_lorentz_boost.py`.
2. **Numerical verification (`SciPy`):**
   * Import `boost_em_fields`, `field_invariants`, `parallel_frame_boost` from `field_tensor_and_lorentz_boost.py` and `compare_in_observer_frame` from `relativistic_em_scipy.py`.
   * Compute `beta_star = parallel_frame_boost(E_S, B_S)`, `E_star, B_star = boost_em_fields(E_S, B_S, beta_star)`, and print $\lVert\mathbf{E}^{\star} \times \mathbf{B}^{\star}\rVert$ along with $(I_1, I_2)$ in $S$ and $S^{\star}$.
   * Call `cmp = compare_in_observer_frame(r0, v0, E_S, B_S, beta_star, t_max=14.0, n_eval=1200)` and print `cmp["max_pos_diff"]`, `cmp["max_tau_diff"]`, and final Lorentz factors $\gamma_S, \gamma _ {S^{\star}}$.
3. **Projecting onto the aligned field axis $\hat{\mathbf{e}} _ \parallel = \mathbf{B}^{\star} / \lVert\mathbf{B}^{\star}\rVert$:**
   * Define orthonormal axes in $S^{\star}$ (note that $\hat{\mathbf{e}} _ 1$ is orthogonal to $\hat{\mathbf{e}} _ \parallel$ here since $B^{\star} _ x = 0$):

     $$
     \hat{\mathbf{e}} _ \parallel = \frac{\mathbf{B}^{\star}}{\lVert\mathbf{B}^{\star}\rVert}, \qquad \hat{\mathbf{e}} _ 1 = (1, 0, 0), \qquad \hat{\mathbf{e}} _ 2 = \hat{\mathbf{e}} _ \parallel \times \hat{\mathbf{e}} _ 1.
     $$

   * Project the $S^{\star}$ trajectory into parallel displacement $s _ \parallel$ and transverse coordinates $(u_1, u_2)$:

     $$
     s _ \parallel = \mathbf{r}^{\star} \cdot \hat{\mathbf{e}} _ \parallel, \qquad (u_1, u_2) = \left(\mathbf{r}^{\star} \cdot \hat{\mathbf{e}} _ 1, \quad \mathbf{r}^{\star} \cdot \hat{\mathbf{e}} _ 2\right).
     $$

4. **Visualization (`Matplotlib`):** Create a 2-panel figure (`problem2_parallel_field_frame.png`):
   * **Left panel:** Trajectory in lab frame $S$ (`x` vs `y`, drifting & accelerating across both axes) contrasted with the clean transverse circular projection $(u_1, u_2)$ in the parallel frame $S^{\star}$ (overlaying boosted $S$ vs. direct $S^{\star}$ solve!).
   * **Right panel:** Parallel coordinate $s _ \parallel(\tau)$ and Lorentz factor $\gamma^{\star}(\tau)$ vs. proper time $\tau$, demonstrating pure hyperbolic relativistic acceleration along $\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$ decoupled from circular gyration in $(u_1, u_2)$!
5. **Sanity check:**
   * $\boldsymbol{\beta}^{\star} = (0.361914, 0, 0)$, $\lVert\mathbf{E}^{\star}\rVert = 0.324398$, $\lVert\mathbf{B}^{\star}\rVert = 0.924789$, $\lVert\mathbf{E}^{\star} \times \mathbf{B}^{\star}\rVert < 10^{-15}$.
   * Invariants preserved: $I_1 = 0.750000$, $I_2 = 0.300000$; covariance `max_pos_diff < 1e-9`; $t _ {\text{end}, S^{\star}} = 12.945$ while invariant $\tau _ {\text{end}} = 6.1733$.
