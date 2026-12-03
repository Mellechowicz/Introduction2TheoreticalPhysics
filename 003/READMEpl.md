# Laboratorium 003 — Problemy fizyczne I: Ruch pojedynczej cząstki z więzami oraz układy wielu oddziałujących cząstek

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i zgodność z sylabusem

Na trzecim spotkaniu stosujemy poznane narzędzia (`SymPy` + `SciPy` + skompilowane biblioteki `C` przez `ctypes` + `Matplotlib`) do dwóch zagadnień z sylabusa przedmiotu (`JCMPS.Ii10.14455.26`):

* **Temat laboratoryjny 1 z sylabusa:** *Rozwiązywanie równania ruchu pojedynczej cząstki z nałożonymi więzami przestrzennymi.*
* **Temat laboratoryjny 3 z sylabusa:** *Rozwiązywanie równań ruchu wielu oddziałujących cząstek.*

> **Znaczenie praktyczne i przemysłowe:**
> * **Mnożniki Lagrange'a i detekcja utraty kontaktu jednostronnego ($N = 0$)** to dokładnie ten mechanizm matematyczny, który w symulatorach robotów kroczących i kołowych (`MuJoCo`, `Drake`, `Pinocchio`) odpowiada za wykrywanie oderwania stopy lub poślizgu koła.
> * **Mody zlokalizowane wokół defektów sieci** opisują pułapkowanie energii drgań wokół domieszek w kryształach półprzewodnikowych, rezonatorach MEMS oraz metamateriałach akustycznych.

---

## 2. Pliki w katalogu `003/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symboliczne wyprowadzenie (`SymPy`) i całkowanie `scipy.integrate.solve_ivp` z detekcją zdarzeń dla: (1) cząstki zsuwającej się ze sfery `simulate_particle_on_sphere(v0=0.0)` (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6) oraz (2) wahadłowej maszyny Atwooda (Wykład 004 Slajd 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Skompilowana biblioteka współdzielona C (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) symulująca pierścień 2D $N$ oddziałujących cząstek o dowolnych masach $m_i$, sztywnościach $k_i$ i długościach swobodnych $l_{0,i}$. |
| [`animation.py`](./animation.py) | Struktura `Vector2D` (`ctypes.Structure`) i klasa `Animation2D` do animacji ruchu pierścienia $N$ cząstek w `Matplotlib`. |
| [`particles.py`](./particles.py) | Wyprowadza siłę sprężystą 2D w `SymPy`, kompiluje `particles_solver.c`, oblicza częstości i wektory własne `(omegas, eigvecs)` przez `scipy.linalg.eigh` oraz generuje wykresy podsumowujące. |

---

## 3. Pierwsze uruchomienie i kontrola poprawności

Najpierw uruchom oba gotowe skrypty w katalogu `003/`, aby sprawdzić kompilację C i obejrzeć wykresy bazowe:
```bash
cd 003
python3 constrained_particle.py --no-show
python3 particles.py 12 --no-show
```
*(Pominięcie flagi `--no-show` w `particles.py` otworzy dodatkowo okno z animacją drgającego pierścienia na żywo.)*

| Skrypt | Oczekiwany wynik kontrolny w konsoli | Zapisany wykres |
| :--- | :--- | :--- |
| `constrained_particle.py` | `theta* = 48.1897 deg (cos(theta*) = 0.666667)` zgodne z analitycznym `2/3` | `constrained_single_particle.png` |
| `particles.py 12` | Kompilacja `libparticles_solver.so`; `Max relative energy error: ~1e-4` | `coupled_particles_ring.png` |

---

## 4. Sformułowanie teoretyczne

### A. Pojedyncza cząstka na sferze i więzy jednostronne (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6)
Cząstka o masie $m$ zsuwa się bez tarcia po nieruchomej sferze o promieniu $R$ w polu grawitacyjnym $g$. Nakładając więz holonomiczny $f(r) = r - R = 0$ z mnożnikiem Lagrange'a $\lambda(t)$:
$$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) - mgr\cos\theta, \qquad \frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}.$$
Po podstawieniu $r = R, \dot{r} = \ddot{r} = 0$ otrzymujemy równanie ruchu kątowego oraz siłę reakcji normalnej podłoża $N = \lambda$:
$$\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.$$
Ponieważ sfera nie może przyciągać cząstki do wewnątrz ($N \ge 0$), oderwanie następuje dokładnie w chwili $N(\theta(t^*), \dot{\theta}(t^*)) = 0$, wykrywanej automatycznie przez `solve_ivp(..., events=detachment_event)`.

### B. Pierścień 2D $N$ sprzężonych oscylatorów (`particles.py` oraz `particles_solver.c`)
Dla $N$ punktów materialnych o masach $m_i$ połączonych w zamknięty pierścień sprężynami o stałych $k_i$ i długościach spoczynkowych $l_{0,i}$ (z radialną sprężyną stabilizującą $k_{\text{rad}}$ wokół promienia $R_0$):
$$L = \sum_{i=0}^{N-1}\frac{1}{2}m_i\left(\dot{x}_i^2 + \dot{y}_i^2\right) - \sum_{i=0}^{N-1}\frac{1}{2}k_i\left(\|\mathbf{r}_{(i+1)\bmod N} - \mathbf{r}_i\| - l_{0,i}\right)^2 - \sum_{i=0}^{N-1}\frac{1}{2}k_{\text{rad}}\left(\|\mathbf{r}_i\| - R_0\right)^2.$$
Małe drgania obwodowe jednorodnego pierścienia ($m_i = m, k_i = k$) tworzą akustyczne pasmo fononowe ograniczone od góry częstością odcięcia $\omega_{\text{cutoff}}$:
$$\omega_n = 2\sqrt{\frac{k}{m}}\left|\sin\left(\frac{q_n}{2}\right)\right| \le \omega_{\text{cutoff}} = 2\sqrt{\frac{k}{m}}, \qquad q_n = \frac{2\pi n}{N}.$$

---

## 5. Zadania do wykonania (2 zadania)

Utwórz nowy skrypt (np. `moje_lab003.py` w katalogu `003/`) lub rozbuduj istniejące pliki, aby rozwiązać poniższe **2 zadania**.

### Zadanie 1: Kąt oderwania cząstki od sfery i zasięg upadku w funkcji prędkości początkowej $v_0$

Załóż, że cząstce na szczycie sfery ($\theta(0) = 0$) nadano początkową poziomą prędkość $v_0 = R\dot{\theta}(0) \ge 0$.

**Szczegółowa instrukcja krok po kroku:**
1. **Wyprowadzenie symboliczne (`SymPy`):**
   * Zdefiniuj symbole `m, g, R, v0, theta, theta_dot = sp.symbols("m g R v0 theta theta_dot", positive=True)`.
   * Zapisz zasadę zachowania energii między szczytem sfery ($\theta = 0, R\dot{\theta} = v_0$) a kątem $\theta$:
     `eq_energy = sp.Eq(sp.Rational(1, 2)*m*v0**2 + m*g*R, sp.Rational(1, 2)*m*R**2*theta_dot**2 + m*g*R*sp.cos(theta))`
   * Wyznacz z `eq_energy` kwadrat prędkości kątowej `theta_dot**2`, podstaw go do warunku oderwania $N = mg\cos\theta - mR\dot{\theta}^2 = 0$ i rozwiąż względem `sp.cos(theta)`, wykazując analitycznie:
     $$\cos\theta^*(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}.$$
   * Wypisz prędkość krytyczną $v_{0,\text{crit}} = \sqrt{gR}$ (`3.1321 m/s` dla $R = 1.0\text{ m}, g = 9.81\text{ m/s}^2$), dla której $\cos\theta^* = 1$ ($\theta^* = 0^\circ$ — natychmiastowe oderwanie już na szczycie!).
2. **Skan numeryczny (`SciPy`):**
   * Zaimportuj funkcję `simulate_particle_on_sphere` z pliku `constrained_particle.py`.
   * Przygotuj tablicę 18 prędkości `v0_vals = np.linspace(0.0, np.sqrt(9.81 * 1.0), 18)`.
   * Dla każdej wartości `v` wywołaj `res = simulate_particle_on_sphere(v0=float(v), verbose=False)` i zapisz kąt oderwania `np.degrees(res["th_detach"])` oraz poziomą współrzędną uderzenia o podłogę ($y = -R$) `res["x_hit"]`.
3. **Wizualizacja (`Matplotlib`):**
   * Sporządź dwupanelowy wykres (`problem1_sphere_detachment_v0.png`) w funkcji bezwymiarowej prędkości $\eta = v_0 / \sqrt{gR} \in [0, 1]$:
     * **Panel lewy:** Numeryczny kąt oderwania $\theta^*(\eta)$ [deg] (punkty) na tle krzywej analitycznej $\arccos\!\big(\min(1, (2 + \eta^2)/3)\big)$ (linia ciągła).
     * **Panel prawy:** Znormalizowany zasięg upadku na podłoże $x_{\text{hit}}(\eta) / R$ w funkcji $\eta$.
4. **Kontrola poprawności wyników:** Dla $\eta = 0$ otrzymasz $\theta^* \approx 48.19^\circ$ oraz $x_{\text{hit}} / R \approx 1.462$; dla $\eta = 1$ ($v_0 = \sqrt{gR}$) otrzymasz $\theta^* = 0^\circ$, a swobodny rzut poziomy z wysokości $2R$ daje dokładnie $x_{\text{hit}} / R = 2.000$!

---

### Zadanie 2: Pojedynczy lekki defekt masy i zlokalizowany mod drgań w pierścieniu $N$ cząstek

Zbadaj dynamikę pierścienia $N = 16$ sprzężonych cząstek, w którym **jedna cząstka (`i = 0`) jest czterokrotnie lżejsza** od pozostałych (`masses[0] = 0.25`, podczas gdy `masses[1:] = 1.0`).

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj `load_particles_library`, `compute_ring_normal_modes` oraz `Vector2D` z pliku `particles.py`.
2. Ustaw `N = 16`, `R0 = 2.0`, `k_rad = 4.0`, `dt = 0.005`, `n_steps = 4000`, `chord_l0 = 2.0 * R0 * np.sin(np.pi / N)`, `k_bonds = np.full(N, 12.0)` oraz `l0_bonds = np.full(N, chord_l0)`.
3. Przygotuj dwa rozkłady mas:
   * `masses_uniform = np.ones(N, dtype=np.float64)` (pierścień jednorodny),
   * `masses_defect = np.ones(N, dtype=np.float64); masses_defect[0] = 0.25` (pierścień z lekkim defektem).
4. **Analiza modów normalnych (`scipy.linalg.eigh`):**
   * Wywołaj `omegas_u, vecs_u = compute_ring_normal_modes(masses_uniform, k_bonds)` oraz `omegas_d, vecs_d = compute_ring_normal_modes(masses_defect, k_bonds)`.
   * Wypisz najwyższą częstość własną w obu układach (`omegas_u[-1]` oraz `omegas_d[-1]`).
   * **Kontrola poprawności wyników:** W pierścieniu jednorodnym wszystkie mody leżą poniżej granicy pasma $\omega_{\text{cutoff}} = 2\sqrt{12/1} \approx 6.928\text{ rad/s}$, natomiast lekka domieszka wydziela **pojedynczy zlokalizowany mod o wysokiej częstości** $\omega_{\max} \approx 10.47\text{ rad/s}$ ponad pasmem!
5. **Symulacja czasowa w skompilowanej bibliotece C (`integrate_ring_verlet_2d`):**
   * Ustaw wszystkie $N = 16$ cząstek w spoczynku na okręgu równowagi `angles = np.linspace(0, 2*np.pi, N, endpoint=False)`, **z wyjątkiem** cząstki `0`, którą wychyl radialnie na zewnątrz o `15%` (`r_init = np.full(N, R0); r_init[0] = 1.15 * R0`).
   * Wywołaj `lib.integrate_ring_verlet_2d(...)` dwukrotnie: dla `masses_uniform` oraz dla `masses_defect`.
   * Z tablic `traj_x, traj_y` oblicz wychylenie radialne zerowej cząstki $\delta r_0(t) = \sqrt{x_0(t)^2 + y_0(t)^2} - R_0$.
6. **Wizualizacja (`Matplotlib`):**
   * Sporządź dwupanelowy wykres (`problem2_ring_defect_mode.png`):
     * **Panel lewy:** Wykres słupkowy lub szpilkowy (`plt.bar` / `plt.stem`) wektora własnego najwyższego modu `vecs_d[:, -1]` w funkcji indeksu cząstki $i \in \{0, \dots, 15\}$, pokazujący silną lokalizację amplitudy na defekcie $i = 0$ i jego najbliższych sąsiadach ($i = 1, 15$).
     * **Panel prawy:** Przebieg czasowy $\delta r_0(t)$ dla $t \in [0, 20]\text{ s}$ porównujący pierścień jednorodny (energia szybko rozpływa się po całym pierścieniu) z pierścieniem z defektem (drganie o wysokiej częstości zostaje uwięzione wokół cząstki `0`!).
