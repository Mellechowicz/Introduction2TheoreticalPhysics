# Laboratorium 003 — Problemy fizyczne I: Ruch pojedynczej cząstki z więzami oraz układy wielu oddziałujących cząstek

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i zgodność z sylabusem

Na trzecim spotkaniu stosujemy poznane narzędzia (`SymPy` + `SciPy` + skompilowane biblioteki `C` przez `ctypes` + `Matplotlib`) do dwóch zagadnień z sylabusa przedmiotu (`JCMPS.Ii10.14455.26`):

* **Temat laboratoryjny 1 z sylabusa:** *Rozwiązywanie równania ruchu pojedynczej cząstki z nałożonymi więzami przestrzennymi.*
* **Temat laboratoryjny 3 z sylabusa:** *Rozwiązywanie równań ruchu wielu oddziałujących cząstek.*

> **Znaczenie praktyczne i przemysłowe:**
> * **Mnożniki Lagrange'a i detekcja utraty kontaktu jednostronnego ($N = 0$)** to dokładnie ten mechanizm matematyczny, który w symulatorach robotów kroczących i kołowych (`MuJoCo`, `Drake`, `Pinocchio`) odpowiada za wykrywanie oderwania stopy lub poślizgu koła.
> * **Sprzężone sieci sprężyste $N$ ciał i symplektyczne całkowanie Verleta w C** stanowią rdzeń obliczeniowy symulacji dynamiki molekularnej (`LAMMPS`, `GROMACS`), silników fizyki ciał odkształcalnych oraz analizy drgań konstrukcji — tam szybkie prototypowanie w Pythonie (`SymPy`/`SciPy`) łączy się ze skompilowanymi pętlami C.

---

## 2. Pliki w katalogu `003/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symboliczne wyprowadzenie (`SymPy`) i całkowanie `scipy.integrate.solve_ivp` z detekcją zdarzeń dla: (1) cząstki zsuwającej się ze sfery `simulate_particle_on_sphere(v0=0.0)` (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6) oraz (2) wahadłowej maszyny Atwooda (Wykład 004 Slajd 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Skompilowana biblioteka współdzielona C (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) symulująca pierścień 2D $N$ oddziałujących cząstek o dowolnych masach $m_i$, sztywnościach $k_i$ i długościach swobodnych $l _ {0,i}$. |
| [`animation.py`](./animation.py) | Struktura `Vector2D` (`ctypes.Structure`) i klasa `Animation2D` do opcjonalnej animacji ruchu pierścienia na żywo (`--animate`). |
| [`particles.py`](./particles.py) | Wyprowadza i konwertuje (`sp.lambdify`) siłę sprężystą 2D w `SymPy`, kompiluje `particles_solver.c`, udostępnia nakładkę `simulate_ring_c(...)` na zwykłych tablicach `NumPy` oraz rysuje wykresy bazowe. |

---

## 3. Pierwsze uruchomienie i kontrola poprawności

Najpierw uruchom oba gotowe skrypty w katalogu `003/`, aby sprawdzić kompilację C i obejrzeć wykresy bazowe:
```bash
cd 003
python3 constrained_particle.py --no-show
python3 particles.py 12
```
*(Przekazanie flagi `--animate` do `particles.py` otworzy dodatkowo okno z animacją drgającego pierścienia na żywo.)*

| Skrypt | Oczekiwany wynik kontrolny w konsoli | Zapisany wykres |
| :--- | :--- | :--- |
| `constrained_particle.py` | `theta* = 48.1897 deg (cos(theta*) = 0.666667)` zgodne z analitycznym `2/3` | `constrained_single_particle.png` |
| `particles.py 12` | Kompilacja `libparticles_solver.so`; `Max relative energy error: ~1e-4` | `coupled_particles_ring.png` |

---

## 4. Sformułowanie teoretyczne

### A. Pojedyncza cząstka na sferze i więzy jednostronne (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6)
Cząstka o masie $m$ zsuwa się bez tarcia po nieruchomej sferze o promieniu $R$ w polu grawitacyjnym $g$. Nakładając więz holonomiczny $f(r) = r - R = 0$ z mnożnikiem Lagrange'a $\lambda(t)$:

$$
L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) - mgr\cos\theta, \qquad \frac{d}{dt}\frac{\partial L}{\partial \dot{q} _ i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}.
$$

Po podstawieniu $r = R, \dot{r} = \ddot{r} = 0$ otrzymujemy równanie ruchu kątowego oraz siłę reakcji normalnej podłoża $N = \lambda$:

$$
\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.
$$

Ponieważ sfera nie może przyciągać cząstki do wewnątrz ($N \ge 0$), oderwanie następuje dokładnie w chwili $N(\theta(t^{\star}), \dot{\theta}(t^{\star})) = 0$, wykrywanej automatycznie przez `solve_ivp(..., events=detachment_event)`.

### B. Pierścień 2D $N$ sprzężonych oscylatorów (`particles.py` oraz `particles_solver.c`)
Dla $N$ punktów materialnych o masach $m_i$ połączonych w zamknięty pierścień sprężynami o stałych $k_i$ i długościach spoczynkowych $l _ {0,i}$ (z radialną sprężyną stabilizującą $k _ {\text{rad}}$ wokół promienia $R_0$):

$$
L = \sum _ {i=0}^{N-1}\frac{1}{2}m_i\left(\dot{x} _ i^2 + \dot{y} _ i^2\right) - \sum _ {i=0}^{N-1}\frac{1}{2}k_i\left(\lVert\mathbf{r} _ {(i+1)\bmod N} - \mathbf{r} _ i\rVert - l _ {0,i}\right)^2 - \sum _ {i=0}^{N-1}\frac{1}{2}k _ {\text{rad}}\left(\lVert\mathbf{r} _ i\rVert - R_0\right)^2.
$$

Jest to bezpośrednie uogólnienie oscylatora 1D z Laboratorium `002` na układ o $2N$ sprzężonych stopniach swobody. Przy stałym kroku czasowym $\Delta t$ skompilowany w C algorytm **Velocity Verlet** (`particles_solver.c`) pozostaje symplektyczny ($M^T J M = J$ w $4N$-wymiarowej przestrzeni fazowej), utrzymując oscylacje energii całkowitej ograniczone na poziomie $\mathcal{O}(\Delta t^2)$ bez systematycznego dryfu, a jednocześnie działa o rzędy wielkości szybciej niż adaptacyjny prototyp ODE w Pythonie.

---

## 5. Zadania do wykonania (2 zadania)

Oba zadania łączą wprost narzędzia numeryczne z **Laboratorium `001`** (`SymPy` + `sp.lambdify` + portrety fazowe w `Matplotlib`) oraz **Laboratorium `002`** (prototypowanie `scipy.integrate.solve_ivp` + przyspieszenie w skompilowanej bibliotece C przez `ctypes` i badanie zbieżności $\mathcal{O}(\Delta t^2)$ algorytmu Verleta). Utwórz nowy skrypt (np. `moje_lab003.py` w katalogu `003/`), aby rozwiązać poniższe **2 zadania**.

### Zadanie 1: Oderwanie cząstki od sfery w przestrzeni fazowej (kontury `SymPy`/`lambdify` + trajektorie `solve_ivp`)

Załóż, że cząstce na szczycie sfery ($\theta(0) = 0$) nadano początkową poziomą prędkość $v_0 = R\dot{\theta}(0) \ge 0$ (przyjmij $m = 1.0\text{ kg}, R = 1.0\text{ m}, g = 9.81\text{ m/s}^2$, skąd $v _ {\text{crit}} = \sqrt{gR} \approx 3.1321\text{ m/s}$).

**Szczegółowa instrukcja krok po kroku:**
1. **Wyprowadzenie symboliczne i `lambdify` (Laboratorium `001`):**
   * Zdefiniuj symbole `m, g, R, v0, theta, theta_dot = sp.symbols("m g R v0 theta theta_dot", positive=True)`.
   * Zapisz energię mechaniczną ruchu z więzem oraz siłę reakcji normalnej:
     * `H_expr = sp.Rational(1, 2)*m*R**2*theta_dot**2 + m*g*R*sp.cos(theta)`
     * `N_expr = m*g*sp.cos(theta) - m*R*theta_dot**2`
   * Wyznacz `theta_dot**2` z równania zachowania energii `sp.Eq(sp.Rational(1, 2)*m*v0**2 + m*g*R, H_expr)`, podstaw do warunku oderwania `sp.Eq(N_expr, 0)` i rozwiąż względem `sp.cos(theta)`, dowodząc:

     $$
     \cos\theta^{\star}(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}.
     $$

   * Podstaw wartości liczbowe $m = 1, g = 9.81, R = 1$ i utwórz zwektoryzowane funkcje NumPy `H_fn` oraz `N_fn` przez `sp.lambdify((theta, theta_dot), ..., "numpy")`.
2. **Trajektorie numeryczne (`SciPy` `solve_ivp` z Laboratorium `002`):**
   * Zaimportuj `simulate_particle_on_sphere` z pliku `constrained_particle.py`.
   * Uruchom `res = simulate_particle_on_sphere(v0=eta * np.sqrt(g_val * R_val), verbose=False)` dla czterech bezwymiarowych prędkości początkowych $\eta = v_0 / \sqrt{gR} \in \lbrace 0.0, 0.4, 0.7, 0.9\rbrace$.
   * Odtwórz prędkość kątową wzdłuż zsuwania bezpośrednio ze wzoru $N = mg\cos\theta - mR\dot{\theta}^2$:
     `dth_c = np.sqrt(np.maximum(0.0, (g_val * np.cos(res["th_c"]) - res["N_c"] / m_val) / R_val))`
   * Porównaj każdy numeryczny kąt oderwania `np.degrees(res["th_detach"])` z krzywą analityczną $\arccos\big((2 + \eta^2)/3\big)$ i wypisz znormalizowany zasięg upadku `res["x_hit"] / R_val`.
3. **Wizualizacja (`Matplotlib`):**
   * Sporządź dwupanelowy wykres (`problem1_sphere_phase_space.png`):
     * **Panel lewy (Portret fazowy $(\theta, \dot{\theta})$):** Wyznacz wartości `H_fn` i `N_fn` na siatce `np.meshgrid` w **radianach** (`TH, DTH = np.meshgrid(np.linspace(0.0, np.pi/2, 200), np.linspace(0.0, 4.0, 200))`) i rysuj względem `np.degrees(TH)`. Narysuj przerywane izolinie stałej energii $H(\theta, \dot{\theta}) = E(v_0)$ dla czterech wartości $\eta$, czerwoną krzywą graniczną $N(\theta, \dot{\theta}) = 0$ (z wycieniowanym obszarem niedostępnym $N < 0$) oraz nałóż krzywe `(np.degrees(res["th_c"]), dth_c)`, sprawdzając, że każda trajektoria z `solve_ivp` zatrzymuje się dokładnie na krzywej $N = 0$.
     * **Panel prawy (Przestrzeń rzeczywista $(x/R, y/R)$):** Narysuj obrys sfery oraz nałóż wszystkie cztery trajektorie zsuwania (`res["x_c"], res["y_c"]`) przechodzące płynnie w paraboliczny lot swobodny (`res["x_free"], res["y_free"]`) aż do podłoża $y = -R$.
4. **Kontrola poprawności wyników:** Oczekiwane punkty kontrolne $(\eta \to \theta^{\star},\quad x _ {\text{hit}}/R)$: `0.0` $\to$ `48.19 deg, 1.462`; `0.4` $\to$ `43.95 deg, 1.523`; `0.7` $\to$ `33.90 deg, 1.670`; `0.9` $\to$ `20.50 deg, 1.853` (większe pchnięcie powoduje *wcześniejsze* oderwanie, ale *większy* zasięg lotu).

---

### Zadanie 2: Pierścień $N$ cząstek — prototyp `SymPy` + `SciPy` kontra symplektyczny Verlet w C

Połącz cały potok obliczeniowy `001` $\to$ `002` dla jednorodnego pierścienia 2D złożonego z $N = 8$ sprzężonych oscylatorów ($R_0 = 2.0$, $k _ {\text{bond}} = 12.0$, $k _ {\text{rad}} = 4.0$, $m_i = 1.0$, $l_0 = 2R_0\sin(\pi / N)$, $t _ {\text{end}} = 20.0\text{ s}$).

**Szczegółowa instrukcja krok po kroku:**
1. **Konfiguracja i początkowe wychylenie (zwykłe tablice `NumPy`, bez struktur `Vector2D`):**
   * Zaimportuj `derive_2d_spring_force_sympy`, `load_particles_library` oraz `simulate_ring_c` z pliku `particles.py`.
   * Umieść $N = 8$ cząstek w spoczynku na okręgu równowagi, wychylając cząstkę `0` radialnie na zewnątrz o `15%`, oraz zdefiniuj wspólną siatkę czasową `t_eval`:
     ```python
     N, R0, k_bond, k_rad, t_end = 8, 2.0, 12.0, 4.0, 20.0
     l0 = 2.0 * R0 * np.sin(np.pi / N)
     masses = np.ones(N, dtype=np.float64)
     angles = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
     r_init = np.full(N, R0); r_init[0] = 1.15 * R0
     pos0 = np.column_stack([r_init * np.cos(angles), r_init * np.sin(angles)])
     t_eval = np.linspace(0.0, t_end, 4001)  # odpowiada dt = 0.005, n_steps = 4000
     ```
2. **Etap 1 — prototyp `SymPy` `lambdify` + `SciPy` `solve_ivp` (Laboratoria `001` + `002`):**
   * Wywołaj `spring_force_fn = derive_2d_spring_force_sympy()`, otrzymując wyprowadzoną w `SymPy` funkcję siły sprężystej pary cząstek `(Fx_i, Fy_i)`.
   * Zapisz zwięzłą, zwektoryzowaną prawą stronę równań ruchu dla wektora stanu `state = [x_0..x_{N-1}, y_0..y_{N-1}, vx_0..vx_{N-1}, vy_0..vy_{N-1}]` z użyciem `np.roll` (zauważ, że zakotwiczenie drugiego końca sprężyny w początku układu `(0.0, 0.0)` o długości spoczynkowej `R0` bezpośrednio odtwarza siłę radialną $-\partial V _ {\text{rad}}/\partial\mathbf{r} _ i$ za pomocą tej samej funkcji `spring_force_fn`):
     ```python
     def ring_rhs(t, state):
         x, y, vx, vy = state.reshape(4, N)
         fx_b, fy_b = spring_force_fn(x, y, np.roll(x, -1), np.roll(y, -1), k_bond, l0)
         fx_r, fy_r = spring_force_fn(x, y, 0.0, 0.0, k_rad, R0)
         ax = (fx_b - np.roll(fx_b, 1) + fx_r) / masses
         ay = (fy_b - np.roll(fy_b, 1) + fy_r) / masses
         return np.concatenate([vx, vy, ax, ay])
     ```
   * Utwórz stan początkowy `y0 = np.concatenate([pos0[:, 0], pos0[:, 1], np.zeros(2 * N)])`, scałkuj równania metodą `solve_ivp(ring_rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval, rtol=1e-9, atol=1e-11)` i zmierz czas wykonania przez `time.perf_counter()`.
3. **Etap 2 — walidacja skompilowanego kodu C i pomiar przyspieszenia (Laboratorium `002`):**
   * Wywołaj `lib = load_particles_library()` oraz `t_c, x_c, y_c, T_c, V_c = simulate_ring_c(lib, pos0, dt=0.005, n_steps=4000, masses=masses, k_bond=k_bond, k_rad=k_rad, R0=R0)`, mierząc czas wykonania funkcji C przez `time.perf_counter()`.
   * Oblicz maksymalną różnicę położeń 2D $\max _ {t, i} \lVert\mathbf{r} _ {i,\text{C}}(t) - \mathbf{r} _ {i,\text{SciPy}}(t)\rVert$ i wypisz współczynnik przyspieszenia (`t_scipy / t_c`).
4. **Skalowanie błędu energii $\mathcal{O}(\Delta t^2)$ symplektycznego Verleta (uogólnienie Zadania 1 z Lab. `002` na $16$ stopni swobody):**
   * W pętli po czterech stałych krokach `dt_vals = [0.02, 0.01, 0.005, 0.002]` z `n_steps = int(round(t_end / dt))` wywołaj `simulate_ring_c(...)` i zapisz względny błąd energii $\max _ t |E(t) - E(0)| / E(0)$ dla $E = T + V$.
   * Dopasuj nachylenie w skali log-log za pomocą `np.polyfit(np.log10(dt_vals), np.log10(rel_errs), 1)[0]`.
5. **Wizualizacja (`Matplotlib`) i kontrola poprawności:**
   * Sporządź dwupanelowy wykres (`problem2_ring_scipy_vs_c.png`):
     * **Panel lewy:** Wychylenie radialne cząstki zerowej $\delta r_0(t) = \sqrt{x_0(t)^2 + y_0(t)^2} - R_0$ porównujące `SciPy DOP853` (linia ciągła) ze skompilowanym C `simulate_ring_c` (linia przerywana), z adnotacją o $\max |\Delta \mathbf{r}|$ i uzyskanym przyspieszeniu.
     * **Panel prawy:** Wykres log-log $\max |\Delta E| / E_0$ w funkcji $\Delta t$ wraz z linią odniesienia $\propto \Delta t^2$.
   * **Kontrola poprawności wyników:** Dla `dt = 0.005` uzyskasz $\max |\mathbf{r} _ {\text{C}} - \mathbf{r} _ {\text{SciPy}}| \approx 1.2 \times 10^{-4}$ oraz przyspieszenie kodu C rzędu **100x–600x** względem `SciPy DOP853`; błędy energii Verleta maleją od $\approx 1.5 \times 10^{-3}$ (`dt = 0.02`) przez $\approx 9.2 \times 10^{-5}$ (`dt = 0.005`) do $\approx 1.5 \times 10^{-5}$ (`dt = 0.002`), dając nachylenie log-log **$\approx 2.00$**.
