# Laboratorium 002 — Całkowanie numeryczne (`SciPy`) oraz przyspieszanie obliczeń za pomocą skompilowanych bibliotek C (`gcc` + `ctypes`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć

Na pierwszym spotkaniu wyprowadzaliśmy równania ruchu symbolicznie w bibliotece `SymPy`. Większość nieliniowych układów fizyki teoretycznej (takich jak płaskie wahadło podwójne z **Wykładu 001, Przykład 3** czy chaotyczne układy hamiltonowskie z **Wykładu 003, Slajd 16**) nie posiada rozwiązań analitycznych w postaci zamkniętej i wymaga całkowania numerycznego.

Podczas tych 2-godzinnych zajęć poznasz przejrzysty **dwupoziomowy warsztat numeryczny** i rozwiążesz **2 samodzielne zadania**:

1. **Szybkie prototypowanie w `SciPy` (`scipy.integrate.solve_ivp`)**:
   * Zamiana symbolicznych wyrażeń z `SymPy` na funkcję prawej strony `f(t, y)` przy użyciu `sympy.lambdify`,
   * Całkowanie zagadnień początkowych adaptacyjnymi metodami Rungego–Kutty (`RK45`, `DOP853`).
2. **Przyspieszanie obliczeń za pomocą skompilowanych bibliotek współdzielonych C (`gcc` + `ctypes`)**:
   * Automatyczna kompilacja [`solver/solver.c`](./solver/solver.c) do biblioteki współdzielonej `libsolver.so` (`gcc -O3 -shared -fPIC -lm`) przy starcie skryptu,
   * Bezpośrednie przekazywanie ciągłych tablic `NumPy` (`float64`) do wskaźników w języku C przez `ctypes` (`np.ctypeslib.ndpointer`), dające **50x–150x przyspieszenie** względem czystego Pythona/`SciPy`.

> **Znaczenie praktyczne i przemysłowe:** Dokładnie taka architektura (`warstwa sterująca w Pythonie + skompilowane jądro numeryczne w C/C++`) napędza współczesne oprogramowanie naukowe i inżynierskie (`NumPy`, `SciPy`, silniki fizyczne robotyki `MuJoCo` / `Pinocchio` oraz symulatory mechaniki orbitalnej).

---

## 2. Pliki w katalogu `002/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`solver/solver.c`](./solver/solver.c) | Biblioteka C implementująca: (1) integratory oscylatora 1D (`integrate_euler_1d`, `integrate_verlet_1d`, `integrate_rk4_1d`) oraz (2) solvery RK4 trajektorii i przekrojów Poincarégo dla płaskiego wahadła podwójnego. |
| [`ccompiler.py`](./ccompiler.py) | Klasa `CSharedLibraryCompiler` uruchamiająca `gcc -O3 -Wall -Wextra -pedantic -shared -fPIC -lm` z poziomu Pythona i zwracająca pełną ścieżkę do `libsolver.so`. |
| [`lagrangian_to_c.py`](./lagrangian_to_c.py) | Klasa `LagrangianToC`: zamienia symboliczny lagranżjan `SymPy` $L(\mathbf{q}, \dot{\mathbf{q}})$ na funkcję dla `SciPy` oraz bezalokacyjny kod źródłowy RK4 w języku C (`ccode`). |
| [`oscillator_integrators.py`](./oscillator_integrators.py) | Kompiluje `solver/solver.c`, udostępnia funkcje pomocnicze `simulate_1d_oscillator_c(...)` i `total_energy_1d(...)` oraz porównuje metody: jawny Euler, Velocity Verlet, RK4 w C i `solve_ivp`. |
| [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) | Porównuje czas wykonania `SciPy` ze skompilowaną biblioteką C (`simulate_double_pendulum_c(...)`) oraz rysuje regularne i chaotyczne **przekroje Poincarégo** (Wykład 003, Slajd 16). |

---

## 3. Instrukcja krok po kroku i ściągawka z `ctypes`

### Krok 1 — Uruchom trzy gotowe skrypty demonstracyjne
Otwórz terminal, przejdź do katalogu `002/` i uruchom kolejno skrypty, aby upewnić się, że kompilator `gcc` oraz interfejs `ctypes` działają poprawnie:
```bash
cd 002
python3 lagrangian_to_c.py
python3 oscillator_integrators.py --no-show
python3 double_pendulum_benchmark.py --no-show
```
*(Na własnym komputerze możesz pominąć flagę `--no-show`, aby otworzyć interaktywne okna `Matplotlib`; podczas pracy zdalnej przez SSH na serwerze `taurus` zachowaj `--no-show` i obejrzyj wygenerowane pliki `oscillator_stability.png` oraz `double_pendulum_benchmark.png`.)*

### Krok 2 — Jak działają 4 linijki łączące Pythona z językiem C?
Każdy skrypt w tym kursie komunikuje się z biblioteką C według tego samego schematu:
```python
from ctypes import c_double, c_int, cdll
import numpy as np
from ccompiler import CSharedLibraryCompiler

# 1. Kompilacja solver/solver.c -> solver/libsolver.so (gcc -O3 -shared -fPIC -lm)
lib_path = CSharedLibraryCompiler("solver/solver.c").compile()
lib = cdll.LoadLibrary(lib_path)

# 2. Deklaracja dokładnych typów argumentów C (chroni przed błędem naruszenia pamięci!)
f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.integrate_verlet_1d.argtypes = [
    c_double, c_double, c_double, c_double, c_double,
    c_double, c_int, f64_1d, f64_1d
]
lib.integrate_verlet_1d.restype = None

# 3. Alokacja ciągłych buforów wyjściowych float64 o długości (n_steps + 1)
n_steps = 2500
x_out = np.zeros(n_steps + 1, dtype=np.float64)
v_out = np.zeros(n_steps + 1, dtype=np.float64)

# 4. Wykonanie wszystkich 2500 kroków czasowych wewnątrz C jednym wywołaniem
lib.integrate_verlet_1d(1.0, 0.0, 1.0, 1.0, 0.0, 0.04, n_steps, x_out, v_out)
```

### Najczęstsze pułapki w `ctypes` i szybkie rozwiązania

| Objaw / Komunikat błędu | Przyczyna | Dokładne rozwiązanie |
| :--- | :--- | :--- |
| `ctypes.ArgumentError: ... array must have data type float64` | Przekazano zwykłą listę Pythona `[1, 2]` lub tablicę liczb całkowitych `int64`. | Zawsze twórz tablice z `dtype=np.float64` (lub konwertuj przez `np.ascontiguousarray(arr, dtype=np.float64)`). |
| `TypeError: array must have flags ['C_CONTIGUOUS']` | Przekazano nieciągły wycinek tablicy, np. kolumnę `arr[:, 0]` lub `arr[::2]`. | Przed wywołaniem funkcji C użyj `np.ascontiguousarray(wycinek, dtype=np.float64)`. |
| Błąd `Segmentation fault` lub zera na końcu tablicy | Zaalokowano tablicę o długości `n_steps` zamiast `n_steps + 1`. | Kod C zapisuje indeks `0` (stan początkowy) aż do `n_steps` włącznie — zawsze alokuj `n_steps + 1` elementów! |
| Niefizyczne wyniki z generatora `LagrangianToC` | Tablica parametrów `params` przekazana w złej kolejności. | `LagrangianToC` sortuje symbole stałych **alfabetycznie** (np. `[g, l1, l2, m1, m2]`). Sprawdź `gen.constants`! |

---

## 4. Zagadnienia fizyczne i numeryczne

### A. Dlaczego jawna metoda Eulera zawodzi dla układów hamiltonowskich?
Dla jednowymiarowego oscylatora harmonicznego ($\ddot{x} = -\omega_0^2 x$) pojedynczy krok **jawnej metody Eulera** ma postać:
$$\begin{pmatrix} x_{n+1} \\ v_{n+1} \end{pmatrix} = \begin{pmatrix} 1 & \Delta t \\ -\omega_0^2 \Delta t & 1 \end{pmatrix} \begin{pmatrix} x_n \\ v_n \end{pmatrix}.$$
Wyznacznik macierzy przejścia wynosi $1 + (\omega_0 \Delta t)^2 > 1$: pole powierzchni w przestrzeni fazowej rośnie w każdym kroku (łamiąc **twierdzenie Liouville'a**, Wykład 003 Slajd 15), przez co energia rośnie wykładniczo $E_n = E_0[1 + (\omega_0 \Delta t)^2]^n$ dla każdego $\Delta t > 0$.

Z kolei **algorytm Velocity Verlet**:
$$x_{n+1} = x_n + v_n \Delta t + \frac{1}{2}a(x_n)\Delta t^2, \qquad v_{n+1} = v_n + \frac{1}{2}\big[a(x_n) + a(x_{n+1})\big]\Delta t,$$
jest **symplektyczny**: każdy krok jest przekształceniem kanonicznym, więc jego macierz Jacobiego $M$ spełnia $M^{T} J M = J$ ($J$: standardowa macierz symplektyczna). Przy jednym stopniu swobody, jak tutaj, jest to równoważne $\det M = 1$; przy większej liczbie stopni swobody warunek ten jest silniejszy niż zachowanie objętości. Energia oscyluje wokół $E_0$ z ograniczonym błędem $\mathcal{O}(\Delta t^2)$ bez systematycznego dryfu, o ile krok $\Delta t$ jest stały. Z kolei **metoda Rungego–Kutty 4. rzędu (RK4)** zapewnia znacznie wyższą dokładność krokową $\mathcal{O}(\Delta t^4)$.

### B. Płaskie wahadło podwójne i przekroje Poincarégo (Wykład 001 Przykład 3 i Wykład 003 Slajd 16)
Dla dwóch mas $m_1, m_2$ na nieważkich prętach $\ell_1, \ell_2$ o kątach wychylenia $q_1, q_2$ od pionu:
$$L = \frac{1}{2}(m_1 + m_2)\ell_1^2\dot{q}_1^2 + \frac{1}{2}m_2\ell_2^2\dot{q}_2^2 + m_2\ell_1\ell_2\dot{q}_1\dot{q}_2\cos(q_1 - q_2) + (m_1 + m_2)g\ell_1\cos q_1 + m_2 g\ell_2\cos q_2.$$
Rejestracja punktów $(q_2, p_2)$ w chwilach przejścia $q_1 = 0$ z prędkością $\dot{q}_1 > 0$ tworzy **przekrój Poincarégo** (Wykład 003, Slajd 16): gładkie krzywe zamknięte (torusy KAM) dla niskiej energii ($E = -2.5\,mg\ell$) oraz chaotyczną chmurę punktów dla wyższej energii ($E = -1.2\,mg\ell$).

---

## 5. Zadania do wykonania (2 zadania)

Utwórz nowy skrypt (np. `moje_lab002.py` w katalogu `002/`) lub dopisz odpowiednie funkcje na końcu istniejących plików, aby rozwiązać poniższe dwa zadania.

### Zadanie 1: Skalowanie błędu energii metod Velocity Verlet i RK4 dla oscylatora anharmonicznego (Duffinga)

W pliku [`oscillator_integrators.py`](./oscillator_integrators.py) biblioteka `solver/solver.c` obsługuje już anharmoniczny potencjał czwartego stopnia (oscylator Duffinga):
$$V(x) = \frac{1}{2}kx^2 + \frac{1}{4}m\alpha x^4, \qquad a(x) = -\frac{k}{m}x - \alpha x^3.$$

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj funkcje `load_solver_library`, `simulate_1d_oscillator_c` oraz `total_energy_1d` z pliku `oscillator_integrators.py` (lub dopisz funkcję `run_duffing_scaling()` wewnątrz tego pliku).
2. Ustaw stałe parametry fizyczne:
   * `x0 = 1.0`, `v0 = 0.0`, `k = 1.0`, `m = 1.0`, `alpha = 0.5` (zauważ, że energia początkowa wynosi wtedy dokładnie $E_0 = \frac{1}{2}(1)(1)^2 + \frac{1}{4}(1)(0.5)(1)^4 = 0.625$),
   * Całkowity czas symulacji `t_max = 100.0` s.
3. Wykonaj pętlę po 5 krokach czasowych `dt_list = [0.05, 0.025, 0.01, 0.005, 0.002]`. Dla każdego `dt`:
   * Oblicz liczbę kroków `n_steps = int(round(t_max / dt))`.
   * Wywołaj `x_v, v_v = simulate_1d_oscillator_c(lib, "verlet", x0, v0, k, m, alpha, dt, n_steps)` i oblicz maksymalny względny błąd energii na całym przedziale czasu:
     `err_v = np.max(np.abs(total_energy_1d(x_v, v_v, k, m, alpha) - E0)) / E0`.
   * Analogicznie wywołaj `simulate_1d_oscillator_c(lib, "rk4", ...)` i zapisz maksymalny błąd względny `err_r`.
4. Sporządź wykres w skali podwójnie logarytmicznej (`plt.loglog`), umieszczając na nim:
   * Zmierzony błąd `err_verlet` od `dt` (punkty + linia ciągła),
   * Zmierzony błąd `err_rk4` od `dt` (punkty + linia ciągła),
   * Przerywane linie odniesienia `err_verlet[0] * (dt_arr / dt_arr[0])**2` ($\propto \Delta t^2$) oraz `err_rk4[0] * (dt_arr / dt_arr[0])**4` ($\propto \Delta t^4$). Dodaj podpisy osi, siatkę, legendę i zapisz wykres do pliku `problem1_duffing_scaling.png`.
5. **Kontrola poprawności wyników:** Zmniejszenie kroku `dt` dziesięciokrotnie (z `0.05` do `0.005`) zmniejsza błąd energii metody Velocity Verlet niemal dokładnie `100-krotnie` ($10^2$, nachylenie $\approx 2.0$), a błąd energii metody RK4 ponad `10 000-krotnie` ($10^4\text{–}10^5$, nachylenie dla energii $\approx 4.5\text{–}5.0$, ponieważ w zachowawczym oscylatorze 1D wiodący globalny błąd $\mathcal{O}(\Delta t^4)$ metody RK4 dotyczy fazy, natomiast dyssypacja amplitudy pojawia się w rzędzie $\mathcal{O}(\Delta t^5)$). Wypisz w konsoli nachylenia wyznaczone za pomocą `np.polyfit(np.log(dt_list), np.log(errs), 1)[0]`.

---

### Zadanie 2: Wrażliwość na warunki początkowe („efekt motyla”) w wahadle podwójnym

Wykorzystaj skompilowany solver C `simulate_double_pendulum_c(...)` z pliku [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py), aby zbadać, jak szybko rozchodzą się dwie niemal identyczne trajektorie w reżimie regularnym i w reżimie chaotycznym.

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj `load_double_pendulum_c_lib` oraz `simulate_double_pendulum_c` z pliku `double_pendulum_benchmark.py`.
2. Przyjmij `dt = 0.002`, `n_steps = 25000` (czyli bezwymiarowy czas `t_max = 50.0` oraz `t = np.linspace(0.0, 50.0, n_steps + 1)`), `params_arr = np.array([1.0, 1.0, 1.0, 1.0, 1.0])` oraz początkowe zaburzenie kąta pierwszego wahadła `eps = 1e-6` rad.
3. Uruchom **4 symulacje w C** (w skompilowanej bibliotece C zajmie to łącznie `< 5 ms`!):
   * **Przypadek A (ruch regularny o niskiej energii):**
     * `traj_A1 = simulate_double_pendulum_c(lib, [0.25, 0.25, 0.0, 0.0], dt, n_steps, params_arr)`
     * `traj_A2 = simulate_double_pendulum_c(lib, [0.25 + eps, 0.25, 0.0, 0.0], dt, n_steps, params_arr)`
   * **Przypadek B (ruch chaotyczny o wysokiej energii):**
     * `traj_B1 = simulate_double_pendulum_c(lib, [2.0, 2.0, 0.0, 0.0], dt, n_steps, params_arr)`
     * `traj_B2 = simulate_double_pendulum_c(lib, [2.0 + eps, 2.0, 0.0, 0.0], dt, n_steps, params_arr)`
4. Dla obu par oblicz euklidesową odległość kątową w każdej chwili czasu:
   ```python
   delta_q = np.hypot(traj2[:, 0] - traj1[:, 0], traj2[:, 1] - traj1[:, 1])
   ```
5. Utwórz dwupanelowy wykres (`problem2_butterfly_effect.png`):
   * **Panel lewy / górny:** Narysuj przebiegi czasowe $q_1^{(1)}(t)$ oraz $q_1^{(2)}(t)$ dla pary chaotycznej (Przypadek B) w przedziale $t \in [0, 50]$, uwidaczniając moment ($t \approx 34\text{–}42$), w którym dwie makroskopowo nierozróżnialne trajektorie całkowicie się rozchodzą.
   * **Panel prawy / dolny:** Narysuj na wspólnej osi logarytmicznej `plt.semilogy(t, delta_q_A)` oraz `plt.semilogy(t, delta_q_B)`. Dopasuj prostą do `np.log(delta_q_B)` w oknie wzrostu wykładniczego (np. `mask = (t >= 5.0) & (t <= 38.0)`) za pomocą `lam_max, intercept = np.polyfit(t[mask], np.log(delta_q_B[mask]), 1)`, nanieś dopasowaną krzywą `np.exp(intercept + lam_max * t[mask])` i podaj w legendzie wyznaczony maksymalny wykładnik Lapunowa $\lambda_{\max} > 0$.
6. **Kontrola poprawności wyników:** W Przypadku A odległość $\Delta q(t)$ pozostaje na poziomie $10^{-6}\text{–}10^{-5}\text{ rad}$ przez cały przedział $t \in [0, 50]$; w Przypadku B rośnie o ponad 6 rzędów wielkości ($\lambda_{\max} \approx 0.35\text{–}0.45$) aż do nasycenia na skali $\mathcal{O}(1\text{–}10)\text{ rad}$.
