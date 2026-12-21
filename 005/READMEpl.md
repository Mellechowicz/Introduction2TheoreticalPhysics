# Laboratorium 005 — Cząstka relatywistyczna w polach elektromagnetycznych II: Kowariantny algorytm czasu własnego $\tau$ i algorytm Borisa w C (`gcc` + `ctypes`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i motywacja obliczeniowa

Na Spotkaniu `004` transformowaliśmy pola i linie świata w `SciPy` w **czasie współrzędnościowym $t$**, przez co każdy obserwator $S'$ otrzymywał inną, nierównomierną siatkę chwil $t' _ k = \gamma(t_k - \boldsymbol{\beta}\cdot\mathbf{r} _ k/c)$.

Na **Spotkaniu `005`** kompilujemy szybką bibliotekę współdzieloną w języku C (`solver/lorentz_pusher.c` $\to$ `liblorentz_pusher.so`, **50x–500x szybszą** od `SciPy`), rozwiązującą dwa kluczowe problemy numerycznej elektrodynamiki relatywistycznej:
1. **Jawnie kowariantne całkowanie w czasie własnym ($d/d\tau$):** Rozwiązywanie równań $dx^\mu/d\tau = u^\mu$ oraz $du^\mu/d\tau = \frac{q}{m} F^\mu{} _ \alpha u^\alpha$ w niezmienniczym czasie własnym $\tau$ daje **identyczną siatkę $\tau_k$ dla każdego obserwatora** — umożliwiając bezpośrednie porównanie czterowektorów $\Lambda x_S(\tau_k) = x _ {S'}(\tau_k)$ bez interpolacji oraz stabilne całkowanie w reżimie ucieczki hiperbolicznej $E > cB$, gdzie $t(\tau)$ rośnie wykładniczo.
2. **Relatywistyczny algorytm Borisa (1970) zachowujący objętość fazową:** Stosowany w kodach Particle-in-Cell (`WarpX`, `OSIRIS`) dla wiązek ultrarelatywistycznych ($\gamma \gg 1$), algorytm Borisa zachowuje objętość przestrzeni fazowej (twierdzenie Liouville'a, **Wykład 003 Slajd 15**) poprzez dokładny ortogonalny obrót magnetyczny w 3D. Boris *nie jest* symplektyczny, więc ograniczony błąd energii nie jest gwarantowany w dowolnych polach; w polach jednorodnych błąd energii nie dryfuje, a dla $\mathbf{E} = \mathbf{0}$ znika z dokładnością do zaokrągleń numerycznych — całkowicie eliminując sztuczne tłumienie promienia Larmora znane z RK4!

---

## 2. Pliki w katalogu `005/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c) | Skompilowana biblioteka współdzielona C zawierająca integratory czasu współrzędnościowego `integrate_lorentz_rk4` i `integrate_lorentz_boris` (oba śledzące czas własny $\tau$), jawnie kowariantny `integrate_covariant_tau_rk4` (8-składowy stan $(x^\mu, u^\mu)$ w czasie własnym $\tau$) oraz szybkie pchnięcie czterowektorów w C `boost_worldline_4vec_c`. |
| [`relativistic_observers_c.py`](./relativistic_observers_c.py) | Kompiluje `lorentz_pusher.c` przez `../002/ccompiler.py`, udostępnia nakładki `NumPy` `simulate_lorentz_c`, `simulate_covariant_tau_c` i `boost_4vec_trajectory_c`, wykonuje benchmark `SciPy` vs `C` oraz zapisuje `relativistic_c_benchmark.png`. |

---

## 3. Pierwsze uruchomienie i ściągawka z nakładek C

Najpierw uruchom skrypt bazowy w katalogu `005/`:
```bash
cd 005
python3 relativistic_observers_c.py --no-show
```
Oczekiwana kontrola w konsoli:
* `liblorentz_pusher.so` kompiluje się bez ostrzeżeń flagami `gcc -O3 -Wall -Wextra -pedantic -shared -fPIC -lm`,
* `C Boris (8000 steps)` działa **50x–500x szybciej** niż `SciPy DOP853` przy `Max |r_Boris - r_SciPy| ~ 3.5e-5`,
* `4-vector covariance error ~ 3e-12` na wspólnej siatce czasu własnego oraz `Mass-shell |u_mu u^mu - c^2| ~ 2e-13`,
* Powstaje trzypanelowy wykres `relativistic_c_benchmark.png`.

### Ściągawka wywołań na zwykłych tablicach `NumPy`
```python
from relativistic_observers_c import (
    load_lorentz_c_library,
    simulate_lorentz_c,
    simulate_covariant_tau_c,
    boost_4vec_trajectory_c,
)

lib = load_lorentz_c_library()

# 1. Integrator w czasie wspolrzednosciowym ("boris" lub "rk4") -> klucze: t, r, v, p, gamma, tau
res_t = simulate_lorentz_c(lib, r0, v0, E_vec, B_vec, dt=0.01, n_steps=10000, method="boris")

# 2. Jawnie kowariantny RK4 w czasie wlasnym tau -> klucze: tau, state8, x4, u4, t, r, v, gamma, u_norm_sq
res_tau = simulate_covariant_tau_c(lib, r0, v0, E_vec, B_vec, dtau=0.005, n_steps=4000)

# 3. Szybkie pchniecie Lorentza w C dla tablicy (x^mu, u^mu) -> ksztalt (n_steps + 1, 8)
boosted_8 = boost_4vec_trajectory_c(lib, res_tau["state8"], beta_vec)
```

---

## 4. Sformułowanie teoretyczne: Czas własny $\tau$ kontra schemat Borisa

### A. Jawnie kowariantne równanie czterowektorowe w czasie własnym $\tau$
Dla metryki $\eta _ {\mu\nu} = \mathrm{diag}(+1, -1, -1, -1)$ oraz tensora mieszanego $F^\mu{} _ \alpha = F^{\mu\nu}\eta _ {\nu\alpha}$:

$$
\frac{dx^\mu}{d\tau} = u^\mu, \qquad \frac{du^\mu}{d\tau} = \frac{q}{m} F^\mu{} _ \alpha u^\alpha = \frac{q}{m}\begin{pmatrix} \mathbf{E}\cdot\mathbf{u}/c \cr u^0 \mathbf{E}/c + \mathbf{u}\times\mathbf{B} \end{pmatrix}.
$$

Antysymetryczność $F _ {\mu\nu}$ gwarantuje $\frac{d}{d\tau}(u _ \mu u^\mu) = 0$, czyli zachowanie warunku powłoki masy $u _ \mu u^\mu = (u^0)^2 - |\mathbf{u}|^2 = c^2$, a także niezmienniczość modułu czteroprzyspieszenia własnego $\alpha(\tau) = \sqrt{-a _ \mu a^\mu} = \sqrt{|\mathbf{a}|^2 - (a^0)^2}$ (gdzie $a^\mu = du^\mu/d\tau$) względem każdego obserwatora!

### B. Obrót magnetyczny w algorytmie Borisa
W funkcji `integrate_lorentz_boris` każdy krok rozbija się na: pół kroku dryfu $\to$ pół kopnięcia $\mathbf{E}$ $\to$ dokładny ortogonalny obrót 3D ($\mathbf{p}' = \mathbf{p}^- + \mathbf{p}^-\times\mathbf{t}$, $\mathbf{p}^+ = \mathbf{p}^- + \mathbf{p}'\times\mathbf{s}$ dla $\mathbf{t} = \frac{q\Delta t}{2m\gamma^-}\mathbf{B}$, $\mathbf{s} = \frac{2\mathbf{t}}{1+|\mathbf{t}|^2}$) $\to$ pół kopnięcia $\mathbf{E}$ $\to$ pół kroku dryfu. Ponieważ $|\mathbf{p}^+| = |\mathbf{p}^-|$ zachodzi z dokładnością maszynową dla dowolnego $\Delta t$, czysty ruch magnetyczny ($\mathbf{E} = \mathbf{0}$) zachowuje $\gamma$ do błędów zaokrągleń (z kątem obrotu $2\arctan|\mathbf{t}|$ zamiast dokładnego $2|\mathbf{t}|$).

---

## 5. Zadania do wykonania (2 zadania)

Pracuj w jednostkach bezwymiarowych $q = 1.0, m = 1.0, c = 1.0$. Utwórz skrypt `moje_lab005.py` w katalogu `005/`, aby rozwiązać poniższe 2 zadania.

### Zadanie 1: Skan po 9 obserwatorach relatywistycznych na wspólnej siatce czasu własnego $\tau$

Zasymuluj cząstkę startującą ze spoczynku ($\mathbf{r} _ 0 = \mathbf{0}, \mathbf{v} _ 0 = \mathbf{0}$) w skrzyżowanych polach $\mathbf{E} _ S = (0, 0.4, 0)$, $\mathbf{B} _ S = (0, 0, 1.0)$ z punktu widzenia **9 obserwatorów relatywistycznych** poruszających się wzdłuż osi $x$: $\beta_x \in \lbrace -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8\rbrace$.

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj `boost_em_fields`, `boost_velocity` z `../004/field_tensor_and_lorentz_boost.py` (dodając `sys.path.insert(0, "../004")`) oraz `load_lorentz_c_library`, `simulate_covariant_tau_c`, `boost_4vec_trajectory_c` z `relativistic_observers_c.py`.
2. Oblicz dokładny niezmienniczy okres cyklotronowy w czasie własnym $\tau _ {\text{cyc}} = \frac{2\pi}{\sqrt{B_S^2 - E_S^2}} = \frac{2\pi}{\sqrt{0.84}} \approx 6.855517$ i dobierz krok będący jego dokładnym podwielokrotnością (1000 kroków na okres):
   ```python
   E_S, B_S = [0.0, 0.4, 0.0], [0.0, 0.0, 1.0]
   r0, v0 = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
   B_star = np.sqrt(1.0 - 0.4**2)
   tau_cyc = 2.0 * np.pi / B_star
   n_per_orbit = 1000
   dtau = tau_cyc / n_per_orbit
   n_steps = 3 * n_per_orbit
   ```
3. Uruchom raz `res_S = simulate_covariant_tau_c(lib, r0, v0, E_S, B_S, dtau=dtau, n_steps=n_steps)` w układzie $S$.
4. W pętli po `beta_vals = [-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8]` dla każdego `bx`:
   * Przetransformuj pola i prędkość początkową: `E_p, B_p = boost_em_fields(E_S, B_S, [bx, 0, 0])`, `v0_p = boost_velocity(v0, [bx, 0, 0])`.
   * Rozwiąż bezpośrednio w $S'$: `res_p = simulate_covariant_tau_c(lib, r0, v0_p, E_p, B_p, dtau=dtau, n_steps=n_steps)`.
   * Przetransformuj linię świata z $S$ w C: `boosted_8 = boost_4vec_trajectory_c(lib, res_S["state8"], [bx, 0, 0])`.
   * Zapisz: (a) błąd kowariantności czteropołożenia `np.max(np.linalg.norm(boosted_8[:, 0:4] - res_p["x4"], axis=1))`, (b) błąd powłoki masy `np.max(np.abs(res_p["u_norm_sq"] - 1.0))`, (c) współrzędnościowy okres cyklotronowy $T'(\beta_x) = t'(\tau _ {\text{cyc}}) - t'(0)$ (`res_p["t"][n_per_orbit]`) oraz (d) maksymalny czynnik Lorentza $\gamma' _ {\max}(\beta_x) = \max _ \tau \gamma'(\tau)$.
5. Porównaj numeryczne $T'(\beta_x)$ ze ścisłym wzorem na dylatację czasu względem układu dryfu ($\beta_d = 0.4$, $\gamma_d = 1/\sqrt{1-\beta_d^2}$):

   $$
   T' _ {\text{exact}}(\beta_x) = \gamma(\beta_x)\thinspace\gamma_d(1 - \beta_d\beta_x)\thinspace\frac{2\pi}{1 - \beta_d^2}.
   $$

6. **Wizualizacja (`Matplotlib`) i kontrola poprawności:** Sporządź dwupanelowy wykres (`problem1_multi_observer_sweep.png`):
   * **Panel lewy:** Trajektorie $(x', y')$ dla 5 wybranych obserwatorów $\beta_x \in \lbrace -0.4, 0.0, 0.4, 0.6, 0.8\rbrace$, pokazujące jak cykloidy dryfujące w tył przechodzą w idealny okrąg przy $\beta_x = 0.4$, a następnie w cykloidy dryfujące w przód dla $\beta_x > 0.4$.
   * **Panel prawy:** Okres współrzędnościowy $T'(\beta_x)$ (punkty na tle krzywej analitycznej) oraz $\gamma' _ {\max}(\beta_x)$ (druga oś Y lub inset) w funkcji $\beta_x$, uwypuklając globalne minimum w $\beta_x = 0.4$.
   * **Kontrola poprawności wyników:** Dla wszystkich 9 obserwatorów błąd kowariantności `< 1e-11`, a błąd powłoki masy `< 1e-12`; w $\beta_x = 0.4$ osiągasz minimum $T' _ {\min} = 7.4800$ i $\gamma' _ {\max} = 1.0911$, rosnące do $T' = 12.6501$ ($\gamma' _ {\max} = 2.440$) przy $\beta_x = -0.6$ oraz $T' = 9.2495$ ($\gamma' _ {\max} = 1.667$) przy $\beta_x = +0.8$.

---

### Zadanie 2: Reżimy ultrarelatywistyczne — Boris kontra RK4 przy $\gamma_0 = 10$ oraz dylatacja $t(\tau)$ w ucieczce hiperbolicznej ($E > cB$)

Zbadaj w skompilowanym kodzie C dwa ekstremalne reżimy relatywistyczne:

**Część A — Ultrarelatywistyczne uwięzienie magnetyczne ($\gamma_0 = 10$):**
1. Ustaw $\mathbf{E} = (0, 0, 0)$, $\mathbf{B} = (0, 0, 1)$, $\gamma_0 = 10.0$, prędkość początkową `v0_ur = [np.sqrt(1.0 - 1.0/100.0), 0.0, 0.0]` ($|\mathbf{v} _ 0| \approx 0.99499\thinspace c$, promień Larmora $R_L = \gamma_0 v_0 \approx 9.9499$).
2. Scałkuj `n_steps = 20000` kroków z grubym krokiem `dt = 2.5` ($t _ {\text{end}} = 50\thinspace 000$, tj. $\approx 796$ pełnych orbit!) obiema metodami `method="boris"` oraz `method="rk4"` przez `simulate_lorentz_c`.
3. Oblicz względny błąd energii $|\gamma(t) - \gamma_0| / \gamma_0$ dla obu metod i wypisz maksymalny błąd oraz końcową wartość $\gamma$.

**Część B — Ucieczka hiperboliczna ($E > cB$, $\mathbf{E}\cdot\mathbf{B} \neq 0$) dla dwóch obserwatorów:**
1. Ustaw nieortogonalne pola z przewagą pola elektrycznego $\mathbf{E} _ S = (0.0, 0.6, 0.5)$, $\mathbf{B} _ S = (0.0, 0.0, 0.4)$ ($I_1 = -0.45 < 0$, $I_2 = +0.20 \neq 0$) i start ze spoczynku w początku układu.
2. Scałkuj przez `simulate_covariant_tau_c` do $\tau _ {\max} = 8.0$ (`dtau = 0.002, n_steps = 4000`) w układzie $S$ ORAZ w układzie $S'$ poruszającym się wzdłuż osi $z$ z $\boldsymbol{\beta} = (0, 0, 0.8)$ (po wcześniejszej transformacji $\mathbf{E} _ S, \mathbf{B} _ S, \mathbf{v} _ 0$).
3. Zweryfikuj kowariantność czteropołożenia względem `boost_4vec_trajectory_c` oraz oblicz niezmienniczy moduł czteroprzyspieszenia własnego $\alpha(\tau) = \sqrt{|\mathbf{a}|^2 - (a^0)^2}$ w OBU układach, korzystając z $a^0 = \mathbf{u}\cdot\mathbf{E}$, $\mathbf{a} = u^0\mathbf{E} + \mathbf{u}\times\mathbf{B}$ ($q = m = c = 1$).

**Wizualizacja (`Matplotlib`) i kontrola poprawności:**
* Sporządź dwupanelowy wykres (`problem2_ultrarelativistic_boris_and_tau.png`):
  * **Panel lewy (Część A):** Wykres półlogarytmiczny (`semilogy`) $|\gamma(t) - \gamma_0| / \gamma_0$ dla $t \in [0, 50\thinspace 000]$, kontrastujący algorytm Borisa w C (płasko na poziomie zaokrągleń `~1e-15`) z RK4 w C (systematyczna utrata energii do `2.2%`!).
  * **Panel prawy (Część B):** Wykres półlogarytmiczny w funkcji czasu własnego $\tau \in [0, 8]$ zestawiający czas laboratoryjny $t_S(\tau)$, czas obserwatora $t _ {S'}(\tau)$ oraz czynniki Lorentza $\gamma_S(\tau), \gamma _ {S'}(\tau)$ rosnące wykładniczo do setek — wraz z niezmienniczym przyspieszeniem własnym $\alpha(\tau)$ identycznym w $S$ i $S'$!
* **Kontrola poprawności wyników:**
  * **Część A:** Boris w C utrzymuje `max |dgamma|/gamma0 < 1e-13` ($\gamma _ {\text{final}} = 10.0000$), podczas gdy RK4 traci `2.22%` ($\gamma _ {\text{final}} = 9.7777$).
  * **Część B:** Dla $\tau = 8.0$ otrzymujesz $t_S = 259.64$ ($\gamma_S = 188.70$) oraz $t _ {S'} = 197.09$ ($\gamma _ {S'} = 141.40$); błąd kowariantności czteropołożenia `< 1e-11`, a $\max|\alpha_S - \alpha _ {S'}| < 10^{-10}$.
