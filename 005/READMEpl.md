# Laboratorium 005 — Cząstka naładowana w skrzyżowanych polach E i B (Część II): Relatywistyczny algorytm Borisa w C, załamanie uwięzienia i dryf gradientowy $\nabla B$ (`gcc` + `ctypes`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i motywacja przemysłowa

Na Spotkaniu 004 wykazaliśmy symbolicznie (`SymPy`) i numerycznie (`SciPy`), jak skrzyżowane pola elektromagnetyczne ($\mathbf{E} \perp \mathbf{B}$) dzielą dynamikę na uwięziony magnetycznie dryf $\mathbf{E}\times\mathbf{B}$ ($E < cB$) oraz nieograniczone przyspieszanie elektryczne ($E > cB$, **Wykład 009, Slajd 10**).

W rzeczywistych zastosowaniach przemysłowych trzeba całkować miliony kroków czasowych dla całych wiązek cząstek oraz niejednorodnych przestrzennie pól magnetycznych:
* **Napędy kosmiczne i fuzja termojądrowa (kody Particle-in-Cell):** Przemysłowe symulatory plazmy (`WarpX`, `OSIRIS`, cyfrowe bliźniaki silników Halla) nie używają zwykłej metody RK4 do długoczasowego ruchu w polu magnetycznym, ponieważ niesymplektyczne RK4 sztucznie tłumi promień cyklotronowy. Zamiast tego standardem przemysłowym jest skompilowany w C/C++ **relatywistyczny algorytm Borisa** (1970), który zachowuje objętość fazową (twierdzenie Liouville'a, **Wykład 003 Slajd 15**). Algorytm Borisa *nie* jest symplektyczny, więc ograniczony błąd energii nie jest gwarantowany w dowolnych polach; w polach z tych zajęć (jednorodne $\mathbf{E}$, $B_z(y)$) błąd energii nie dryfuje, a dla $\mathbf{E} = 0$ znika z dokładnością do błędów zaokrągleń.
* **Izolacja magnetyczna wysokich napięć i magnetrony:** Projektowanie odległości anoda–katoda w magnetronach wymaga dokładnego wyznaczenia maksymalnego zasięgu cykloidy $y_{\max}(E/cB)$ przed zwarciem komory wyładowczej.
* **Rozdzielanie ładunków ($\mathbf{E}\times\mathbf{B}$ kontra dryf gradientowy $\nabla B$):** Wyjaśnienie, dlaczego jednorodny dryf $\mathbf{E}\times\mathbf{B}$ przesuwa elektrony i jony dodatnie w tę samą stronę, podczas gdy gradient pola magnetycznego $\nabla B$ rozdziela ładunki $+q$ i $-q$ w przeciwnych kierunkach, stanowi podstawę fizyki pasów radiacyjnych Van Allena (ochrona elektroniki satelitarnej) oraz zakrzywionych torów magnetronowych.

Na **Spotkaniu 005** (`005/`) przetestujesz skompilowaną bibliotekę C z algorytmem Borisa (**60x–140x szybszą** od `SciPy`) i rozwiążesz **2 konkretne zadania**.

---

## 2. Pliki w katalogu `005/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c) | Skompilowana biblioteka współdzielona C zawierająca relatywistyczne integratory 3D `integrate_lorentz_rk4`, zachowujący objętość fazową `integrate_lorentz_boris` oraz wielocząstkowy `batch_drift_boris` z obsługą gradientu pola $B_z(y) = B_0(1 + \alpha_{\text{grad}} y)$. |
| [`lorentz_c_benchmark.py`](./lorentz_c_benchmark.py) | Kompiluje `lorentz_pusher.c` przy użyciu `../002/ccompiler.py`, udostępnia wygodną funkcję `simulate_lorentz_c(...)`, porównuje czas wykonania `SciPy` z C (`RK4` i `Boris`) oraz zapisuje wykres `lorentz_boris_benchmark.png`. |

---

## 3. Pierwsze uruchomienie i ściągawka z wywołania biblioteki C

### Krok 1 — Uruchom skrypt porównawczy
```bash
cd 005
python3 lorentz_c_benchmark.py --no-show
```
Oczekiwany wynik kontrolny w konsoli:
* Czysta kompilacja `liblorentz_pusher.so` flagami `gcc -O3 -Wall -Wextra -pedantic -shared -fPIC -lm`,
* `Compiled C Relativistic Boris` działa **60x–140x szybciej** niż `SciPy solve_ivp (DOP853)` przy zgodności toru `< 1e-4`,
* Zapisanie trzypanelowego wykresu `lorentz_boris_benchmark.png` (trajektoria śrubowa 3D, zachowanie energii Borisa kontra dryf RK4 dla dużego kroku $\Delta t = 0.25$ oraz uniwersalny dryf 24 cząstek).

### Krok 2 — Wywołanie skompilowanego solvera C jedną funkcją
Plik [`lorentz_c_benchmark.py`](./lorentz_c_benchmark.py) udostępnia gotową funkcję `simulate_lorentz_c(...)`, która sama przelicza prędkość początkową `v0` ($|\mathbf{v}_0| < c$) na pęd relatywistyczny $\mathbf{p}_0 = \gamma_0 m\mathbf{v}_0$ i alokuje ciągłe tablice `float64` dla `ctypes`:
```python
from lorentz_c_benchmark import load_lorentz_c_library, simulate_lorentz_c

lib = load_lorentz_c_library()
res = simulate_lorentz_c(
    lib,
    r0=[0.0, 0.0, 0.0],
    v0=[0.0, 0.4, 0.0],          # prędkość 3D (musi spełniać |v0| < c)
    E_vec=[0.0, 0.25, 0.0],
    B_vec=[0.0, 0.0, 1.0],
    dt=0.01,
    n_steps=20000,
    q=1.0, m=1.0, c=1.0,
    grad_B=0.0,                  # B_z(y) = B0 * (1 + grad_B * y)
    method="boris",              # "boris" (zachowuje objętość fazową) lub "rk4"
)
# Zwracany słownik zawiera: res["t"], res["r"] (kształt N+1 x 3), res["v"], res["p"], res["gamma"]
```

---

## 4. Jak relatywistyczny algorytm Borisa zachowuje objętość fazową

W pliku [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c) funkcja `integrate_lorentz_boris` wykonuje symetryczny w czasie rozkład Stranga $(\mathbf{r}^n, \mathbf{p}^n) \to (\mathbf{r}^{n+1}, \mathbf{p}^{n+1})$:
1. **Półkrok położenia:** $\mathbf{r}^{n+1/2} = \mathbf{r}^n + \frac{\Delta t}{2}\frac{\mathbf{p}^n}{m\gamma(\mathbf{p}^n)}$.
2. **Półkrok impulsu elektrycznego:** $\mathbf{p}^- = \mathbf{p}^n + \frac{q\Delta t}{2}\mathbf{E}$.
3. **Obrót magnetyczny zachowujący $|\mathbf{p}|$ w polu $\mathbf{B}(\mathbf{r}^{n+1/2})$:** Dla $\gamma^- = \sqrt{1 + |\mathbf{p}^-|^2/(mc)^2}$ oraz $\mathbf{t} = \frac{q\Delta t}{2m\gamma^-}\mathbf{B}$, $\mathbf{s} = \frac{2\mathbf{t}}{1 + |\mathbf{t}|^2}$:
   $$\mathbf{p}' = \mathbf{p}^- + \mathbf{p}^- \times \mathbf{t}, \qquad \mathbf{p}^+ = \mathbf{p}^- + \mathbf{p}' \times \mathbf{s}.$$
   Transformacja Cayleya jest **ścisłym obrotem ortogonalnym w 3D**, więc $|\mathbf{p}^+| = |\mathbf{p}^-|$ zachodzi z dokładnością maszynową dla dowolnego $\Delta t$, eliminując numeryczne tłumienie promienia Larmora! Kąt obrotu wynosi jednak $2\arctan|\mathbf{t}|$ zamiast dokładnego kąta obrotu cyklotronowego $\Omega\Delta t = 2|\mathbf{t}|$, więc faza ruchu cyklotronowego nieznacznie się opóźnia (błąd $\propto \Delta t^3$ na krok).
4. **Drugi półkrok elektryczny i półkrok położenia:** $\mathbf{p}^{n+1} = \mathbf{p}^+ + \frac{q\Delta t}{2}\mathbf{E}$ oraz $\mathbf{r}^{n+1} = \mathbf{r}^{n+1/2} + \frac{\Delta t}{2}\frac{\mathbf{p}^{n+1}}{m\gamma(\mathbf{p}^{n+1})}$.

---

## 5. Zadania do wykonania (2 zadania)

Pracujemy w jednostkach bezwymiarowych $m = 1, c = 1, B_0 = 1$. Utwórz skrypt `moje_lab005.py` w katalogu `005/`, aby rozwiązać poniższe **2 zadania**.

### Zadanie 1: Załamanie uwięzienia magnetycznego wokół progu krytycznego $E_y / (cB_z) = 1$

W magnetronie lub diodzie z izolacją magnetyczną o szczelinie anoda–katoda równej $d$ elektrony emitowane ze spoczynku z katody ($y = 0$) nie dolatują do anody ($y = d$) tylko wtedy, gdy maksymalna wysokość cykloidy $y_{\max}$ jest mniejsza od $d$.

**Szczegółowa instrukcja krok po kroku:**
1. **Krótkie wyprowadzenie w `SymPy`:**
   * Z Zadania 2 na Spotkaniu 004 wiemy, że dla $\eta = E_y / (cB_z) < 1$ przejście do układu $S'$ ($\beta = \eta$, $\gamma_B = 1/\sqrt{1-\eta^2}$) zamienia cykloidę startującą ze spoczynku w okrąg o promieniu $R' = \frac{\gamma_B^2 m c \eta}{|q| B_z}$, a współrzędna poprzeczna $y' = y$ jest niezmiennicza względem pchnięcia wzdłuż $x$.
   * Uprość w 3 linijkach `SymPy` wyrażenie $y_{\max}(\eta) = 2R'$ i wypisz ścisły wzór analityczny:
     $$y_{\max}(\eta) = \frac{2mc}{|q|B_z}\frac{\eta}{1 - \eta^2} \qquad (\eta < 1),$$
     który rozbiega się przy $\eta \to 1^-$!
2. **Szybki skan parametru w skompilowanej bibliotece C:**
   * Zaimportuj `load_lorentz_c_library` oraz `simulate_lorentz_c` z pliku `lorentz_c_benchmark.py`.
   * Przeskanuj 28 wartości stosunku pól `eta_vals = np.linspace(0.08, 1.35, 28)` ze startem ze spoczynku (`r0 = [0, 0, 0]`, `v0 = [0, 0, 0]`), `E_vec = [0, eta, 0]`, `B_vec = [0, 0, 1.0]`, `dt = 0.02`, `n_steps = 12000` ($t_{\max} = 240$ — cały skan 28 trajektorii w C wykona się w `< 40 ms`!).
   * Dla każdego `eta` zapisz:
     * Średnią prędkość dryfu `avg_vx = res["r"][-1, 0] / res["t"][-1]`,
     * Maksymalny zasięg poprzeczny `y_max = np.max(res["r"][:, 1])`.
3. **Wizualizacja (`Matplotlib`):** Sporządź dwupanelowy wykres (`problem1_confinement_breakdown.png`) z pionową linią przerywaną na progu $\eta = 1.0$:
   * **Panel lewy:** Numeryczna średnia prędkość $\langle v_x \rangle / c$ w funkcji $\eta$ na tle liniowego prawa dryfu $\langle v_x \rangle / c = \eta$ dla $\eta < 1$ (zwróć uwagę na załamanie wzrostu dla $\eta > 1$, gdzie $v_y \to c$ ogranicza składową $v_x$ z uwagi na $v_x^2 + v_y^2 < c^2$!).
   * **Panel prawy:** Wykres `plt.semilogy` zmierzonego $y_{\max}(\eta)$ na tle krzywej analitycznej $2\eta / (1 - \eta^2)$ dla $\eta < 0.98$.
4. **Kontrola poprawności wyników:** Dla $\eta = 0.6$ numeryczne $y_{\max}$ powinno zgadzać się z wartością `2 * 0.6 / (1 - 0.36) = 1.8750` z dokładnością lepszą niż `1e-3`!

---

### Zadanie 2: Niezależny od znaku ładunku dryf $\mathbf{E}\times\mathbf{B}$ kontra rozdzielający ładunki dryf gradientowy $\nabla B$

Porównaj zachowanie **cząstki dodatniej** (`q = +1.0, m = 1.0`) oraz **ujemnej** (`q = -1.0, m = 1.0`) w jednorodnym polu elektrycznym ze skrzyżowanym polem magnetycznym oraz w niejednorodnym przestrzennie polu magnetycznym $B_z(y) = B_0(1 + \alpha_{\text{grad}} y)$.

**Szczegółowa instrukcja krok po kroku:**
1. Przyjmij wspólny warunek początkowy w początku układu `r0 = [0.0, 0.0, 0.0]` z prędkością skierowaną wzdłuż osi $+\hat{\mathbf{y}}$: `v0 = [0.0, 0.40, 0.0]`, `dt = 0.01`, `n_steps = 20000` ($t_{\max} = 200.0$), `B_vec = [0.0, 0.0, 1.0]`.
2. **Przypadek A — Czysty dryf $\mathbf{E}\times\mathbf{B}$ (`E_vec = [0.0, 0.20, 0.0], grad_B = 0.0`):**
   * Wywołaj `simulate_lorentz_c(..., q=+1.0, ...)` oraz `simulate_lorentz_c(..., q=-1.0, ...)`.
   * Wypisz `avg_vx = res["r"][-1, 0] / res["t"][-1]` dla obu znaków ładunku.
   * **Kontrola poprawności wyników:** Zarówno $+q$, jak i $-q$ dryfują **w tę samą stronę $+x$** z prędkością $\langle v_x \rangle \approx +0.200$ (przeciwny kierunek wirowania, ten sam ruch centrum wiodącego $\implies$ zerowy wypadkowy prąd dryfu w plazmie obojętnej!).
3. **Przypadek B — Czysty dryf gradientowy $\nabla B$ (`E_vec = [0.0, 0.0, 0.0], grad_B = 0.15`):**
   * Wywołaj `simulate_lorentz_c(..., q=+1.0, E_vec=[0,0,0], grad_B=0.15)` oraz `simulate_lorentz_c(..., q=-1.0, E_vec=[0,0,0], grad_B=0.15)`.
   * Wypisz `avg_vx` dla obu ładunków i porównaj wartość bezwzględną ze wzorem przybliżenia centrum wiodącego:
     $$|v_{\nabla B}| \approx \frac{1}{2}\gamma_0 v_\perp R_L \frac{|\nabla B|}{B_0} = \frac{\gamma_0 m v_\perp^2 \alpha_{\text{grad}}}{2|q|B_0},$$
     gdzie dla $v_\perp = 0.40$, $\gamma_0 = 1/\sqrt{1 - 0.40^2} \approx 1.0911$ otrzymujemy $|v_{\nabla B}| \approx 0.0131$.
   * **Kontrola poprawności wyników:** Ładunki $+q$ oraz $-q$ dryfują z **jednakową szybkością w przeciwnych kierunkach** ($x_+(t) = -x_-(t)$, przy czym $\langle v_{x,+} \rangle \approx -0.013$ oraz $\langle v_{x,-} \rangle \approx +0.013$), powodując separację ładunków i przepływ prądu!
4. **Wizualizacja (`Matplotlib`):** Sporządź dwupanelowy wykres (`problem2_ExB_vs_gradB_drift.png`):
   * **Panel lewy:** Tory $(x(t), y(t))$ dla `t <= 45` dla $+q$ (niebieski) i $-q$ (czerwony) w Przypadku A (czysty dryf $\mathbf{E}\times\mathbf{B}$ — wspólny dryf w stronę $+x$).
   * **Panel prawy:** Tory $(x(t), y(t))$ dla `t <= 200` dla $+q$ (niebieski) i $-q$ (czerwony) w Przypadku B (czysty dryf $\nabla B$ — rozdzielenie wiązek w kierunkach $-x$ oraz $+x$).
