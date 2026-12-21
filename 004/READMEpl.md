# Laboratorium 004 — Cząstka relatywistyczna w polach elektromagnetycznych I: Tensor pola, pchnięcia Lorentza 3D i równoważność obserwatorów (`SymPy` + `SciPy`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i zgodność z sylabusem

Spotkania `004` i `005` stosują poznany warsztat obliczeniowy (`SymPy` + `SciPy` + skompilowane `C` + `Matplotlib`) do **relatywistycznej cząstki naładowanej w ogólnych jednorodnych polach elektromagnetycznych ($\mathbf{E}, \mathbf{B}$ pod dowolnym kątem) obserwowanych przez wielu ruchomych obserwatorów inercjalnych**, realizując **Wykłady 006 i 009** oraz **Temat laboratoryjny 2 z sylabusa** (*rozwiązywanie równania ruchu cząstki naładowanej w polach zewnętrznych*).

> **Dlaczego transformacje między obserwatorami są kluczowe w fizyce i przemyśle:**
> * **Akceleratory cząstek i źródła synchrotronowe (CERN LHC, XFEL, SOLARIS):** W układzie spoczynkowym wiązki statyczne undulatory magnetyczne transformują się przez $F'^{\mu\nu} = B^\mu{} _ \alpha F^{\alpha\beta} (B^T) _ \beta{}^\nu$ w prawie płaskie fale elektromagnetyczne, upraszczając analizę promieniowania i stabilności wiązki.
> * **Napęd kosmiczny i magnetosfery (silniki Halla, wiatr słoneczny):** Przejście do układu dryfu $\mathbf{E}\times\mathbf{B}$ eliminuje pole $\mathbf{E}'$ (gdy $E < cB$ oraz $\mathbf{E}\cdot\mathbf{B} = 0$), sprowadzając złożoną cykloidę do czystego ruchu po okręgu.
> * **Astrofizyka relatywistyczna (magnetosfery pulsarów i dżety):** Gdy $\mathbf{E}\cdot\mathbf{B} \neq 0$, żaden obserwator nie widzi wyłącznie pola elektrycznego ani wyłącznie magnetycznego — przejście do **układu pól równoległych** ($\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$) rozprzęga krążenie poprzeczne od przyspieszania podłużnego.

Na **Spotkaniu `004`** udowodnisz kowariantność tensora pola symbolicznie w `SymPy`, sprawdzisz równoważność trajektorii dla dowolnych obserwatorów 3D w `SciPy` oraz rozwiążesz **2 samodzielne zadania**. (Na **Spotkaniu `005`** skompilujesz w C algorytmy czasu współrzędnościowego i czasu własnego $\tau$ do szybkich skanów wielu obserwatorów i reżimów ultrarelatywistycznych.)

---

## 2. Pliki w katalogu `004/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`field_tensor_and_lorentz_boost.py`](./field_tensor_and_lorentz_boost.py) | Symboliczne dowody w `SymPy`: $B^T \eta B = \eta$, niezmienniczość $I_1 = c^2 B^2 - E^2$ oraz $I_2 = c\thinspace\mathbf{E}\cdot\mathbf{B}$, warunek układu pól równoległych oraz kowariantne równanie $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$. Udostępnia też funkcje `NumPy`: `lorentz_boost_matrix`, `boost_em_fields`, `field_invariants`, `parallel_frame_boost`, `boost_velocity` i `boost_worldline`. |
| [`relativistic_em_scipy.py`](./relativistic_em_scipy.py) | Integrator `SciPy` `DOP853` `integrate_em_scipy(...)` (ewoluujący $(\mathbf{r}, \mathbf{p}, \tau)$ w dowolnym jednorodnym polu 3D $\mathbf{E}, \mathbf{B}$) oraz funkcja porównująca obserwatorów `compare_in_observer_frame(...)`. |

---

## 3. Pierwsze uruchomienie i kontrola poprawności

Najpierw uruchom oba skrypty bazowe w katalogu `004/`:
```bash
cd 004
python3 field_tensor_and_lorentz_boost.py
python3 relativistic_em_scipy.py --no-show
```

| Skrypt | Oczekiwany wynik kontrolny w konsoli | Zapisany wykres |
| :--- | :--- | :--- |
| `field_tensor_and_lorentz_boost.py` | `Metric check B^T eta B - eta = 0 : True`; `Boost check ... : 0 0`; `Rotation check ... : 0 0` | *(wynik symboliczny)* |
| `relativistic_em_scipy.py` | `Max \|r'_boosted - r'_direct_S'\| ~ 5.6e-10`; `Max \|tau_S - tau_S'\| ~ 2.2e-10` | `relativistic_em_observers.png` |

---

## 4. Sformułowanie teoretyczne (Wykłady 006 i 009)

Przyjmujemy sygnaturę metryki $\eta _ {\mu\nu} = \mathrm{diag}(+1, -1, -1, -1)$, czteropołożenie $x^\mu = (ct, \mathbf{r})$ oraz czteroprędkość $u^\mu = dx^\mu/d\tau = (\gamma c, \gamma\mathbf{v})$:

### A. Ogólne pchnięcie Lorentza 3D i tensor pola elektromagnetycznego
Obserwator $S'$ poruszający się z dowolną prędkością $\mathbf{V} = \boldsymbol{\beta} c$ ($\beta = \lVert\boldsymbol{\beta}\rVert < 1$, $\gamma = (1-\beta^2)^{-1/2}$) względem układu laboratoryjnego $S$ transformuje czterowektory przez $x'^\mu = B^\mu{} _ \nu(\boldsymbol{\beta})\thinspace x^\nu$, a kontrawariantny tensor pola $F^{\mu\nu}$ (*Wykład 009, Slajd 8*) przez $F'^{\mu\nu} = B^\mu{} _ \alpha F^{\alpha\beta} (B^T) _ \beta{}^\nu$:

$$
\mathbf{E}' _ \parallel = \mathbf{E} _ \parallel, \quad \mathbf{E}' _ \perp = \gamma(\mathbf{E} _ \perp + \boldsymbol{\beta}\times c\mathbf{B}), \qquad \mathbf{B}' _ \parallel = \mathbf{B} _ \parallel, \quad c\mathbf{B}' _ \perp = \gamma(c\mathbf{B} _ \perp - \boldsymbol{\beta}\times\mathbf{E}).
$$

Dwie wielkości skalarne mają identyczną wartość dla **każdego** obserwatora inercjalnego:

$$
I_1 = \frac{c^2}{2} F _ {\mu\nu} F^{\mu\nu} = c^2 B^2 - E^2, \qquad I_2 = -\frac{c^2}{4} F _ {\mu\nu} \tilde{F}^{\mu\nu} = c\thinspace\mathbf{E}\cdot\mathbf{B}.
$$

### B. Relatywistyczne równania ruchu i układ pól równoległych
W dowolnym układzie inercjalnym cząstka o ładunku $q$ i masie spoczynkowej $m$ spełnia kowariantne równanie $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$, równoważne w czasie współrzędnościowym $t$:

$$
\frac{d\mathbf{r}}{dt} = \mathbf{v} = \frac{\mathbf{p}}{m\gamma}, \qquad \frac{d\mathbf{p}}{dt} = q(\mathbf{E} + \mathbf{v}\times\mathbf{B}), \qquad \frac{d\tau}{dt} = \frac{1}{\gamma}, \qquad \gamma = \sqrt{1 + \frac{|\mathbf{p}|^2}{(mc)^2}}.
$$

Dla dowolnego pola niezerowego (nienullowego) pchnięcie wzdłuż $\mathbf{E}\times\mathbf{B}$ z prędkością $\beta^{\star} \in [0, 1)$ spełniającą

$$
\frac{\beta^{\star}}{1 + (\beta^{\star})^2} = \frac{\lVert\mathbf{E}\times c\mathbf{B}\rVert}{E^2 + c^2 B^2}
$$

prowadzi do **układu pól równoległych $S^{\star}$**, w którym $\mathbf{E}^{\star} \times \mathbf{B}^{\star} = \mathbf{0}$ (redukującego się do $\mathbf{E}^{\star} = \mathbf{0}$ przy $I_2 = 0, I_1 > 0$ lub $\mathbf{B}^{\star} = \mathbf{0}$ przy $I_2 = 0, I_1 < 0$).

---

## 5. Zadania do wykonania (2 zadania)

Pracuj w naturalnych jednostkach bezwymiarowych $q = 1.0, m = 1.0, c = 1.0$. Utwórz skrypt `moje_lab004.py` w katalogu `004/`, aby rozwiązać poniższe 2 zadania.

### Zadanie 1: Kowariantność relatywistyczna dla trzech obserwatorów (pchnięcie poprzeczne, równoległe i ukośne 3D)

W układzie laboratoryjnym $S$ ładunek porusza się w **czystym polu magnetycznym** $\mathbf{E} _ S = (0, 0, 0)$, $\mathbf{B} _ S = (0, 0, 1)$, startując z $\mathbf{r} _ 0 = (0, 0, 0)$ z prędkością $\mathbf{v} _ 0 = (0, 0.5, 0.2)$ do chwili `t_max = 20.0` (`n_eval = 1200`).

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj `compare_in_observer_frame` z pliku `relativistic_em_scipy.py`.
2. Zdefiniuj parametry laboratoryjne oraz trzech ruchomych obserwatorów:
   ```python
   E_S, B_S = [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]
   r0, v0, t_max = [0.0, 0.0, 0.0], [0.0, 0.5, 0.2], 20.0
   observers = [
       ("Poprzeczny (0.4, 0, 0)", [0.4, 0.0, 0.0]),
       ("Rownolegly (0, 0, 0.6)", [0.0, 0.0, 0.6]),
       ("Ukosny (0.4, 0.3, 0.3)", [0.4, 0.3, 0.3]),
   ]
   ```
3. Dla każdego obserwatora wywołaj `cmp = compare_in_observer_frame(r0, v0, E_S, B_S, beta, t_max=t_max, n_eval=1200)` i wypisz przejrzystą tabelę obejmującą:
   * Moduły przetransformowanych pól $\lVert\mathbf{E}'\rVert$, $\lVert\mathbf{B}'\rVert$,
   * Błędy niezmienników $|I_1' - I_1|$ oraz $|I_2' - I_2|$,
   * Błąd kowariantności trajektorii `cmp["max_pos_diff"]` (*rozwiąż w $S$ i przetransformuj* vs. *przetransformuj pola i warunki początkowe, rozwiąż w $S'$*),
   * Błąd niezmienniczości czasu własnego `cmp["max_tau_diff"]` oraz czasy końcowe `t_end_S`, `t_end_Sp` i `tau_end`.
4. **Wizualizacja (`Matplotlib`):** Sporządź wykres 2x2 (`problem1_observer_equivalence.png`):
   * **Lewy górny:** Trajektoria w układzie $S$ w rzucie $(x, y)$ (czysty okrąg w polu magnetycznym).
   * **Prawy górny i lewy dolny:** Trajektorie $(x', y')$ w układach obserwatorów **poprzecznego** i **ukośnego 3D**, nakładając `cmp["r_p_boost"]` (linia ciągła) oraz `cmp["sol_Sp"]["r"]` (linia przerywana).
   * **Prawy dolny:** Czas współrzędnościowy $t(\tau)$ (układ $S$) oraz $t'(\tau)$ (wszyscy trzej obserwatorzy) w funkcji niezmienniczego czasu własnego $\tau$, pokazując, że wszyscy zgadzają się co do $\tau _ {\text{end}}$, choć mierzą różne czasy współrzędnościowe!
5. **Kontrola poprawności wyników:**
   * Wszystkie trzy pchnięcia zachowują $I_1 = 1.0, I_2 = 0.0$ z dokładnością `< 1e-14`, błąd kowariantności `max_pos_diff < 1e-8`, a czas własny $\tau _ {\text{end}} = 16.8523$ jest identyczny we wszystkich układach.
   * Pola i końcowe czasy obserwatorów:
     * Poprzeczny `[0.4, 0, 0]`: $\lVert\mathbf{E}'\rVert = 0.4364,\quad \lVert\mathbf{B}'\rVert = 1.0911,\quad t' _ {\text{end}} = 21.456$,
     * Równoległy `[0, 0, 0.6]`: $\lVert\mathbf{E}'\rVert = 0.0000,\quad \lVert\mathbf{B}'\rVert = 1.0000,\quad t' _ {\text{end}} = 22.000$,
     * Ukośny `[0.4, 0.3, 0.3]`: $\lVert\mathbf{E}'\rVert = 0.6155,\quad \lVert\mathbf{B}'\rVert = 1.1742,\quad t' _ {\text{end}} = 22.928$.

---

### Zadanie 2: Ogólne pola nieortogonalne ($\mathbf{E}\cdot\mathbf{B} \neq 0$) — transformacja do układu pól równoległych ($\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$)

Rozważ ogólne jednorodne pole EM, w którym wektory $\mathbf{E}$ i $\mathbf{B}$ nie są ani prostopadłe, ani równoległe:

$$
\mathbf{E} _ S = (0.0, 0.4, 0.3), \qquad \mathbf{B} _ S = (0.0, 0.0, 1.0), \qquad \mathbf{r} _ 0 = (0, 0, 0), \qquad \mathbf{v} _ 0 = (0.0, 0.3, 0.0), \qquad t _ {\max} = 14.0.
$$

Ponieważ $I_2 = c\thinspace\mathbf{E}\cdot\mathbf{B} = 0.30 \neq 0$, **żaden** obserwator nie może wyzerować $\mathbf{E}'$ ani $\mathbf{B}'$ — najprostszym możliwym układem jest **układ pól równoległych $S^{\star}$**, gdzie $\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$.

**Szczegółowa instrukcja krok po kroku:**
1. **Weryfikacja symboliczna (`SymPy`):**
   * Zdefiniuj dodatni symbol `beta` i rozwiąż równanie kwadratowe $\frac{\beta}{1 + \beta^2} = \kappa$, wybierając pierwiastek fizyczny $0 < \beta^{\star} < 1$, gdzie:

     $$
     \kappa = \frac{\lVert\mathbf{E} _ S \times \mathbf{B} _ S\rVert}{E_S^2 + B_S^2} = \frac{0.4}{0.4^2 + 0.3^2 + 1.0^2} = \frac{0.4}{1.25} = 0.32.
     $$

   * Sprawdź, że rozwiązanie `SymPy` zgadza się z funkcją `parallel_frame_boost(E_S, B_S)` z `field_tensor_and_lorentz_boost.py`.
2. **Weryfikacja numeryczna (`SciPy`):**
   * Zaimportuj `boost_em_fields`, `field_invariants`, `parallel_frame_boost` z `field_tensor_and_lorentz_boost.py` oraz `compare_in_observer_frame` z `relativistic_em_scipy.py`.
   * Wyznacz `beta_star = parallel_frame_boost(E_S, B_S)`, `E_star, B_star = boost_em_fields(E_S, B_S, beta_star)` i wypisz $\lVert\mathbf{E}^{\star} \times \mathbf{B}^{\star}\rVert$ oraz wartości $(I_1, I_2)$ w $S$ i $S^{\star}$.
   * Wywołaj `cmp = compare_in_observer_frame(r0, v0, E_S, B_S, beta_star, t_max=14.0, n_eval=1200)` i wypisz `cmp["max_pos_diff"]`, `cmp["max_tau_diff"]` oraz końcowe czynniki Lorentza $\gamma_S, \gamma _ {S^{\star}}$.
3. **Rzutowanie na oś wspólnego kierunku pól $\hat{\mathbf{e}} _ \parallel = \mathbf{B}^{\star} / \lVert\mathbf{B}^{\star}\rVert$:**
   * Zdefiniuj bazę ortonormalną w $S^{\star}$ (wektor $\hat{\mathbf{e}} _ 1$ jest tu prostopadły do $\hat{\mathbf{e}} _ \parallel$, gdyż $B^{\star} _ x = 0$):

     $$
     \hat{\mathbf{e}} _ \parallel = \frac{\mathbf{B}^{\star}}{\lVert\mathbf{B}^{\star}\rVert}, \qquad \hat{\mathbf{e}} _ 1 = (1, 0, 0), \qquad \hat{\mathbf{e}} _ 2 = \hat{\mathbf{e}} _ \parallel \times \hat{\mathbf{e}} _ 1.
     $$

   * Wyznacz współrzędną podłużną $s _ \parallel$ oraz współrzędne poprzeczne $(u_1, u_2)$:

     $$
     s _ \parallel = \mathbf{r}^{\star} \cdot \hat{\mathbf{e}} _ \parallel, \qquad (u_1, u_2) = \left(\mathbf{r}^{\star} \cdot \hat{\mathbf{e}} _ 1, \quad \mathbf{r}^{\star} \cdot \hat{\mathbf{e}} _ 2\right).
     $$

4. **Wizualizacja (`Matplotlib`):** Sporządź wykres dwupanelowy (`problem2_parallel_field_frame.png`):
   * **Panel lewy:** Złożona trajektoria w układzie $S$ (`x` vs `y`) zestawiona z czystym kołowym rzutem poprzecznym $(u_1, u_2)$ w układzie $S^{\star}$ (nakładając trajektorię przetransformowaną z $S$ i obliczoną bezpośrednio w $S^{\star}$!).
   * **Panel prawy:** Współrzędna podłużna $s _ \parallel(\tau)$ oraz czynnik Lorentza $\gamma^{\star}(\tau)$ w funkcji czasu własnego $\tau$, ilustrujące czyste hiperboliczne przyspieszanie wzdłuż $\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$ rozdzielone od krążenia w płaszczyźnie $(u_1, u_2)$!
5. **Kontrola poprawności wyników:**
   * $\boldsymbol{\beta}^{\star} = (0.361914, 0, 0)$, $\lVert\mathbf{E}^{\star}\rVert = 0.324398$, $\lVert\mathbf{B}^{\star}\rVert = 0.924789$, $\lVert\mathbf{E}^{\star} \times \mathbf{B}^{\star}\rVert < 10^{-15}$.
   * Niezmienniki zachowane: $I_1 = 0.750000$, $I_2 = 0.300000$; błąd kowariantności `max_pos_diff < 1e-9`; $t _ {\text{end}, S^{\star}} = 12.945$ przy niezmienniczym $\tau _ {\text{end}} = 6.1733$.
