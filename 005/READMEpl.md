# Laboratorium 005 — Model Isinga II: Przejście fazowe 2D, skompilowane biblioteki Monte Carlo w C (`Metropolis` i `Wolff`), rozwiązanie Onsagera i zjawiska krytyczne

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć

Na Spotkaniu 004 wyprowadziliśmy hamiltonian Isinga z układów fizycznych, rozwiązaliśmy łańcuch 1D ściśle metodą macierzy przejścia (`SymPy`) oraz przeanalizowaliśmy przejście fazowe dla $d \ge 2$ przy użyciu wariacyjnej teorii średniego pola (`SciPy`). Teoria średniego pola pomija jednak przestrzenne fluktuacje spinowe, przewidując na dwuwymiarowej sieci kwadratowej $k_B T_c^{\text{MF}}/J = 4$ oraz wykładnik krytyczny $\beta_{\text{MF}} = 1/2$.

Podczas **Spotkania 005 (Część II)** rozwiązujemy i analizujemy **pełny dwuwymiarowy model Isinga** z wykorzystaniem **skompilowanych bibliotek C (`gcc -O3 -shared -fPIC` + `ctypes`)** połączonych z **`SymPy`**, **`SciPy`** oraz **`Matplotlib`**:

1. **Wyprowadzenie w `SymPy` dokładnej temperatury krytycznej Onsagera w 2D oraz spontanicznego namagnesowania** z relacji samodualności Kramersa–Wanniera $\sinh\left(\frac{2J}{k_B T_c}\right) = 1 \implies \frac{k_B T_c}{J} = \frac{2}{\ln(1+\sqrt{2})} \approx 2.269185$ oraz weryfikacja dokładnego wykładnika krytycznego $\beta = 1/8 = 0.125$.
2. **Kompilacja i testy wydajnościowe silnika Markov Chain Monte Carlo (MCMC) w języku C (`solver/ising_c.c` $\to$ `libising_c.so`)** implementującego:
   * **Algorytm pojedynczych obrotów spinu Metropolisa–Hastingsa** (z tablicowaniem czynników Boltzmanna), oraz
   * **Klastrowy algorytm Wolffa** (obracający całe skorelowane domeny Fortuina–Kasteleyna w jednym kroku, co eliminuje zjawisko **krytycznego spowolnienia** w pobliżu $T_c$),
   zapewniającego **ponad 230-krotne przyspieszenie** względem czystego Pythona!
3. **Analiza przejścia fazowego 2D i zjawisk krytycznych (`SciPy` + `Matplotlib`)**:
   * Wyznaczenie energii wewnętrznej $\langle e \rangle(T)$, spontanicznego namagnesowania $\langle |m| \rangle(T)$, ciepła właściwego $c_V(T)$, podatności magnetycznej $\chi(T)$ oraz kumulanty Bindera $U_4(T)$ z **twierdzenia fluktuacyjno-dyssypacyjnego**,
   * Wizualizacja domen spinowych 2D poniżej, w punkcie oraz powyżej $T_c$, a także wyznaczenie długości korelacji $\xi(T)$ z funkcji korelacji spin–spin $G(r)$ za pomocą `scipy.optimize.curve_fit`.

---

## 2. Pliki w katalogu `005/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`solver/ising_c.c`](./solver/ising_c.c) | Skompilowana biblioteka C (`libising_c.so`) implementująca szybki 64-bitowy generator Xorshift64*, kroki Metropolisa, aktualizacje klastrowe Wolffa, akumulację obserwabli termodynamicznych ($\langle e \rangle, \langle |m| \rangle, c_V, \chi, U_4$) oraz dwuwymiarową funkcję korelacji spin–spin $G(r)$. |
| [`ising_2d_monte_carlo.py`](./ising_2d_monte_carlo.py) | Symboliczna analiza dualności Kramersa–Wanniera i wzoru Onsagera w `SymPy`; pomiar przyspieszenia C względem Pythona; skan przejścia fazowego po 26 temperaturach; wizualizacja domen spinowych oraz dopasowanie długości korelacji za pomocą `scipy.optimize.curve_fit`. |

### Uruchamianie skryptu

```bash
python3 ising_2d_monte_carlo.py
```

---

## 3. Sformułowanie teoretyczne i obliczeniowe

### A. Dlaczego skompilowane biblioteki C są niezbędne dla dwuwymiarowych modeli sieciowych?
Na kwadratowej sieci $L \times L$ ($N = L^2$ spinów) liczba mikrostanów wynosi $2^N$. Już dla umiarkowanego rozmiaru $L = 32$ ($N = 1024$) liczba stanów $2^{1024} \approx 1.8 \times 10^{308}$ uniemożliwia dokładne sumowanie. Zamiast tego próbkujemy konfiguracje $\{s_{i,j}\}$ zgodnie z kanonicznym rozkładem prawdopodobieństwa Boltzmanna:
$$P(\{s_{i,j}\}) = \frac{1}{Z} e^{-\beta \mathcal{H}(\{s_{i,j}\})}, \qquad \mathcal{H} = -J \sum_{\langle (i,j),(i',j') \rangle} s_{i,j}s_{i',j'} - h \sum_{i,j} s_{i,j}.$$
Jeden **krok (zamiatanie) Monte Carlo (1 MCS — Monte Carlo Sweep)** obejmuje $N = L^2$ prób obrotu pojedynczego spinu. Skan po 26 temperaturach z tysiącami kroków MCS na temperaturę wymaga blisko $10^8$ elementarnych aktualizacji — w czystym Pythonie trwałoby to wiele minut, natomiast w naszej skompilowanej bibliotece C [`solver/ising_c.c`](./solver/ising_c.c) zajmuje poniżej **0.6 sekundy**!

---

### B. Algorytm Metropolisa–Hastingsa a klastrowy algorytm Wolffa

#### 1. Pojedyncze obroty spinu metodą Metropolisa–Hastingsa
Wybierając losowy węzeł $(i, j)$ o spinie $s_{i,j} \in \{-1, +1\}$ i sumie czterech najbliższych sąsiadów $S_{\text{nn}} = s_{i+1,j} + s_{i-1,j} + s_{i,j+1} + s_{i,j-1} \in \{-4, -2, 0, +2, +4\}$ (z periodycznymi warunkami brzegowymi na torusie $L\times L$), obrót $s_{i,j} \to -s_{i,j}$ zmienia energię o:
$$\Delta E = 2 s_{i,j} \left(J S_{\text{nn}} + h\right).$$
Aby spełnić **warunek szczegółowej równowagi (detailed balance)** $P(\mu) W(\mu \to \nu) = P(\nu) W(\nu \to \mu)$, akceptujemy obrót z prawdopodobieństwem:
$$W(s_{i,j} \to -s_{i,j}) = \min\left(1, e^{-\beta \Delta E}\right).$$
Dla $h = 0$ zmiana energii $\Delta E$ przyjmuje tylko 5 dyskretnych wartości ($\{-8J, -4J, 0, +4J, +8J\}$), dzięki czemu funkcja `ising_metropolis_sweeps_2d` w [`solver/ising_c.c`](./solver/ising_c.c) tablicuje wartości $e^{-\beta\Delta E}$ przed pętlą i unika kosztownych wywołań funkcji `exp()` wewnątrz pętli!

#### 2. Krytyczne spowolnienie i jedno-klastrowy algorytm Wolffa
W pobliżu temperatury krytycznej $T_c$ fluktuacje spinowe są skorelowane na skali rozbieżnej długości korelacji $\xi(T) \sim |T - T_c|^{-\nu}$ ($\nu = 1$ w 2D). Lokalne obroty pojedynczych spinów potrzebują czasu relaksacji $\tau_{\text{int}} \sim \xi^z \sim L^z$ z wykładnikiem dynamicznym $z_{\text{Metropolis}} \approx 2.17$, aby zdekorelować duże domeny (**zjawisko krytycznego spowolnienia — critical slowing down**).

**Klastrowy algorytm Wolffa** (`ising_wolff_steps_2d` w [`solver/ising_c.c`](./solver/ising_c.c)) eliminuje ten problem: zaczynając od losowego spinu zarodkowego $s_{\text{seed}}$, rekurencyjnie dołącza równoległych sąsiadów ($s_{\text{nb}} = s_{\text{seed}}$) z **prawdopodobieństwem wiązania Fortuina–Kasteleyna**:
$$P_{\text{add}} = 1 - e^{-2\beta J},$$
po czym obraca cały wyhodowany klaster w jednym kroku ($z_{\text{Wolff}} \approx 0.25$).

---

### C. Ścisłe rozwiązanie Onsagera i obserwable fluktuacyjno-dyssypacyjne
Odwzorowując rozwinięcie wysokotemperaturowe sumy statystycznej sieci kwadratowej 2D na niskotemperaturową sieć dualną (**Kramers i Wannier, 1941**), jednoznaczny samodualny punkt krytyczny $K_c = \frac{J}{k_B T_c}$ spełnia równanie:
$$\sinh\left(\frac{2J}{k_B T_c}\right) = 1 \implies \frac{k_B T_c}{J} = \frac{2}{\ln(1 + \sqrt{2})} \approx 2.2691853.$$
W 1944 roku **Lars Onsager** wyznaczył ściśle macierz przejścia modelu 2D w zerowym polu, natomiast **C. N. Yang (1952)** udowodnił ścisły wzór na spontaniczne namagnesowanie dla $T < T_c$:
$$m_{\text{Onsager}}(T) = \left[1 - \sinh^{-4}\left(\frac{2J}{k_B T}\right)\right]^{1/8} \propto (T_c - T)^{\beta}, \qquad \beta = \frac{1}{8} = 0.125.$$

W symulacjach Monte Carlo funkcje odpowiedzi wyznaczamy bezpośrednio z fluktuacji termicznych bez różniczkowania numerycznego (**twierdzenie fluktuacyjno-dyssypacyjne**):
* **Ciepło właściwe na jeden spin:**
  $$\frac{c_V(T)}{k_B} = \beta^2 N \left(\langle e^2 \rangle - \langle e \rangle^2\right) \propto \ln|T - T_c| \quad (\alpha = 0),$$
* **Podatność magnetyczna:**
  $$\chi(T) = \beta N \left(\langle m^2 \rangle - \langle |m| \rangle^2\right) \propto |T - T_c|^{-\gamma} \quad \left(\gamma = \frac{7}{4} = 1.75\right),$$
* **Kumulanta czwartego rzędu Bindera:**
  $$U_4(L, T) = 1 - \frac{\langle m^4 \rangle}{3\langle m^2 \rangle^2},$$
  która dąży do $U_4 \to \frac{2}{3}$ w uporządkowanej fazie ferromagnetycznej ($T \ll T_c$), do $U_4 \to 0$ w gaussowskiej fazie paramagnetycznej ($T \gg T_c$), natomiast w samym punkcie krytycznym $T = T_c$ przyjmuje uniwersalną wartość niezależną od rozmiaru układu $L$!

---

## 4. Zadania do wykonania

### Zadanie 1: Skalowanie skończonego rozmiaru (Finite-Size Scaling) i wyznaczanie $T_c$ z przecięcia kumulant Bindera $U_4(L, T)$
1. Korzystając z funkcji `lib.ising_measure_thermodynamics_2d` (zwracającej kumulantę Bindera $U_4$ w `obs[4]`), wykonaj skany temperatury w oknie krytycznym $T \in [2.15, 2.40]\,J/k_B$ dla trzech rozmiarów sieci $L \in \{16, 32, 48\}$.
2. Narysuj przebiegi $U_4(L, T)$ w funkcji $T$ na wspólnym wykresie i sprawdź, że krzywe dla różnych $L$ przecinają się we wspólnym punkcie $(T_c, U_4^*)$, odpowiadającym dokładnej temperaturze krytycznej Onsagera $T_c \approx 2.269\,J/k_B$!
3. Narysuj ponadto wysokość maksimum podatności magnetycznej $\chi_{\max}(L)$ w funkcji $L$ w skali podwójnie logarytmicznej (`loglog`) i zweryfikuj prawo potęgowe skalowania skończonego rozmiaru $\chi_{\max}(L) \propto L^{\gamma/\nu} = L^{7/4} = L^{1.75}$.

### Zadanie 2: Dynamiczna pętla histerezy magnetycznej i zarodkowanie domen w 2D
1. Ustal temperaturę w fazie ferromagnetycznej na $T = 1.65\,J/k_B < T_c$ na sieci o rozmiarze $L = 48$.
2. Zmieniaj cyklicznie zewnętrzne pole magnetyczne $h$ od $h = +0.6\,J$ do $h = -0.6\,J$ i z powrotem do $+0.6\,J$ z krokiem $\Delta h = 0.025\,J$, wykonując w każdym punkcie 40 kroków MCS (`lib.ising_metropolis_sweeps_2d`) i rejestrując namagnesowanie ze znakiem $m(h) = \frac{1}{N}\sum_{i,j} s_{i,j}$.
3. Narysuj uzyskaną pętlę histerezy 2D Monte Carlo obok krzywej histerezy średniego pola z Lab 004 i wyjaśnij fizycznie, dlaczego pole koercji w 2D jest mniejsze od spinodalnego przewidywania średniego pola (termiczne zarodkowanie i wzrost kropel spinu przeciwnego!).

### Zadanie 3: Rozbieżność długości korelacji $\xi(T)$ w przejściu fazowym
1. Rozszerz funkcję `run_domains_and_correlations()` w pliku [`ising_2d_monte_carlo.py`](./ising_2d_monte_carlo.py), aby zmierzyć funkcję korelacji $G(r)$ i dopasować długość korelacji $\xi(T)$ za pomocą `scipy.optimize.curve_fit` dla 15 temperatur z przedziału $T \in [1.5, 3.5]\,J/k_B$ na sieci $L = 64$.
2. Narysuj zależność $\xi(T)$ od temperatury $T$, wykazując ostry pik w $T = T_c$, oraz sprawdź, że w samym punkcie $T = T_c$ funkcja korelacji zanika potęgowo $G(r) \propto r^{-\eta}$ z wykładnikiem krytycznym $\eta = 1/4 = 0.25$.

### Zadanie 4: Antyferromagnetyczny model Isinga 2D i namagnesowanie naprzemienne (Opcjonalne / Bonus)
1. Ustaw $J = -1.0$ (sprzężenie antyferromagnetyczne) w `lib.ising_metropolis_sweeps_2d` na sieci kwadratowej $L = 32$ w niskiej temperaturze $T = 1.2\,|J|/k_B$ ($h = 0$).
2. Zwizualizuj uzyskaną konfigurację spinową `spins[i, j]` (obserwując szachownicowy stan podstawowy Néela $s_{i,j} = (-1)^{i+j}$) oraz zdefiniuj **namagnesowanie naprzemienne (staggered magnetization)** $m_{\text{stag}} = \frac{1}{N}\left|\sum_{i,j} (-1)^{i+j} s_{i,j}\right|$, wykazując, że na dwudzielnej sieci kwadratowej przy $h = 0$ antyferromagnetyk ma dokładnie tę samą temperaturę krytyczną $T_c \approx 2.269\,|J|/k_B$ co ferromagnetyk!
