# Laboratorium 004 — Model Isinga I: Wyprowadzenie fizyczne, dokładna macierz przejścia 1D oraz wariacyjna teoria średniego pola

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć

Podczas czwartego i piątego spotkania badamy jeden z najważniejszych modeli fizyki teoretycznej: **model Isinga oddziałujących spinów na sieci krystalicznej**. Łączy on **elektrodynamikę klasyczną** (momenty dipolowe w zewnętrznym polu magnetycznym), **zasady wariacyjne** (minimalizacja funkcjonału energii swobodnej Helmholtza $F = U - TS$) oraz **obliczeniową fizykę układów wielu ciał** (rozwiązywanie układów o dużej liczbie oddziałujących stopni swobody).

Na **Spotkaniu 004 (Część I)** koncentrujemy się na **wyprowadzeniu modelu z przypadków fizycznych, dokładnych metodach analitycznych (`SymPy`) oraz wariacyjnej teorii średniego pola (`SciPy` + `Matplotlib`)**:

1. **Wyprowadzenie hamiltonianu Isinga z pierwszych zasad fizycznych w `SymPy`**:
   * Z **elektrodynamiki i magnetyzmu ciała stałego**: zlokalizowane magnetyczne momenty dipolowe $\boldsymbol{\mu}_i$ oddziałujące poprzez sprzężenie wymienne i oddziaływanie dipol–dipol w krysztale z silną jednoosiową anizotropią krystaliczną (osią łatwego namagnesowania) w zewnętrznym polu magnetycznym $\mathbf{B} = B_z\hat{\mathbf{z}}$.
   * Z **fizyki płynów i stopów dwuskładnikowych**: dokładny izomorfizm matematyczny między **gazem sieciowym w wielkim zespole kanonicznym** (liczby obsadzeń węzłów $n_i \in \{0, 1\}$) a ferromagnetykiem Isinga ($s_i \in \{-1, +1\}$).
2. **Dokładne rozwiązanie jednowymiarowego modelu Isinga metodą macierzy przejścia (Transfer Matrix) w `SymPy`**:
   * Zapisanie sumy statystycznej $Z_N = \sum_{\{s_i\}} e^{-\beta\mathcal{H}}$ jako śladu potęgi macierzy $Z_N = \text{Tr}(\mathbf{T}^N) = \lambda_+^N + \lambda_-^N$,
   * Wyprowadzenie ścisłych wzorów analitycznych na energię swobodną $f(T, h)$, energię wewnętrzną $u(T)$, ciepło właściwe $c_V(T)$, namagnesowanie $m(T, h)$, podatność magnetyczną $\chi(T)$ oraz długość korelacji $\xi(T)$, wraz z weryfikacją przez dokładne zsumowanie po wszystkich $2^N$ mikrostanach.
3. **Zastosowanie zasady wariacyjnej ($\delta F = 0$) do wyprowadzenia teorii średniego pola i teorii Landaua (`SymPy` + `SciPy`)**:
   * Sformułowanie wariacyjnej energii swobodnej Bragga–Williamsa $f_{\text{MF}}(m; T, h)$, wyprowadzenie samouzgodnionego **równania Curie–Weissa** $m = \tanh(\beta(zJm + h))$, rozwinięcie $f_{\text{MF}}(m)$ w szereg Taylora (`sp.series`) prowadzące do **teorii przejść fazowych Landaua** oraz numeryczne wyznaczenie spontanicznego namagnesowania i pętli histerezy za pomocą `scipy.optimize.brentq`.

*(Na **Spotkaniu 005** rozwiążemy pełny **dwuwymiarowy model Isinga** za pomocą szybkich, **skompilowanych bibliotek Monte Carlo w języku C** — algorytmu Metropolisa oraz algorytmu klastrowego Wolffa — i porównamy symulacje ze ścisłym rozwiązaniem Onsagera oraz wykładnikami krytycznymi!)*

---

## 2. Pliki w katalogu `004/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`ising_derivation_and_1d.py`](./ising_derivation_and_1d.py) | Symboliczne wyprowadzenie w `SymPy` hamiltonianu Isinga z: (A) dipoli magnetycznych z anizotropią jednoosiową oraz (B) modelu gazu sieciowego; ścisłe rozwiązanie pierścienia Isinga 1D metodą macierzy przejścia $2\times 2$; weryfikacja przez dokładne sumowanie po $2^N$ stanach; wykresy $u(T), c_V(T), m(T, h), \xi(T)$ w `Matplotlib`. |
| [`mean_field_variational.py`](./mean_field_variational.py) | Wariacyjne wyprowadzenie energii swobodnej Bragga–Williamsa i rozwinięcia Landaua w `SymPy` ($\partial f_{\text{MF}}/\partial m = 0$, szereg Taylora, wykładniki krytyczne $\beta=1/2, \gamma=1$); numeryczne rozwiązywanie równania stanu przez `scipy.optimize.brentq` oraz wizualizacja dwudołkowego potencjału termodynamicznego, diagramu bifurkacyjnego i pętli histerezy. |

### Uruchamianie skryptów

```bash
python3 ising_derivation_and_1d.py
python3 mean_field_variational.py
```

---

## 3. Sformułowanie teoretyczne

### A. Fizyczne pochodzenie hamiltonianu Isinga

#### 1. Zlokalizowane momenty magnetyczne w krysztale jednoosiowym
Rozważmy $N$ atomów magnetycznych rozmieszczonych w węzłach regularnej sieci krystalicznej. Każdy węzeł $i$ posiada moment magnetyczny $\boldsymbol{\mu}_i = g\mu_B \mathbf{S}_i$. W zewnętrznym polu magnetycznym $\mathbf{B} = B_z\hat{\mathbf{z}}$ pełny hamiltonian zawiera oddziaływanie wymienne $J_{\text{ex}}$, klasyczne oddziaływanie magnetyczne dipol–dipol $K_{\text{dip}}$ (Wykład 009), jednoosiową anizotropię pola krystalicznego $D_{\text{anis}}$ oraz człon zeemanowski $-\boldsymbol{\mu}_i\cdot\mathbf{B}$:
$$\mathcal{H}_{\text{spin}} = -\sum_{\langle i, j \rangle} \left[J_{\text{ex}}\,\mathbf{S}_i\cdot\mathbf{S}_j + K_{\text{dip}}\left(3S_i^z S_j^z - \mathbf{S}_i\cdot\mathbf{S}_j\right)\right] - D_{\text{anis}}\sum_{i=1}^N (S_i^z)^2 - g\mu_B B_z \sum_{i=1}^N S_i^z.$$
W krysztale o silnej anizotropii osi łatwej ($D_{\text{anis}} \gg |J_{\text{ex}}|$), minimalizacja energii zamraża poprzeczne składowe spinu ($S_i^x = S_i^y \approx 0$) i ogranicza znormalizowany rzut wzdłuż osi $z$ do dwóch dyskretnych orientacji: $s_i \equiv S_i^z / S \in \{-1, +1\}$. Ponieważ $s_i^2 = 1$, człon anizotropii $-D_{\text{anis}}N S^2$ staje się stałym przesunięciem energii, pozostawiając **hamiltonian Isinga** (Lenz 1920, Ising 1925):
$$\mathcal{H}(\{s_i\}) = -J \sum_{\langle i, j \rangle} s_i s_j - h \sum_{i=1}^N s_i, \qquad s_i \in \{-1, +1\},$$
gdzie $\langle i, j \rangle$ oznacza pary najbliższych sąsiadów, $J$ jest efektywną całką wymiany ($J > 0$: **ferromagnetyk**, $J < 0$: **antyferromagnetyk**), a $h = \mu B_z$ jest zewnętrzną energią Zeemana.

#### 2. Izomorfizm z modelem gazu sieciowego i stopu dwuskładnikowego
Rozważmy układ cząstek na sieci o $N$ węzłach (każdy o liczbie koordynacyjnej $z$), gdzie zmienna obsadzenia $n_i \in \{0, 1\}$ określa, czy węzeł $i$ jest pusty ($0$), czy zajęty przez cząstkę ($1$). Przy przyciąganiu najbliższych sąsiadów $-\epsilon$ i potencjale chemicznym $\mu_{\text{chem}}$:
$$\mathcal{H}_{\text{LG}}(\{n_i\}) = -\epsilon \sum_{\langle i, j \rangle} n_i n_j - \mu_{\text{chem}} \sum_{i=1}^N n_i.$$
Podstawienie w `SymPy` transformacji liniowej $n_i = \frac{1 + s_i}{2}$ ($s_i \in \{-1, +1\}$) przekształca $\mathcal{H}_{\text{LG}}$ bezpośrednio w hamiltonian Isinga (z dokładnością do stałej addytywnej), gdzie:
$$J = \frac{\epsilon}{4}, \qquad h = \frac{\mu_{\text{chem}}}{2} + \frac{z\epsilon}{4}.$$

---

### B. Ścisłe rozwiązanie 1D metodą macierzy przejścia (Transfer Matrix)
Dla jednowymiarowego pierścienia $N$ spinów z periodycznymi warunkami brzegowymi ($s_{N+1} \equiv s_1$), kanoniczna suma statystyczna w odwrotnej temperaturze $\beta = \frac{1}{k_B T}$ faktoryzuje się do iloczynu macierzy $2\times 2$:
$$Z_N(T, h) = \sum_{s_1=\pm 1}\cdots\sum_{s_N=\pm 1} \prod_{i=1}^N \exp\left[\beta J s_i s_{i+1} + \frac{\beta h}{2}(s_i + s_{i+1})\right] = \text{Tr}\left(\mathbf{T}^N\right) = \lambda_+^N + \lambda_-^N,$$
gdzie symetryczna **macierz przejścia** $\mathbf{T}$ oraz jej wartości własne $\lambda_\pm$ wynoszą:
$$\mathbf{T} = \begin{pmatrix} e^{\beta(J + h)} & e^{-\beta J} \\ e^{-\beta J} & e^{\beta(J - h)} \end{pmatrix}, \qquad \lambda_\pm = e^{\beta J}\cosh(\beta h) \pm \sqrt{e^{2\beta J}\sinh^2(\beta h) + e^{-2\beta J}}.$$
W granicy termodynamicznej $N \to \infty$, ponieważ $\lambda_+ > |\lambda_-|$, energia swobodna na jeden spin wynosi $f(T, h) = -\lim_{N\to\infty}\frac{k_B T}{N}\ln Z_N = -k_B T \ln\lambda_+$, skąd otrzymujemy ścisłe namagnesowanie 1D:
$$m(T, h) = -\frac{\partial f}{\partial h} = \frac{\sinh(\beta h)}{\sqrt{\sinh^2(\beta h) + e^{-4\beta J}}}.$$
Zauważmy, że dla $h \to 0$ mamy $m(T, 0) = 0$ dla każdej temperatury $T > 0$: **jednowymiarowy układ z oddziaływaniami krótkiego zasięgu nie wykazuje spontanicznego przejścia fazowego w $T > 0$**, ponieważ koszt energetyczny $\Delta E = 4J$ utworzenia pary ścian domenowych jest zawsze przeważony przez zysk entropii konfiguracyjnej $T\Delta S \sim k_B T \ln N$!

---

### C. Wariacyjna teoria średniego pola i teoria Landaua dla $d \ge 2$
W wymiarach $d \ge 2$ (liczba koordynacyjna $z = 2d$), zastąpienie lokalnej sumy po sąsiadach $\sum_{j \in \text{nn}(i)} s_j$ przez jej średnią termodynamiczną $z m$ prowadzi do wariacyjnej **energii swobodnej Helmholtza Bragga–Williamsa na jeden spin** $f_{\text{MF}}(m) = u_{\text{MF}}(m) - T s_{\text{MF}}(m)$:
$$f_{\text{MF}}(m; T, h) = -\frac{1}{2}z J m^2 - h m + k_B T \left[\frac{1+m}{2}\ln\left(\frac{1+m}{2}\right) + \frac{1-m}{2}\ln\left(\frac{1-m}{2}\right)\right].$$
Podobnie jak rzeczywista trajektoria mechaniczna czyni stacjonarnym funkcjonał działania ($\delta S = 0$, Wykłady 001–002), równowaga termodynamiczna odpowiada warunkowi stacjonarności energii swobodnej ($\frac{\partial f_{\text{MF}}}{\partial m} = 0$, przy warunku stabilności $\frac{\partial^2 f_{\text{MF}}}{\partial m^2} > 0$):
$$\frac{\partial f_{\text{MF}}}{\partial m} = -z J m - h + \frac{k_B T}{2}\ln\left(\frac{1+m}{1-m}\right) = 0 \iff m = \tanh\left(\frac{z J m + h}{k_B T}\right).$$
Rozwijając $f_{\text{MF}}(m; T, 0)$ w szereg Taylora wokół $m = 0$, otrzymujemy **rozwinięcie Landaua**:
$$f_{\text{MF}}(m) = -k_B T\ln 2 + \frac{1}{2}k_B\left(T - T_c^{\text{MF}}\right)m^2 + \frac{1}{12}k_B T\,m^4 + \mathcal{O}(m^6), \qquad k_B T_c^{\text{MF}} = z J.$$
Dla $T < T_c^{\text{MF}}$ rozwiązanie paramagnetyczne $m = 0$ staje się niestabilnym maksimum lokalnym i rozszczepia się poprzez **nadkrytyczną bifurkację widełkową** (identyczną matematycznie z bifurkacją obracającej się obręczy ze Spotkania 001!) na dwa symetryczne minima ferromagnetyczne $m_0(T) \approx \pm\sqrt{3(1 - T/T_c^{\text{MF}})} \sim (T_c^{\text{MF}} - T)^\beta$ z wykładnikiem krytycznym $\beta_{\text{MF}} = \frac{1}{2}$.

---

## 4. Zadania do wykonania

### Zadanie 1: Ferromagnetyczny ($J > 0$) a antyferromagnetyczny ($J < 0$) łańcuch Isinga 1D
1. Korzystając z symbolicznych wyników macierzy przejścia w pliku [`ising_derivation_and_1d.py`](./ising_derivation_and_1d.py), narysuj i porównaj podatność magnetyczną w zerowym polu $\chi(T, h=0) = \frac{\partial m}{\partial h}\big|_{h=0} = \frac{1}{k_B T}e^{2J/(k_B T)}$ oraz krzywe namagnesowania $m(h)$ w niskiej temperaturze ($k_B T / |J| = 0.3$) dla **ferromagnetyka ($J = +1$)** oraz **antyferromagnetyka ($J = -1$)**.
2. Wyjaśnij fizycznie, dlaczego $\chi(T) \to \infty$ przy $T \to 0$ dla $J > 0$, natomiast $\chi(T) \to 0$ przy $T \to 0$ dla $J < 0$ (wiązanie spinów w naprzemienny stan antyferromagnetyczny $\uparrow\downarrow\uparrow\downarrow$ o zerowym namagnesowaniu wypadkowym!).

### Zadanie 2: Dokładna macierz przejścia $4\times 4$ dla dwunożnej drabinki spinowej Isinga
1. Rozważ **dwunożną drabinkę Isinga (2-leg ladder)** o długości $N$ (dwa sprzężone równoległe łańcuchy 1D o szczeblach $\sigma_i = (s_{i,1}, s_{i,2}) \in \{(+1,+1), (+1,-1), (-1,+1), (-1,-1)\}$).
2. Skonstruuj w Pythonie/`SciPy` macierz przejścia $\mathbf{T}_{\sigma, \sigma'}$ wymiaru $4\times 4$, wyznacz jej cztery wartości własne $\lambda_1 > \lambda_2 \ge |\lambda_3| \ge |\lambda_4|$ w funkcji temperatury $T \in [0.3, 4.0]\,J/k_B$ za pomocą `scipy.linalg.eigh` i porównaj na wykresie długość korelacji $\xi_{\text{ladder}}(T) = \frac{1}{\ln(\lambda_1 / \lambda_2)}$ oraz ciepło właściwe $c_V(T)$ z pojedynczym łańcuchem 1D!

### Zadanie 3: Prawo Curie–Weissa ($\gamma = 1$) oraz skok ciepła właściwego ($\Delta c_V$) w teorii średniego pola
1. Używając `SymPy` w pliku [`mean_field_variational.py`](./mean_field_variational.py), zróżniczkuj uwikłane równanie stanu $m(T, h) = \tanh\left(\frac{zJm + h}{k_B T}\right)$ względem $h$ w punkcie $h = 0$, aby wyprowadzić **podatność magnetyczną Curie–Weissa**:
   $$\chi_{\text{MF}}(T) = \frac{\partial m}{\partial h}\Bigg|_{h=0} = \frac{1 - m_0(T)^2}{k_B T - zJ\big(1 - m_0(T)^2\big)}.$$
2. Wykaż, że dla $T > T_c^{\text{MF}}$ mamy $m_0 = 0 \implies \chi_{\text{MF}}(T) = \frac{1}{k_B(T - T_c^{\text{MF}})} \propto (T - T_c^{\text{MF}})^{-\gamma}$ z wykładnikiem krytycznym $\gamma = 1$, oraz narysuj odwrotność podatności $\chi_{\text{MF}}^{-1}(T)$ po obu stronach $T_c^{\text{MF}}$.
3. Oblicz energię wewnętrzną średniego pola $u_{\text{MF}}(T) = -\frac{1}{2}zJ m_0(T)^2$ i narysuj ciepło właściwe $c_V^{\text{MF}}(T) = \frac{du_{\text{MF}}}{dT}$, ukazując nieciągły skok $\Delta c_V = \frac{3}{2}k_B$ w punkcie $T = T_c^{\text{MF}}$.

### Zadanie 4: Krzywa współistnienia faz ciecz–gaz z izomorfizmu gazu sieciowego (Opcjonalne / Bonus)
1. Wykorzystując odwzorowanie gazu sieciowego $\rho = \langle n_i \rangle = \frac{1 + m}{2}$ z Sekcji 3.A.2, przekształć wyznaczone w teorii średniego pola spontaniczne namagnesowanie $\pm m_0(T)$ w **krzywą współistnienia faz ciecz–para (binodalę)** na płaszczyźnie gęstość–temperatura $(\rho, T)$: $\rho_{\text{ciecz}}(T) = \frac{1 + m_0(T)}{2}$ oraz $\rho_{\text{gaz}}(T) = \frac{1 - m_0(T)}{2}$, z punktem krytycznym $(\rho_c = \frac{1}{2}, k_B T_c = \frac{z\epsilon}{4})$.
2. Narysuj w `Matplotlib` krzywą binodalną $(\rho_{\text{gaz}}(T), \rho_{\text{ciecz}}(T))$ wraz ze spinodalną granicą stabilności $\rho_{\text{sp}}(T) = \frac{1 \pm \sqrt{1 - T/T_c}}{2}$.
