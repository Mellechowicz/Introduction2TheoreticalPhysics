# Podstawy fizyki teoretycznej — Plan i materiały do laboratorium komputerowego

English version available in [`README.md`](./README.md).

---

## 1. Informacje o przedmiocie i zgodność z sylabusem

* **Nazwa przedmiotu:** Introduction to theoretical physics (*Podstawy fizyki teoretycznej*)
* **Kod przedmiotu:** `JCMPS.Ii10.14455.26` (Cykl dydaktyczny 2026/2027)
* **Jednostka organizacyjna:** Wydział Fizyki i Informatyki Stosowanej, Akademia Górniczo-Hutnicza w Krakowie
* **Kierunek studiów:** Computer Physics (*Fizyka Komputerowa*), Studia inżynierskie I stopnia, Semestr 5
* **Koordynator i wykładowca:** dr Andrzej P. Kądzielawa (`akadzielawa@agh.edu.pl`)
* **Wymiar godzinowy laboratorium:** 10 godzin (5 spotkań $\times$ 2 godziny lekcyjne) + 15 godzin pracy własnej nad indywidualnym projektem i raportem końcowym

### Efekty uczenia się weryfikowane na laboratorium

| Kod | Opis efektu uczenia się | Sposób weryfikacji |
| :--- | :--- | :--- |
| **W1** | Zna i rozumie znaczenie zasady najmniejszego działania, formalizmów Lagrange'a i Hamiltona, szczególnej teorii względności oraz równań Maxwella w zagadnieniach fizyki klasycznej i współczesnej. | Wykonanie ćwiczeń, Raport z projektu końcowego |
| **U1** | Potrafi rozwiązać podstawowe zagadnienia fizyki teoretycznej analitycznie (symbolicznie) lub numerycznie. | Aktywność na zajęciach, Wykonanie ćwiczeń, Raport końcowy |
| **U2** | Potrafi wyprowadzić równania ruchu w ramach formalizmu Lagrange'a lub Hamiltona dla klasycznego układu cząstek, rozwiązać je analitycznie lub numerycznie oraz przeanalizować uzyskane wyniki. | Aktywność na zajęciach, Wykonanie ćwiczeń, Raport końcowy |
| **K1** | Jest gotów do udziału w dyskusji w grupie z wykorzystaniem posiadanej wiedzy i umiejętności, racjonalnie uzasadniając proponowane rozwiązania fizyczne i obliczeniowe. | Aktywność na zajęciach, Obrona kodu i raportu |

---

## 2. Filozofia dydaktyczna i architektura pracy

Zamiast rozpoczynać zajęcia od niskopoziomowego zarządzania pamięcią w języku C i ręcznej arytmetyki wskaźników już na pierwszym spotkaniu, kurs został zaprojektowany jako **stopniowy, czteroetapowy potok fizyki obliczeniowej**:

```
[1. Działanie / Lagranżjan / Równanie pola]
                 │
                 ▼
[2. Wyprowadzenie symboliczne w SymPy] ──► Równania Eulera–Lagrange'a / Hamiltona, Prawa zachowania, Kod C
                 │
         ┌───────┴───────┐
         ▼               ▼
[3a. Prototyp w SciPy]   [3b. Skompilowana biblioteka C (gcc -O3 -shared -fPIC + ctypes)]
  solve_ivp / sparse       50x–150x przyspieszenie dla długich trajektorii, układów N ciał i PDE
         └───────┬───────┘
                 ▼
[4. Analiza fizyczna i wizualizacja w Matplotlib]
  Portrety fazowe, przekroje Poincarégo, trajektorie 3D, pola wektorowe i animacje
```

---

## 3. Plan 5 spotkań laboratoryjnych

| Spotkanie | Katalog | Tytuł i główny temat | Powiązanie z wykładami | Zagadnienie z sylabusa realizowane na zajęciach |
| :---: | :--- | :--- | :--- | :--- |
| **001** | [`001/`](./001/READMEpl.md) | **Obliczenia symboliczne i wizualizacja przestrzeni fazowej (`SymPy` + `Matplotlib`)** | Wykłady 001–003 (Równania Eulera–Lagrange'a, wahadło matematyczne, koralik na obracającej się obręczy, transformacja Legendre'a, portrety fazowe) | Analityczne/symboliczne wyprowadzanie równań ruchu, potencjały efektywne, analiza bifurkacji i portrety fazowe |
| **002** | [`002/`](./002/READMEpl.md) | **Całkowanie numeryczne (`SciPy`) oraz kompilacja i użycie bibliotek C w Pythonie (`gcc` + `ctypes`)** | Wykłady 001, 003, 004 (Wahadło podwójne, równania Hamiltona, zachowanie energii, chaos i przekroje Poincarégo) | Łączenie `SymPy` (`ccode` / `LagrangesMethod`) z `scipy.integrate.solve_ivp` oraz kompilacją bibliotek współdzielonych C (`libsolver.so`) |
| **003** | [`003/`](./003/READMEpl.md) | **Problemy fizyczne I: Ruch pojedynczej cząstki z więzami oraz układy wielu oddziałujących cząstek** | Wykłady 002–004 (Mnożniki Lagrange'a, cząstka zsuwająca się ze sfery, wahadłowa maszyna Atwooda, układy sprzężone) | *(1)* Rozwiązywanie równania ruchu pojedynczej cząstki z nałożonymi więzami przestrzennymi; *(3)* Rozwiązywanie równań ruchu wielu oddziałujących cząstek ($N$ sprzężonych oscylatorów 2D) |
| **004** | [`004/`](./004/READMEpl.md) | **Problemy fizyczne II: Model Isinga I — Wyprowadzenie fizyczne, dokładna macierz przejścia 1D oraz wariacyjna teoria średniego pola** | Wykłady 001–003, 009 (Momenty dipolowe w polu zewnętrznym, izomorfizm gazu sieciowego, zasada wariacyjna $\delta F = 0$, bifurkacja i teoria Landaua) | Wyprowadzenie hamiltonianu Isinga z elektrodynamiki dipoli i gazu sieciowego (`SymPy`), dokładne rozwiązanie 1D metodą macierzy przejścia oraz wariacyjna teoria średniego pola Curie–Weissa / Landaua (`SciPy` + `Matplotlib`) |
| **005** | [`005/`](./005/READMEpl.md) | **Problemy fizyczne III: Model Isinga II — Przejście fazowe 2D, skompilowane biblioteki Monte Carlo w C (`Metropolis` i `Wolff`), rozwiązanie Onsagera i zjawiska krytyczne** | Wykłady 002, 003, 009 (Łamanie symetrii, zespoły statystyczne, korelacje przestrzenne i fluktuacje pola) | Rozwiązanie modelu Isinga 2D za pomocą skompilowanej biblioteki C (`libising_c.so`, $>230\times$ przyspieszenie), algorytm Metropolisa i klastrowy algorytm Wolffa, dokładna temperatura krytyczna Onsagera $T_c$ oraz wykładniki krytyczne ($\beta, \gamma, \nu, \eta$) |
| **Finał** | [`project/`](./project/READMEpl.md) | **Projekt indywidualny i raport końcowy z oryginalnego problemu fizycznego** | Wykłady 001–009 oraz Laboratoria 001–005 | Samodzielne sformułowanie problemu, wyprowadzenie symboliczne (`SymPy`), szybkie rozwiązanie numeryczne (`SciPy` + `C`), wizualizacja (`Matplotlib`) i raport |

---

## 4. Szczegółowy opis poszczególnych spotkań

### Spotkanie 1: [`001/READMEpl.md`](./001/READMEpl.md) — `SymPy` oraz `Matplotlib`
* **Cele:** Opanowanie symbolicznego wyprowadzania równań Eulera–Lagrange'a z lagranżjanu $L(q, \dot{q}, t) = T - V$ oraz hamiltonianu $H(q, p, t) = \sum_i p_i \dot{q}_i - L$ w bibliotece `SymPy`, wyznaczania punktów równowagi i analitycznych rozwiązań dla małych drgań (`dsolve`), przekształcania wyrażeń symbolicznych do szybkich funkcji NumPy za pomocą `sympy.lambdify` oraz rysowania portretów fazowych i potencjałów efektywnych w `Matplotlib`.
* **Przykłady fizyczne z wykładów:**
  1. *Wahadło matematyczne* (Wykład 001 Przykład 1 i Wykład 003 Slajd 11): Portret fazowy ukazujący zamknięte orbity oscylacyjne ($E < mg\ell$), separatrysę ($E = mg\ell$) oraz otwarte trajektorie rotacyjne ($E > mg\ell$).
  2. *Koralik na obracającej się obręczy* (Wykład 001 Przykład 2): Symboliczne wyznaczenie potencjału efektywnego $V_{\text{eff}}(\theta)$, krytycznej prędkości kątowej $\omega_c = \sqrt{g/R}$ oraz bifurkacji widełkowej położeń równowagi.
  3. *Cząstka na sferze i maszyna Atwooda* (Wykłady 002–004): Symboliczna obsługa więzów holonomicznych metodą mnożników Lagrange'a $\lambda$ oraz kanonicznych nawiasów Poissona $\{q_i, p_j\} = \delta_{ij}$.

### Spotkanie 2: [`002/READMEpl.md`](./002/READMEpl.md) — `SciPy` oraz kompilacja bibliotek C dla Pythona
* **Cele:** Opanowanie całkowania numerycznego układów ODE za pomocą `scipy.integrate.solve_ivp` (`RK45`, `DOP853`, detekcja zdarzeń `events`), zrozumienie wąskich gardeł wydajnościowych czystego Pythona, automatyczne generowanie kodu C z `SymPy` (`sympy.physics.mechanics.LagrangesMethod` + `ccode`), kompilacja bibliotek współdzielonych (`.so`) kompilatorem `gcc -O3 -shared -fPIC` oraz wywoływanie ich z Pythona przez `ctypes` (`np.ctypeslib.ndpointer`) zapewniające **50x–150x przyspieszenie**.
* **Przykłady fizyczne z wykładów:**
  1. *Oscylator harmoniczny i anharmoniczny*: Porównanie stabilności jawnej metody Eulera, symplektycznej metody Velocity Verlet, metody Rungego–Kutty 4. rzędu (RK4) w C oraz adaptacyjnego `solve_ivp`.
  2. *Płaskie wahadło podwójne i przekroje Poincarégo* (Wykład 001 Przykład 3 i Wykład 003 Slajd 16): Automatyczny potok od lagranżjanu do biblioteki C dla silnie sprzężonego układu $\mathbf{M}(\mathbf{q})\ddot{\mathbf{q}} = \mathbf{F}(\mathbf{q}, \dot{\mathbf{q}})$, pomiar przyspieszenia (`SciPy` vs. skompilowane RK4 w C), weryfikacja zachowania energii oraz wyznaczenie przekroju Poincarégo $(\theta_2, p_2)$ dla $\theta_1 = 0, \dot{\theta}_1 > 0$ w reżimie regularnym i chaotycznym.

### Spotkanie 3: [`003/READMEpl.md`](./003/READMEpl.md) — Pojedyncza cząstka z więzami i wiele oddziałujących cząstek
* **Cele:** Zastosowanie warsztatu `SymPy` + `SciPy` + skompilowane `C` + `Matplotlib` do dwóch kluczowych zagadnień mechaniki klasycznej z sylabusa: (A) ruchu cząstki poddanej nietrywialnym więzom przestrzennym (w tym więzom jednostronnym z oderwaniem), oraz (B) dynamiki wielu oddziałujących cząstek ($N$ sprzężonych oscylatorów na płaszczyźnie).
* **Zagadnienia fizyczne:**
  1. *Cząstka zsuwająca się ze sfery* (Wykład 002 Slajd 18 i Wykład 003 Slajd 5–6): Wykorzystanie mnożnika Lagrange'a $\lambda(\theta, \dot{\theta}) = mg\cos\theta - mR\dot{\theta}^2$ wraz z detekcją zdarzeń w `solve_ivp` do wyznaczenia dokładnego kąta oderwania $\cos\theta^* = 2/3$ ($\theta^* \approx 48.19^\circ$) i przejścia do rzutu ukośnego.
  2. *Wahadłowa maszyna Atwooda (Swinging Atwood Machine)* (Wykład 004 Slajd 12): Badanie układu o 2 stopniach swobody we współrzędnych biegunowych $(r, \theta)$, porównanie przypadku całkowalnego $M/m = 3$ z trajektoriami chaotycznymi.
  3. *Pierścień $N$ sprzężonych oscylatorów 2D*: Symulacja $N$ mas połączonych sprężynami o długości swobodnej $l_0$ i sztywnościach $k_i$ przy użyciu skompilowanej biblioteki C (`particles_solver.c`) i animacji w `Matplotlib` (`animation.py`), połączona z analizą modów normalnych za pomocą `scipy.linalg.eigh`.

### Spotkanie 4: [`004/READMEpl.md`](./004/READMEpl.md) — Model Isinga I: Wyprowadzenie fizyczne, dokładna macierz przejścia 1D oraz wariacyjna teoria średniego pola
* **Cele:** Wyprowadzenie hamiltonianu Isinga $\mathcal{H} = -J\sum_{\langle i,j \rangle} s_i s_j - h\sum_i s_i$ z mikroskopowych układów fizycznych w `SymPy`, ścisłe rozwiązanie łańcucha 1D metodą macierzy przejścia oraz zastosowanie zasady wariacyjnej ($\delta F = 0$) do analizy przejścia fazowego w wymiarach $d \ge 2$.
* **Zagadnienia fizyczne:**
  1. *Wyprowadzenia fizyczne w `SymPy`*: (A) Z elektrodynamiki klasycznej dipoli magnetycznych ze sprzężeniem wymiennym i silną jednoosiową anizotropią krystaliczną w zewnętrznym polu $\mathbf{B}$; oraz (B) z modelu gazu sieciowego ($n_i \in \{0, 1\}$) przez odwzorowanie $n_i = (1 + s_i)/2$.
  2. *Dokładne rozwiązanie 1D metodą macierzy przejścia*: Diagonalizacja macierzy przejścia $2\times 2$ w `SymPy` dająca $Z_N = \text{Tr}(\mathbf{T}^N) = \lambda_+^N + \lambda_-^N$, energię wewnętrzną $u(T)$, ciepło właściwe $c_V(T)$, namagnesowanie $m(T, h)$, podatność $\chi(T)$ oraz długość korelacji $\xi(T)$, zweryfikowane przez dokładne sumowanie po $2^N$ mikrostanach.
  3. *Wariacyjna teoria średniego pola i teoria Landaua*: Minimalizacja energii swobodnej Bragga–Williamsa $f_{\text{MF}}(m) = u(m) - T s(m)$ w `SymPy` ($\partial f_{\text{MF}}/\partial m = 0 \implies m = \tanh(\beta(zJm + h))$), wyprowadzenie rozwinięcia Landaua (`sp.series`) i wykładników krytycznych ($\beta = 1/2, \gamma = 1$) oraz wyznaczenie bifurkacji dwudołkowej i pętli histerezy za pomocą `scipy.optimize.brentq`.

### Spotkanie 5: [`005/READMEpl.md`](./005/READMEpl.md) — Model Isinga II: Przejście fazowe 2D, skompilowane biblioteki Monte Carlo w C, rozwiązanie Onsagera i zjawiska krytyczne
* **Cele:** Rozwiązanie pełnego dwuwymiarowego modelu Isinga na sieci kwadratowej przy użyciu skompilowanej biblioteki Markov Chain Monte Carlo w języku C (`solver/ising_c.c` $\to$ `libising_c.so`, zapewniającej $>230$-krotne przyspieszenie względem czystego Pythona), porównanie lokalnego algorytmu Metropolisa z nielokalnym klastrowym algorytmem Wolffa oraz konfrontacja symulacji ze ścisłym rozwiązaniem analitycznym Onsagera.
* **Zagadnienia fizyczne:**
  1. *Dualność Kramersa–Wanniera i ścisłe rozwiązanie Onsagera w `SymPy`*: Wyprowadzenie dokładnej temperatury krytycznej 2D $k_B T_c / J = \frac{2}{\ln(1+\sqrt{2})} \approx 2.2692$ z warunku $\sinh(2J/k_B T_c) = 1$ oraz spontanicznego namagnesowania $m_{\text{Onsager}}(T) = [1 - \sinh^{-4}(2J/k_B T)]^{1/8}$ ($\beta = 1/8 = 0.125$ względem $\beta_{\text{MF}} = 1/2$ średniego pola).
  2. *Szybkie symulacje 2D Metropolis i Wolff Cluster Monte Carlo w C*: Wyznaczanie $\langle e \rangle(T)$, $\langle |m| \rangle(T)$, ciepła właściwego $c_V(T)$ (pik logarytmiczny $\alpha = 0$), podatności magnetycznej $\chi(T)$ (rozbieżność potęgowa $\gamma = 7/4$) oraz kumulanty czwartego rzędu Bindera $U_4(L, T)$.
  3. *Domeny spinowe i długość korelacji $\xi(T)$*: Wizualizacja domen spinowych 2D poniżej, w punkcie i powyżej $T_c$, obliczanie funkcji korelacji spin–spin $G(r) = \langle s_0 s_r \rangle - \langle s \rangle^2$ w C oraz ekstrakcja długości korelacji $\xi(T)$ za pomocą `scipy.optimize.curve_fit`.

---

## 5. Projekt indywidualny i raport końcowy ([`project/`](./project/READMEpl.md))

Warunkiem zaliczenia laboratorium jest rozwiązanie przez każdego studenta **oryginalnego problemu fizycznego** z zakresu mechaniki klasycznej, szczególnej teorii względności lub elektrodynamiki klasycznej przy użyciu poznanych technik (`SymPy` + `SciPy` + skompilowana biblioteka `C` + `Matplotlib`) oraz przygotowanie zwięzłego, samowystarczalnego **Raportu Końcowego** w terminie do jednego tygodnia po ostatnich zajęciach.

* Pełna instrukcja, kryteria oceny oraz 15 propozycji tematów projektowych: [`project/READMEpl.md`](./project/READMEpl.md)
* Gotowe szablony raportu: [`project/report_template_pl.md`](./project/report_template_pl.md) oraz [`project/report_template_en.md`](./project/report_template_en.md)
* Szablon kodu startowego łączący wszystkie poznane narzędzia: [`project/starter_pipeline.py`](./project/starter_pipeline.py)

---

## 6. Przygotowanie środowiska pracy (Serwer wydziałowy AGH `taurus` oraz komputery prywatne)

### Wymagania wstępne
* **Kompilator C:** `gcc` (z obsługą standardu C11/C17/C23 oraz flag `-shared -fPIC`)
* **Python:** `python3 >= 3.10`
* **Pakiety Pythona:** `numpy`, `scipy`, `sympy`, `matplotlib`

---

### A. Praca na serwerze wydziałowym AGH (`taurus` / maszyny pracowniane)

Na serwerze wydziałowym (`taurus`, Debian 13) administratorzy zainstalowali już globalnie pakiety `numpy` (2.2.4), `scipy` (1.15.3), `sympy` (1.13.3), `matplotlib` (3.10.1) oraz kompilator `gcc` (14.2.0) w katalogu `/usr/lib/python3/dist-packages`.

Nie zainstalowano tam jednak systemowych pakietów `python3-venv` (modułu `ensurepip`) ani `python3-pip`, a użytkownicy nie posiadają uprawnień `sudo`. Z tego powodu wywołanie standardowego polecenia `python3 -m venv .venv` kończy się błędem:
> `The virtual environment was not created successfully because ensurepip is not available.`

Na serwerze `taurus` należy skorzystać z jednego z **trzech przetestowanych rozwiązań**:

#### Rozwiązanie 1: Bezpośrednie użycie systemowego `python3` (bez środowiska wirtualnego)
Ponieważ wszystkie cztery wymagane biblioteki (`numpy`, `scipy`, `sympy`, `matplotlib`) są już zainstalowane w systemie, wszystkie skrypty z katalogów `001/`–`005/` oraz `project/` można uruchamiać bezpośrednio:
```bash
python3 001/phase_portraits.py
```

#### Rozwiązanie 2 (Zalecane dla środowisk wirtualnych): Lokalna instalacja `uv` w katalogu użytkownika (`~/.local/bin`)
Narzędzie `uv` jest samodzielnym plikiem binarnym i **nie wymaga** uprawnień `sudo`, `pip` ani pakietu `python3-venv` (`ensurepip`).
1. Zainstaluj `uv` lokalnie w `~/.local/bin`:
   ```bash
   curl -LsSf https://astral.sh/uv/install.sh | sh
   source $HOME/.local/bin/env   # lub: export PATH="$HOME/.local/bin:$PATH"
   ```
2. Utwórz i aktywuj środowisko wirtualne (flaga `--system-site-packages` pozwala natychmiast korzystać z zainstalowanych w systemie bibliotek `numpy`, `scipy`, `sympy`, `matplotlib` bez ponownego pobierania):
   ```bash
   uv venv --system-site-packages .venv
   source .venv/bin/activate
   ```
3. *(Opcjonalnie)* Aby doinstalować dowolny dodatkowy pakiet Pythona wewnątrz `.venv`:
   ```bash
   uv pip install <nazwa_pakietu>
   ```

#### Rozwiązanie 3: Obejście dla standardowego `python3 -m venv` (`--without-pip`) + doinstalowanie `pip` przez `get-pip.py`
Jeśli wolisz korzystać ze standardowego modułu `venv` na maszynie bez `ensurepip`:
1. Przekaż flagi `--without-pip --system-site-packages`, dzięki czemu `venv` pominie brakujący moduł `ensurepip` i poprawnie wygeneruje skrypt `.venv/bin/activate`:
   ```bash
   python3 -m venv --without-pip --system-site-packages .venv
   source .venv/bin/activate
   ```
2. *(Opcjonalnie)* Jeśli potrzebujesz menedżera `pip` wewnątrz tego środowiska do instalacji dodatkowych bibliotek, zainstaluj go bezpośrednio ze skryptu PyPA:
   ```bash
   curl -sSL https://bootstrap.pypa.io/get-pip.py | python3
   pip --version
   ```

---

### B. Konfiguracja środowiska wirtualnego na komputerach prywatnych

#### Opcja 1: Użycie standardowego modułu `venv`
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy sympy matplotlib
```

#### Opcja 2: Użycie narzędzia `uv`
```bash
uv venv .venv
source .venv/bin/activate
uv pip install numpy scipy sympy matplotlib
```

Aby w dowolnym momencie dezaktywować środowisko wirtualne, wpisz:
```bash
deactivate
```

### Przetestowane środowisko
Wszystkie skrypty i biblioteki C w tym repozytorium zostały przetestowane lokalnie oraz na serwerze AGH `taurus` (Debian 13, Linux `6.12.113+deb13-amd64`) z użyciem:
* `GCC` 14.2.0
* `Python` 3.13.5
* `NumPy` 2.2.4
* `SciPy` 1.15.3
* `SymPy` 1.13.3
* `Matplotlib` 3.10.1
* `uv` 0.13.10 (zainstalowane w `~/.local/bin`)
