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
  solve_ivp / eigh         50x–150x przyspieszenie dla długich trajektorii, wiązek i N ciał
         └───────┬───────┘
                 ▼
[4. Analiza fizyczna i wizualizacja w Matplotlib]
  Portrety fazowe, przekroje Poincarégo, trajektorie 3D, transformacje Lorentza i animacje
```

---

## 3. Plan 5 spotkań laboratoryjnych

| Spotkanie | Katalog | Tytuł i główny temat | Powiązanie z wykładami | Zagadnienie z sylabusa realizowane na zajęciach |
| :---: | :--- | :--- | :--- | :--- |
| **001** | [`001/`](./001/READMEpl.md) | **Obliczenia symboliczne i wizualizacja przestrzeni fazowej (`SymPy` + `Matplotlib`)** | Wykłady 001–003 (Równania Eulera–Lagrange'a, wahadło matematyczne, koralik na obracającej się obręczy, transformacja Legendre'a, portrety fazowe) | Analityczne/symboliczne wyprowadzanie równań ruchu, potencjały efektywne, analiza bifurkacji i portrety fazowe |
| **002** | [`002/`](./002/READMEpl.md) | **Całkowanie numeryczne (`SciPy`) oraz kompilacja i użycie bibliotek C w Pythonie (`gcc` + `ctypes`)** | Wykłady 001, 003, 004 (Wahadło podwójne, równania Hamiltona, twierdzenie Liouville'a, chaos i przekroje Poincarégo) | Łączenie `SymPy` (`ccode` / `LagrangesMethod`) z `scipy.integrate.solve_ivp` oraz kompilacją bibliotek współdzielonych C (`libsolver.so`); 2 zadania studenckie |
| **003** | [`003/`](./003/READMEpl.md) | **Problemy fizyczne I: Ruch pojedynczej cząstki z więzami oraz układy wielu oddziałujących cząstek** | Wykłady 002–004 (Mnożniki Lagrange'a, cząstka zsuwająca się ze sfery, wahadłowa maszyna Atwooda, układy sprzężone) | *(1)* Rozwiązywanie równania ruchu pojedynczej cząstki z więzami przestrzennymi; *(3)* Rozwiązywanie równań ruchu wielu oddziałujących cząstek ($N$ sprzężonych oscylatorów 2D); 2 zadania studenckie |
| **004** | [`004/`](./004/READMEpl.md) | **Problemy fizyczne II: Cząstka relatywistyczna w polach EM (Cz. I) — Tensor pola, pchnięcia Lorentza 3D i równoważność obserwatorów** | Wykłady 006 i 009 (Działanie relatywistyczne, tensor pola $F^{\mu\nu}$, niezmienniki $c^2 B^2 - E^2$ i $c\thinspace\mathbf{E}\cdot\mathbf{B}$, dowolne pchnięcia 3D, układ pól równoległych $\mathbf{E}^{\star}\parallel\mathbf{B}^{\star}$) | *(2)* Cząstka naładowana w ogólnych jednorodnych polach $\mathbf{E}, \mathbf{B}$ (`SymPy` + `SciPy`), kowariantność trajektorii dla obserwatorów 3D i układ pól równoległych; 2 zadania studenckie |
| **005** | [`005/`](./005/READMEpl.md) | **Problemy fizyczne III: Cząstka relatywistyczna w polach EM (Cz. II) — Kowariantny algorytm czasu własnego $\tau$ i algorytm Borisa w C** | Wykłady 003, 006 i 009 (Kowariantne $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$, powłoka masy $u _ \mu u^\mu = c^2$, algorytm Borisa, dylatacja przy dużym $\gamma$) | *(2)* Skompilowane integratory czasu własnego i Borisa w C (`liblorentz_pusher.so`, 50x–500x szybciej), skan po 9 obserwatorach na wspólnej siatce $\tau$ i reżimy ultrarelatywistyczne; 2 zadania studenckie |
| **Finał** | [`project/`](./project/READMEpl.md) | **Projekt indywidualny i raport końcowy z oryginalnego problemu fizycznego** | Wykłady 001–010 oraz Moduły 001–005 | Samodzielne sformułowanie modelu, wyprowadzenie symboliczne (`SymPy`), szybkie rozwiązanie numeryczne (`SciPy` + `C`), wizualizacja (`Matplotlib`) i raport |

---

## 4. Szczegółowy opis poszczególnych spotkań

### Spotkanie 1: [`001/READMEpl.md`](./001/READMEpl.md) — `SymPy` oraz `Matplotlib`
* **Cele:** Przekształcanie lagranżjanu $L(q, \dot{q}, t) = T - V$ bezpośrednio w symboliczne równania Eulera–Lagrange'a oraz hamiltonian $H(q, p, t) = \sum_i p_i \dot{q} _ i - L$ w bibliotece `SymPy`, wyznaczanie punktów równowagi i rozwiązań małych drgań (`dsolve`), generowanie szybkich funkcji numerycznych przez `sympy.lambdify` oraz rysowanie portretów fazowych i potencjałów efektywnych w `Matplotlib`.
* **Przykłady fizyczne z wykładów:**
  1. *Wahadło matematyczne* (Wykład 001 Przykład 1 i Wykład 003 Slajd 11): Portret fazowy z orbitami zamkniętymi ($E < mg\ell$), separatrysą ($E = mg\ell$) i ruchem obrotowym ($E > mg\ell$).
  2. *Koralik na obracającej się obręczy* (Wykład 001 Przykład 2): Potencjał efektywny $V _ {\text{eff}}(\theta)$, częstość krytyczna $\omega_c = \sqrt{g/R}$ i bifurkacja widełkowa.
  3. *Cząstka na sferze i maszyna Atwooda* (Wykłady 002–004): Więzy holonomiczne z mnożnikami Lagrange'a $\lambda$ oraz nawiasy Poissona $\lbrace q_i, p_j\rbrace = \delta _ {ij}$.

### Spotkanie 2: [`002/READMEpl.md`](./002/READMEpl.md) — `SciPy` oraz kompilacja bibliotek C w Pythonie (2 szczegółowo opisane zadania)
* **Cele:** Opanowanie całkowania numerycznego `scipy.integrate.solve_ivp` (`RK45`, `DOP853`), automatycznej kompilacji bibliotek współdzielonych (`.so`) flagami `gcc -O3 -shared -fPIC`, bezpośredniego przekazywania ciągłych tablic `NumPy` (`float64`) do języka C przez `ctypes` (**50x–150x przyspieszenie**) oraz diagnostyki typowych błędów `ctypes`.
* **Przykłady fizyczne i 2 zadania studenckie:**
  1. *Oscylator harmoniczny i anharmoniczny Duffinga*: Porównanie stabilności jawnego Eulera, symplektycznego Velocity Verlet oraz RK4 w C (`simulate_1d_oscillator_c`), wraz z **Zadaniem 1** weryfikującym skalowanie błędu energii $\mathcal{O}(\Delta t^2)$ kontra $\mathcal{O}(\Delta t^4)$.
  2. *Płaskie wahadło podwójne i przekroje Poincarégo* (Wykład 001 Przykład 3 i Wykład 003 Slajd 16): Automatyczny generator `SymPy`-do-C, benchmark `SciPy` vs C, regularne i chaotyczne przekroje Poincarégo oraz **Zadanie 2** badające wykładniczą rozbieżność trajektorii („efekt motyla”) i wykładnik Lapunowa.

### Spotkanie 3: [`003/READMEpl.md`](./003/READMEpl.md) — Pojedyncza cząstka z więzami oraz wiele oddziałujących cząstek (2 szczegółowo opisane zadania)
* **Cele:** Połączenie metod numerycznych ze Spotkań 1 i 2 (portrety fazowe `SymPy`/`lambdify` + prototypowanie `SciPy` `solve_ivp` + symplektyczny Verlet w skompilowanym `C`) na więzach jednostronnych (detekcja kontaktu w robotyce) oraz sieciach $N$ sprzężonych oscylatorów.
* **Przykłady fizyczne i 2 zadania studenckie:**
  1. *Cząstka zsuwająca się ze sfery i wahadłowa maszyna Atwooda* (Wykłady 002–004): Siła reakcji normalnej $\lambda(\theta, \dot{\theta}) = mg\cos\theta - mR\dot{\theta}^2$ połączona z detekcją oderwania `solve_ivp`, wraz z **Zadaniem 1** łączącym kontury energii i krzywej $N = 0$ (`SymPy`/`lambdify`) z trajektoriami `solve_ivp` dla czterech prędkości początkowych $v_0$.
  2. *Pierścień 2D $N$ sprzężonych oscylatorów (`SymPy`/`SciPy` kontra C)*: Biblioteka `particles_solver.c` dostępna przez prostą nakładkę `simulate_ring_c(...)` na tablicach `NumPy`, wraz z **Zadaniem 2** porównującym prototyp `SymPy`/`lambdify` + `solve_ivp` z symplektycznym Verletem w C (**100x–600x** szybciej) i badającym skalowanie błędu energii $\mathcal{O}(\Delta t^2)$ dla $N = 8$ cząstek.

### Spotkanie 4: [`004/READMEpl.md`](./004/READMEpl.md) — Cząstka relatywistyczna w polach EM, Cz. I (`SymPy` + `SciPy`, 2 zadania)
* **Cele:** Opanowanie kowariantnych transformacji tensora pola $F^{\prime\mu\nu} = B^\mu{} _ \alpha F^{\alpha\beta} (B^T) _ \beta{}^\nu$ dla dowolnych pchnięć Lorentza 3D $\boldsymbol{\beta}$ (**Wykłady 006 i 009**) oraz numerycznej weryfikacji równoważności trajektorii między obserwatorami inercjalnymi w `SciPy`.
* **Przykłady fizyczne i 2 zadania studenckie:**
  1. *Tensor pola 3D, niezmienniki i układ pól równoległych w `SymPy`*: Symboliczny dowód $B^T\eta B = \eta$, niezmienniczości $I_1 = c^2 B^2 - E^2$ oraz $I_2 = c\thinspace\mathbf{E}\cdot\mathbf{B}$, warunku układu równoległego i kowariantnego równania $m\thinspace du^\mu/d\tau = q\thinspace F^\mu{} _ \alpha u^\alpha$.
  2. *Równoważność obserwatorów w `SciPy`*: **Zadanie 1** sprawdza kowariantność trajektorii i niezmienniczość czasu własnego $\tau$ dla czystego pola $\mathbf{B}$ pod pchnięciem poprzecznym, równoległym i ukośnym 3D; **Zadanie 2** transformuje ogólne pola nieortogonalne ($\mathbf{E}\cdot\mathbf{B}\neq 0$) do układu pól równoległych $\mathbf{E}^{\star} \parallel \mathbf{B}^{\star}$.

### Spotkanie 5: [`005/READMEpl.md`](./005/READMEpl.md) — Cząstka relatywistyczna w polach EM, Cz. II (`gcc` + `ctypes`, 2 zadania)
* **Cele:** Kompilacja szybkiej biblioteki C (`solver/lorentz_pusher.c` $\to$ `liblorentz_pusher.so`, **50x–500x szybszej** od `SciPy`) łączącej jawnie kowariantny **integrator RK4 w czasie własnym $\tau$** (wspólna siatka $\tau$ dla wszystkich obserwatorów) z zachowującym objętość fazową **relatywistycznym algorytmem Borisa**.
* **Przykłady fizyczne i 2 zadania studenckie:**
  1. *Benchmark kowariantnego integratora $\tau$ i algorytmu Borisa*: Punktowa kowariantność czterowektorów $\lVert\Lambda x_S(\tau) - x _ {S'}(\tau)\rVert \sim 10^{-12}$, test powłoki masy $u _ \mu u^\mu = c^2$ oraz przyspieszenie Borisa w C względem `SciPy`.
  2. *2 zadania studenckie*: **Zadanie 1** skanuje 9 obserwatorów relatywistycznych ($\beta_x \in [-0.6, 0.8]$) na wspólnej siatce czasu własnego, badając przejście cykloida $\to$ okrąg i dylatację okresu; **Zadanie 2** porównuje uwięzienie przy $\gamma_0 = 10$ (Boris vs RK4) oraz ucieczkę hiperboliczną $E > cB$ z dylatacją $t(\tau)$ dla dwóch obserwatorów.

---

## 5. Projekt indywidualny i raport końcowy ([`project/`](./project/READMEpl.md))

Warunkiem zaliczenia laboratorium jest rozwiązanie przez każdego studenta **oryginalnego problemu fizycznego** z zakresu mechaniki klasycznej, szczególnej teorii względności lub elektrodynamiki klasycznej (Wykłady 001–010) przy użyciu czteroetapowego warsztatu kursu (`SymPy` + `SciPy` + skompilowana biblioteka `C` + `Matplotlib`) oraz przygotowanie zwięzłego **Raportu Końcowego** w terminie do jednego tygodnia po ostatnich zajęciach.

* Praktyczna 5-etapowa lista kontrolna, kryteria oceny oraz 15 tematów z wykładów (wraz z zastosowaniami przemysłowymi): [`project/READMEpl.md`](./project/READMEpl.md)
* Gotowe szablony raportu: [`project/report_template_pl.md`](./project/report_template_pl.md) oraz [`project/report_template_en.md`](./project/report_template_en.md)
* Szablon kodu startowego łączący wszystkie poznane narzędzia (wahadło Kapicy): [`project/starter_pipeline.py`](./project/starter_pipeline.py)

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
Ponieważ wszystkie cztery wymagane biblioteki (`numpy`, `scipy`, `sympy`, `matplotlib`) są już zainstalowane w systemie, wszystkie skrypty można uruchamiać bezpośrednio:
```bash
python3 001/phase_portraits.py --no-show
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
