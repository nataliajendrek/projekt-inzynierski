# projekt-inzynierski

# Wyznaczanie optymalnych kombinacji liniowych predyktorów maksymalizujących częściowe pole pod krzywą ROC (pAUC)

## Cel badania

Celem projektu jest porównanie metod wyznaczania optymalnych kombinacji liniowych predyktorów w klasyfikacji binarnej ze szczególnym uwzględnieniem obszaru wysokiej swoistości (`FPR` w przedziale `[0; 0,1]`), ocenianego za pomocą częściowego pola pod krzywą ROC (`pAUC`).

W badaniu porównano cztery estymatory:
- **`LOGIT`** - klasyczna regresja logistyczna (model bazowy),
- **`AUC_EMPIRICAL`** - nieparametryczna maksymalizacja empirycznego pełnego pola pod krzywą ROC (optymalizacja Neldera-Meada inicjalizowana estymatorem `LOGIT`),
- **`pAUC_ALG1`** - estymator siatkowy Yu i Parka (2015) z empirycznym kryterium `pAUC`,
- **`pAUC_ALG2`** - iteracyjny estymator Yu i Parka (2015) oparty na warunku koniecznym Hsu i Hsueha (2013), inicjalizowany estymatorem `LOGIT`.

Ewaluacja obejmuje dwa etapy: badania symulacyjne Monte Carlo (cztery scenariusze rozkładów predyktorów dla `d = 4`) oraz analizę trzech rzeczywistych zbiorów danych biomedycznych i finansowych (repozytorium UCI).

---

## Struktura repozytorium

```text
projekt-inzynierski/
|-- README.md                          # Opis projektu i instrukcja odtworzenia wyników
|-- requirements.txt                   # Wersja R, platforma oraz lista wymaganych pakietów CRAN
|-- data/                              # Surowe zbiory danych rzeczywistych (UCI)
|   |-- Breast_Tissue.csv
|   |-- Parkinsons_Disease.csv
|   `-- Polish_Companies_Bankruptcy.csv
|-- project/                           # Pliki źródłowe i wynikowe pracy w LaTeX
|   |-- main.tex                       # Główny dokument LaTeX
|   |-- bibliografia.bib               # Baza bibliograficzna BibTeX
|   `-- main.pdf                       # Skompilowana wersja pracy
`-- scripts/                           # Skrypty obliczeniowe R oraz wygenerowane wyniki
    |-- main_functions.R               # Generatory 4 scenariuszy symulacyjnych i definicje estymatorów
    |-- 01_simulations_experiment.R    # Równoległa pętla symulacji Monte Carlo (M = 10 000)
    |-- 02_aggregate_results.R         # Ocena estymatorów na próbach testowych i agregacja wyników MC
    |-- 03_plots_and_tables.R          # Generowanie wykresów (PDF) i tabel LaTeX z badań symulacyjnych
    |-- 04_real_data_analysis.R        # EDA, walidacja krzyżowa, wykresy ROC/pAUC i tabele dla danych rzeczywistych
    |-- simulation_results/            # Surowe wyniki poszczególnych iteracji MC (48 plików CSV)
    |-- aggregated_results/            # Zagregowane tabele wynikowe (tabela_zbiorcza_exp1.csv, real_data_summary.csv)
    |-- figures/                       # Wygenerowane wykresy w formacie PDF
    `-- tables/                        # Wygenerowane tabele w formacie LaTeX (.tex)
```

---

## Wymagania i instalacja środowiska

Projekt został wykonany w środowisku **R 4.4.1** (szczegółowe informacje o platformie oraz lista zewnętrznych bibliotek z numerami wersji znajdują się w pliku `requirements.txt`).

Aby automatycznie zainstalować wszystkie brakujące pakiety wymienione w `requirements.txt`, należy uruchomić poniższy kod w konsoli R z głównego katalogu repozytorium (`projekt-inzynierski/`):

```r
lines <- readLines("requirements.txt")
pkgs  <- sub("\\s*\\(.*", "", trimws(lines[!grepl("^\\s*(#|$)", lines)]))
to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install)
```

---

## Sposób i kolejność uruchamiania skryptów

Wszystkie skrypty obliczeniowe należy uruchamiać po ustawieniu katalogu roboczego na folder `scripts/` (np. `setwd("scripts")`), ponieważ używają ścieżek względnych (`source("main_functions.R")`, `../data`).

### Etap 1: Badania symulacyjne Monte Carlo

1. **`main_functions.R`** - plik pomocniczy definiujący cztery scenariusze symulacyjne oraz rejestr estymatorów. Nie wymaga osobnego uruchamiania; jest automatycznie wczytywany przez skrypty `01` i `02`.
2. **`01_simulations_experiment.R`** - uruchamia równoległą symulację Monte Carlo (`M = 10 000` powtórzeń dla każdego z 4 modeli i liczebności próby na klasę `n = 20, 40, 80`). Wyniki zapisywane są w `scripts/simulation_results/` (48 plików CSV). Skrypt automatycznie pomija konfiguracje, dla których pliki wynikowe już istnieją.
   *Uwaga:* pełne uruchomienie dla `M = 10 000` jest czasochłonne (wykorzystuje obliczenia równoległe na `detectCores() - 1` rdzeniach). Do szybkiego testu działania można tymczasowo zmniejszyć wartość `M` w skrypcie.
3. **`02_aggregate_results.R`** - generuje niezależne próby testowe (`n_test = 2000` obserwacji na klasę, czyli `4000` na scenariusz), wylicza `pAUC` i pełne `AUC` dla zbieżnych iteracji z `simulation_results/` oraz zapisuje podsumowanie (`mean`, `sd`, `MCSE`, odsetek zbieżności, średni czas) do pliku `scripts/aggregated_results/tabela_zbiorcza_exp1.csv`.
4. **`03_plots_and_tables.R`** - wczytuje `tabela_zbiorcza_exp1.csv` i generuje:
   - wykresy symulacyjne w `scripts/figures/`: `fig_exp1_pauc.pdf`, `fig_exp1_auc.pdf`, `fig_exp1_time.pdf`,
   - cztery tabele LaTeX w `scripts/tables/`: `tab_exp1_case1.tex` - `tab_exp1_case4.tex`.

### Etap 2: Analiza danych rzeczywistych

5. **`04_real_data_analysis.R`** - niezależny skrypt realizujący kompletny potok analizy dla trzech zbiorów z folderu `data/`:
   - wstępną diagnostykę danych (EDA: braki danych, korelacje, wartości skrajne, skośność i porównanie odchyleń standardowych w klasach),
   - walidację krzyżową (ze standaryzacją Z-score wyznaczaną wyłącznie na części uczącej w każdym podziale):
     - *Breast Tissue* (`n = 106`, `d = 7`): stratyfikowana 5-krotna CV,
     - *Parkinson's Disease* (`n = 195`, `d = 6`, 32 osoby): stratyfikowana grupowa 4-krotna CV na poziomie pacjenta,
     - *Polish Companies Bankruptcy - 5. rok* (`n = 5888`, `d = 6`): stratyfikowana 5-krotna CV z winsoryzacją `1%-99%` wyznaczaną wewnątrz części uczących,
   - eksport wyników do `scripts/aggregated_results/real_data_summary.csv`, sześciu wykresów ROC/pAUC (`fig_real_*_roc.pdf`, `fig_real_*_pauc.pdf`) do `scripts/figures/` oraz trzech tabel LaTeX (`tab_real_*.tex`) do `scripts/tables/`.



### Etap 3: Kompilacja dokumentu LaTeX

Gotową pracę (`project/main.pdf`) można wygenerować, otwierając plik `project/main.tex` w wybranym edytorze LaTeX (np. TeXstudio, TeXworks lub Overleaf) i uruchamiając kompilację do PDF. Dokument automatycznie korzysta z pliku bibliografii `project/bibliografia.bib` oraz z tabel i wykresów wygenerowanych wcześniej w katalogach `scripts/tables/` i `scripts/figures/`.

---

## Parametry obliczeń i odtwarzalność wyników

- **Próg częściowego pola ROC:** `u = 0.1` (`FPR` w przedziale `[0; 0,1]`, swoistość `[0,9; 1,0]`)
- **Liczba powtórzeń Monte Carlo:** `M = 10 000` (dla każdego modelu i `n = 20, 40, 80`, wymiar `d = 4`)
- **Próby testowe (MC):** `n_test = 2000` na klasę (`4000` obserwacji na scenariusz)
- **Powtarzalność losowań (ziarna generatora liczb losowych):**
  - generowanie prób uczących w symulacjach Monte Carlo (`01_simulations_experiment.R`): osobne, stałe ziarno `1000 + i` dla każdej iteracji `i = 1, ..., 10000` (z obsługą generatora w obliczeniach równoległych: `future.seed = TRUE`),
  - generowanie stałych prób testowych do oceny symulacji (`02_aggregate_results.R`): `seed = 99999`,
  - losowy podział zbiorów w walidacji krzyżowej (`04_real_data_analysis.R`): `seed = 2026` (wspólne dla wszystkich trzech zbiorów danych).
- **Obliczenia równoległe:** skrypty `01` i `02` wykorzystują pakiet `future` z liczbą wątków równą `liczba rdzeni - 1` (`plan(multisession)`).
- **Parametry estymatorów:**
  - `pAUC_ALG1`: siatka 100 wartości parametru `alpha` z przedziału `[-1, 1]` (4 warianty macierzy kowariancji na punkt siatki),
  - `pAUC_ALG2`: maksymalnie 100 iteracji, kryterium zbieżności `max|beta_new - beta_curr| < 0.001`,
  - `AUC_EMPIRICAL`: Nelder-Mead, `maxit = 500` (symulacje) oraz `maxit = 1000` (dane rzeczywiste).
- **Wersja kodu i środowisko:** R 4.4.1; szczegółowe wersje bibliotek w `requirements.txt`.
````