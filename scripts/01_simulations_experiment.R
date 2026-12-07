# 01_simulations_experiment.R

# Wymagane pakiety
library(future.apply)

# Wczytanie funkcji głównych i rejestru estymatorów
source("main_functions.R")

# 1. Konfiguracja symulacji
M <- 10000 
katalog_wynikow <- "simulation_results"
dir.create(katalog_wynikow, showWarnings = FALSE, recursive = TRUE)

# Definicja siatki scenariuszy
wartosci_n <- c(20, 40, 80)
modele <- c("case1", "nierowne_kowariancje", "lognormalne", "ciezkie_ogony")
metody <- names(ESTYMATORY)

# Funkcja generująca nazwę pliku
plik_scenariusza <- function(katalog, model, metoda, n) {
  file.path(katalog, sprintf("model=%s_metoda=%s_n=%d.csv", model, metoda, n))
}

# 2. Pojedyncza iteracja
jedna_iteracja <- function(i, model, n) {
  # Reprodukowalne ziarno zależące od numeru iteracji
  ziarno <- 1000 + i
  set.seed(ziarno)
  
  if (model == "case1") {
    dane <- generuj_dane_case1(n)
  } else if (model == "nierowne_kowariancje") {
    dane <- generuj_dane_nierowne_kowariancje(n)
  } else if (model == "lognormalne") {
    dane <- generuj_dane_lognormalne(n)
  } else if (model == "ciezkie_ogony") {
    dane <- generuj_dane_ciezkie_ogony(n)
  }
  
  wyniki_iteracji <- list()
  
  # Przejście przez wszystkie zdefiniowane metody
  for (nazwa_metody in names(ESTYMATORY)) {
    t0 <- Sys.time()
    
    # Wykrywanie błędów niezbieżności
    wynik_metody <- tryCatch({
      e <- ESTYMATORY[[nazwa_metody]](dane)
      list(est_V1 = e$est[1], est_V2 = e$est[2], est_V3 = e$est[3], est_V4 = e$est[4], 
           zbiezny = e$zbiezny, blad = NA_character_)
    }, error = function(err) {
      list(est_V1 = NA_real_, est_V2 = NA_real_, est_V3 = NA_real_, est_V4 = NA_real_, 
           zbiezny = FALSE, blad = conditionMessage(err))
    })
    
    czas_wykonania <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    
    wyniki_iteracji[[nazwa_metody]] <- data.frame(
      iteracja = i,
      ziarno = ziarno,
      model = model,
      metoda = nazwa_metody,
      n = n,
      est_V1 = wynik_metody$est_V1,
      est_V2 = wynik_metody$est_V2,
      est_V3 = wynik_metody$est_V3,
      est_V4 = wynik_metody$est_V4,
      zbiezny = wynik_metody$zbiezny,
      blad = wynik_metody$blad,
      czas = czas_wykonania,
      stringsAsFactors = FALSE
    )
  }
  
  return(do.call(rbind, wyniki_iteracji))
}

# 3. Uruchomienie symulacji Monte Carlo (obliczenia równoległe)
plan(multisession, workers = parallel::detectCores() - 1)

for (model in modele) {
  for (n in wartosci_n) {
    
    # Sprawdzenie czy wszystkie CSV już istnieją
    pliki_docelowe <- sapply(metody, function(m) plik_scenariusza(katalog_wynikow, model, m, n))
    if (all(file.exists(pliki_docelowe))) {
      message(sprintf("Pomijam (juz policzone): model=%s, n=%d", model, n))
      next
    }
    
    message(sprintf("Liczenie: model=%s, n=%d (M=%d) ...", model, n, M))
    
    wyniki_scenariusza <- future_lapply(
      seq_len(M),
      function(i) jedna_iteracja(i, model, n),
      future.seed = TRUE, 
      future.packages = c("MASS", "pROC")
    )
    
    pelne_wyniki <- do.call(rbind, wyniki_scenariusza)
    
    # Rozdzielenie i zapis wyników
    for (nazwa_metody in metody) {
      f <- plik_scenariusza(katalog_wynikow, model, nazwa_metody, n)
      dane_do_zapisu <- pelne_wyniki[pelne_wyniki$metoda == nazwa_metody, ]
      write.csv(dane_do_zapisu, f, row.names = FALSE)
    }
  }
}

message("Symulacja zakończona pomyślnie. Pliki CSV znajdują się w folderze 'simulation_results'.")