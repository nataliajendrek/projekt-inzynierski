# 02_aggregate_results.R
# Agregacja wyników Monte Carlo z oceną na próbie testowej

# Wymagane pakiety
library(dplyr)
library(pROC)
library(future.apply)

# Wczytanie generatorów danych z main_functions.R
source("main_functions.R")

# 1. Konfiguracja
katalog_wejsciowy <- "simulation_results"
katalog_wyjsciowy <- "aggregated_results"
dir.create(katalog_wyjsciowy, showWarnings = FALSE, recursive = TRUE)

n_test <- 2000  # 2000 zdrowych + 2000 chorych = 4000 pacjentów w próbie testowej
u_pauc <- 0.1   # Zakres FPR [0, 0.1], czyli specyficzność [0.9, 1.0]

# 2. Wygenerowanie stałych prób testowych dla każdego z 4 modeli 
message("Generowanie niezależnych prób testowych...")
set.seed(99999)
proby_testowe <- list(
  case1                = generuj_dane_case1(n_test),
  nierowne_kowariancje = generuj_dane_nierowne_kowariancje(n_test),
  lognormalne          = generuj_dane_lognormalne(n_test),
  ciezkie_ogony        = generuj_dane_ciezkie_ogony(n_test)
)

# 3. Funkcja przetwarzająca jeden plik CSV
przetworz_plik <- function(sciezka_pliku, proby_testowe, u_pauc) {
  df <- read.csv(sciezka_pliku, stringsAsFactors = FALSE)
  model_name <- df$model[1]
  dane_test <- proby_testowe[[model_name]]
  
  X_test <- as.matrix(dane_test[dane_test$status == 0, 1:4])
  Y_test <- as.matrix(dane_test[dane_test$status == 1, 1:4])
  
  M_total <- nrow(df)
  pauc_vec <- rep(NA_real_, M_total)
  auc_vec  <- rep(NA_real_, M_total)
  
  # Liczymy pAUC i AUC tylko dla zbieżnych iteracji
  idx_zbiezne <- which(df$zbiezny == TRUE)
  
  for (i in idx_zbiezne) {
    beta <- c(df$est_V1[i], df$est_V2[i], df$est_V3[i], df$est_V4[i])
    if (any(!is.finite(beta))) next
    
    roc_obj <- roc(
      controls  = as.vector(X_test %*% beta),
      cases     = as.vector(Y_test %*% beta),
      direction = "<",
      quiet     = TRUE
    )
    
    auc_vec[i]  <- as.numeric(auc(roc_obj))
    pauc_vec[i] <- as.numeric(auc(roc_obj, partial.auc = c(1, 1 - u_pauc)))
  }
  
  # Agregacja dla tego scenariusza (model x n x metoda)
  n_valid <- sum(!is.na(pauc_vec))
  
  data.frame(
    model          = model_name,
    n              = df$n[1],
    metoda         = df$metoda[1],
    M_ogolem       = M_total,
    M_zbiezne      = sum(df$zbiezny, na.rm = TRUE),
    zbieznosc_proc = round(100 * mean(df$zbiezny, na.rm = TRUE), 2),
    sredni_czas_s  = round(mean(df$czas, na.rm = TRUE), 4),
    
    # Główne miary jakości klasyfikacji na próbie testowej
    mean_pAUC      = mean(pauc_vec, na.rm = TRUE),
    sd_pAUC        = sd(pauc_vec, na.rm = TRUE),
    MCSE_pAUC      = sd(pauc_vec, na.rm = TRUE) / sqrt(n_valid),
    
    mean_AUC       = mean(auc_vec, na.rm = TRUE),
    sd_AUC         = sd(auc_vec, na.rm = TRUE),
    MCSE_AUC       = sd(auc_vec, na.rm = TRUE) / sqrt(n_valid),
    
    stringsAsFactors = FALSE
  )
}

# 4. Równoległe przetworzenie wszystkich plików CSV
pliki <- list.files(katalog_wejsciowy, pattern = "\\.csv$", full.names = TRUE)

if (length(pliki) == 0) {
  stop("Brak plików CSV w folderze 'simulation_results'!")
}

message(sprintf("Przetwarzanie %d plików CSV na próbie testowej (n_test = %d)...", length(pliki), n_test))
plan(multisession, workers = max(1, parallel::detectCores() - 1))

wyniki_lista <- future_lapply(
  pliki,
  function(f) przetworz_plik(f, proby_testowe, u_pauc),
  future.packages = c("pROC")
)

tabela_zbiorcza <- do.call(rbind, wyniki_lista) %>%
  arrange(model, n, metoda)

# 5. Zapis tabeli zbiorczej
plik_wyjsciowy <- file.path(katalog_wyjsciowy, "tabela_zbiorcza_exp1.csv")
write.csv(tabela_zbiorcza, plik_wyjsciowy, row.names = FALSE)

message(sprintf("Tabela zbiorcza zapisana w: %s", plik_wyjsciowy))
print(tabela_zbiorcza[, c("model", "n", "metoda", "zbieznosc_proc", "mean_pAUC", "MCSE_pAUC", "mean_AUC", "sredni_czas_s")])
