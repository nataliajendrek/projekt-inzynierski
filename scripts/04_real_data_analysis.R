# 04_real_data_analysis.R
# Analiza rzeczywistych danych biomedycznych i finansowych ze stratyfikowaną / grupową walidacją krzyżową

# Wymagane pakiety
library(dplyr)
library(pROC)
library(ggplot2)

# 1. Ścieżki i katalogi
data_dir    <- "../data"
agg_dir     <- "aggregated_results"
figures_dir <- "figures"
tables_dir  <- "tables"

dir.create(agg_dir,     showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tables_dir,  showWarnings = FALSE, recursive = TRUE)

u_pauc <- 0.1  # FPR w [0; 0,1]


# 2. Uogólnione estymatory (działają dla dowolnej liczby predyktorów d)

ESTIMATORS_GEN <- list(
  
  LOGIT = function(df) {
    model <- suppressWarnings(glm(status ~ ., data = df, family = binomial))
    coefs <- coef(model)[-1]
    coefs[is.na(coefs)] <- 0
    list(est = unname(coefs / max(abs(coefs))), converged = model$converged)
  },
  
  AUC_EMPIRICAL = function(df) {
    feat_cols <- setdiff(names(df), "status")
    X_mat <- as.matrix(df[df$status == 0, feat_cols, drop = FALSE])
    Y_mat <- as.matrix(df[df$status == 1, feat_cols, drop = FALSE])
    
    obj_auc <- function(beta) {
      roc_obj <- roc(controls = as.vector(X_mat %*% beta),
                     cases    = as.vector(Y_mat %*% beta),
                     direction = "<", quiet = TRUE)
      -as.numeric(auc(roc_obj))
    }
    
    start_beta <- coef(suppressWarnings(glm(status ~ ., data = df, family = binomial)))[-1]
    start_beta[is.na(start_beta)] <- 0.1
    
    opt <- optim(par = start_beta, fn = obj_auc, method = "Nelder-Mead", control = list(maxit = 1000))
    list(est = unname(opt$par / max(abs(opt$par))), converged = (opt$convergence == 0))
  },
  
  pAUC_ALG1 = function(df, u = 0.1) {
    feat_cols <- setdiff(names(df), "status")
    X_mat <- as.matrix(df[df$status == 0, feat_cols, drop = FALSE])
    Y_mat <- as.matrix(df[df$status == 1, feat_cols, drop = FALSE])
    diff_mu <- colMeans(Y_mat) - colMeans(X_mat)
    S_x <- cov(X_mat); S_y <- cov(Y_mat)
    
    alphas <- seq(-1, 1, length.out = 100)
    best_pauc <- -Inf
    best_beta <- rep(1, length(feat_cols))
    converged <- FALSE
    
    for (a in alphas) {
      mats <- list(a * S_x + S_y, a * S_x - S_y, a * S_y + S_x, a * S_y - S_x)
      for (mat in mats) {
        try({
          beta_cand <- as.vector(solve(mat) %*% diff_mu)
          beta_cand <- beta_cand / max(abs(beta_cand))
          
          roc_obj <- roc(controls = as.vector(X_mat %*% beta_cand),
                         cases    = as.vector(Y_mat %*% beta_cand),
                         direction = "<", quiet = TRUE)
          pauc_val <- as.numeric(auc(roc_obj, partial.auc = c(1, 1 - u)))
          
          if (pauc_val > best_pauc) {
            best_pauc <- pauc_val
            best_beta <- beta_cand
            converged <- TRUE
          }
        }, silent = TRUE)
      }
    }
    list(est = as.vector(best_beta), converged = converged)
  },
  
  pAUC_ALG2 = function(df, u = 0.1) {
    feat_cols <- setdiff(names(df), "status")
    X_mat <- as.matrix(df[df$status == 0, feat_cols, drop = FALSE])
    Y_mat <- as.matrix(df[df$status == 1, feat_cols, drop = FALSE])
    diff_mu <- colMeans(Y_mat) - colMeans(X_mat)
    S_x <- cov(X_mat); S_y <- cov(Y_mat)
    
    beta_curr <- coef(suppressWarnings(glm(status ~ ., data = df, family = binomial)))[-1]
    beta_curr[is.na(beta_curr)] <- 0.1
    beta_curr <- beta_curr / max(abs(beta_curr))
    
    converged <- FALSE
    for (i in 1:100) {
      num1    <- as.numeric(sum(beta_curr * diff_mu))
      var_x   <- as.numeric(t(beta_curr) %*% S_x %*% beta_curr)
      var_y   <- as.numeric(t(beta_curr) %*% S_y %*% beta_curr)
      var_sum <- as.numeric(t(beta_curr) %*% (S_x + S_y) %*% beta_curr)
      
      if (var_x <= 1e-8 || var_y <= 1e-8 || var_sum <= 1e-8) break
      
      sigma2 <- var_y / var_sum
      sigma  <- sqrt(sigma2)
      v      <- (num1 * sqrt(var_x)) / var_sum
      z_u    <- qnorm(1 - u)
      
      c1 <- sqrt(2 * pi) * sigma * pnorm((v - z_u) / sigma)
      c2 <- sigma2 * exp(-((z_u - v)^2) / (2 * sigma2)) / (sqrt(var_x) * var_y)
      
      w1 <- c1 * (num1 / (sqrt(var_x) + sqrt(var_y))) + c2 * var_y
      w2 <- c1 * (num1 / (sqrt(var_x) + sqrt(var_y))) - c2 * var_x
      
      mat <- w1 * S_x + w2 * S_y
      beta_new <- tryCatch(as.vector(solve(mat) %*% diff_mu), error = function(e) NULL)
      if (is.null(beta_new) || any(!is.finite(beta_new))) break
      
      beta_new <- beta_new / max(abs(beta_new))
      if (max(abs(beta_new - beta_curr)) < 0.001) {
        converged <- TRUE
        beta_curr <- beta_new
        break
      }
      beta_curr <- beta_new
    }
    list(est = as.vector(beta_curr), converged = converged)
  }
)



# 3. Wczytanie, wstępna analiza eksploracyjna (EDA) i przetworzenie danych


# Funkcje pomocnicze do podstawowych statystyk opisowych
calc_skewness <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  if (n < 3 || s == 0) return(NA_real_)
  (n / ((n - 1) * (n - 2))) * sum(((x - m) / s)^3)
}

summarize_eda <- function(df, dataset_name) {
  feat_cols <- setdiff(names(df), "status")
  do.call(rbind, lapply(feat_cols, function(col) {
    x  <- df[[col]]
    x0 <- x[df$status == 0]
    x1 <- x[df$status == 1]
    data.frame(
      dataset  = dataset_name,
      feature  = col,
      mean     = mean(x),
      median   = median(x),
      skewness = calc_skewness(x),
      sd_0     = sd(x0),
      sd_1     = sd(x1),
      sd_ratio = sd(x0) / sd(x1),
      stringsAsFactors = FALSE
    )
  }))
}

# 3.1. Zbiór 1: Breast Tissue (rak piersi vs tkanki łagodne/zdrowe)

bt_raw <- read.csv(file.path(data_dir, "Breast_Tissue.csv"), stringsAsFactors = FALSE)

cat("Wymiary surowego zbioru:", nrow(bt_raw), "x", ncol(bt_raw), "\n")
cat("Liczba braków (NA):", sum(is.na(bt_raw)), "\n")
cat("Rozkład oryginalnych 6 klas:\n")
print(table(bt_raw$Class))
print(summary(bt_raw))

# Sprawdzenie współliniowości wszystkich cech
bt_cor <- cor(bt_raw[, sapply(bt_raw, is.numeric)], use = "complete.obs")
cat("Macierz korelacji cech surowych:\n")
print(round(bt_cor, 3))
# zmienne P i I0 oraz DR i DA są silnie skorelowane

# Przetworzenie: podział na dwie klasy (car vs reszta) i usunięcie współliniowych P oraz DR
bt_df <- bt_raw %>%
  mutate(status = ifelse(Class == "car", 1, 0)) %>%
  select(I0, PA500, HFS, DA, Area, A.DA, Max.IP, status)

cat("Liczebność klas binarnych po przetworzeniu (0 vs 1):\n")
print(table(bt_df$status))



# 3.2. Zbiór 2: Parkinson's Disease

pd_raw <- read.csv(file.path(data_dir, "Parkinsons_Disease.csv"), check.names = FALSE, stringsAsFactors = FALSE)

cat("Wymiary surowego zbioru:", nrow(pd_raw), "x", ncol(pd_raw), "\n")
cat("Liczba braków (NA):", sum(is.na(pd_raw)), "\n")

# Wyodrębnienie identyfikatora pacjenta
pd_patient_id <- sub("_[^_]+$", "", pd_raw$name)
pd_patients <- data.frame(patient = pd_patient_id, status = pd_raw$status) %>%
  distinct()
cat("Liczba unikalnych pacjentów wg klasy (0 vs 1):\n")
print(table(pd_patients$status))
cat("Rozkład liczby nagrań na jednego pacjenta:\n")
print(table(table(pd_patient_id)))

# Sprawdzenie współliniowości 22 cech akustycznych
pd_num_raw <- pd_raw[, setdiff(names(pd_raw), c("name", "status"))]
pd_cor_raw <- cor(pd_num_raw)
cat("Liczba wyjściowych cech akustycznych:", ncol(pd_num_raw), "\n")
cat("Liczba par cech o |r| > 0,9 w pełnym zbiorze:", sum(abs(pd_cor_raw[upper.tri(pd_cor_raw)]) > 0.9), "\n")

# Wypisanie silnie skorelowanych par
high_cor_pd <- which(abs(pd_cor_raw) > 0.9 & upper.tri(pd_cor_raw), arr.ind = TRUE)
high_cor_pd_df <- data.frame(
  var1 = rownames(pd_cor_raw)[high_cor_pd[, 1]],
  var2 = colnames(pd_cor_raw)[high_cor_pd[, 2]],
  r    = round(pd_cor_raw[high_cor_pd], 3)
)
high_cor_pd_df <- high_cor_pd_df[order(-abs(high_cor_pd_df$r)), ]
cat("Najsilniej skorelowane pary cech (|r| > 0,9):\n")
print(high_cor_pd_df, row.names = FALSE)

# Grupy tematyczne 22 wyjściowych cech akustycznych i maksymalna korelacja wewnątrz grup
pd_groups <- list(
  czestotliwosc = c("MDVP:Fo(Hz)", "MDVP:Fhi(Hz)", "MDVP:Flo(Hz)"),
  jitter        = c("MDVP:Jitter(%)", "MDVP:Jitter(Abs)", "MDVP:RAP", "MDVP:PPQ", "Jitter:DDP"),
  shimmer       = c("MDVP:Shimmer", "MDVP:Shimmer(dB)", "Shimmer:APQ3", "Shimmer:APQ5", "MDVP:APQ", "Shimmer:DDA"),
  szum_ton      = c("NHR", "HNR"),
  nieliniowe    = c("RPDE", "DFA", "spread1", "spread2", "D2", "PPE")
)
cat("Liczba cech i maksymalne |r| wewnątrz grup tematycznych:\n")
for (g in names(pd_groups)) {
  sub_cor <- pd_cor_raw[pd_groups[[g]], pd_groups[[g]]]
  cat(sprintf("  %-14s: %d cech, max |r| = %.3f\n",
              g, length(pd_groups[[g]]), max(abs(sub_cor[upper.tri(sub_cor)]))))
}

# Wybór 6 reprezentatywnych cech bez użycia zmiennej celu (status):
# po jednym podstawowym wskaźniku z grup klasycznych (Fo, Jitter, Shimmer, HNR)
# oraz dwie różne miary nieliniowe
pd_df <- data.frame(
  Fo      = pd_raw[["MDVP:Fo(Hz)"]],
  Jitter  = pd_raw[["MDVP:Jitter(%)"]],
  Shimmer = pd_raw[["MDVP:Shimmer"]],
  HNR     = pd_raw[["HNR"]],
  RPDE    = pd_raw[["RPDE"]],
  PPE     = pd_raw[["PPE"]],
  status  = pd_raw[["status"]]
)

# Weryfikacja poprawy uwarunkowania po selekcji 6 cech
pd_cor_sel <- cor(pd_df[, setdiff(names(pd_df), "status")])
cat("Po selekcji 6 cech -> par o |r| > 0,9:",
    sum(abs(pd_cor_sel[upper.tri(pd_cor_sel)]) > 0.9),
    "| max |r|:", round(max(abs(pd_cor_sel[upper.tri(pd_cor_sel)])), 3),"\n")


cat("Liczebność klas binarnych po przetworzeniu (0 vs 1):\n")
print(table(pd_df$status))
print(summary(pd_df))
cat("Macierz korelacji 6 wybranych predyktorów:\n")
print(round(cor(pd_df[, setdiff(names(pd_df), "status")]), 3))


# 3.3. Zbiór 3: Polish Companies Bankruptcy (format ARFF, 5. rok)

pb_raw <- read.csv(
  file.path(data_dir, "Polish_Companies_Bankruptcy.csv"),
  skip = 69, header = FALSE, na.strings = "?", stringsAsFactors = FALSE
)
colnames(pb_raw) <- c(paste0("Attr", 1:64), "status")

cat("Wymiary surowego zbioru:", nrow(pb_raw), "x", ncol(pb_raw), "\n")
cat("Rozkład klas przed czyszczeniem (0 vs 1):\n")
print(table(pb_raw$status))
cat("Łączna liczba braków (NA) w całym zbiorze:", sum(is.na(pb_raw)),
    "w", sum(!complete.cases(pb_raw)), "wierszach\n")

# Diagnostyka wszystkich cech przed selekcją
pb_num_all <- pb_raw[, paste0("Attr", 1:64)]

# 1) Skala braków danych
pb_cc_idx <- complete.cases(pb_raw)
cat("Obserwacje kompletne dla wszystkich 64 cech:", sum(pb_cc_idx), "z", nrow(pb_raw),
    sprintf("(%.1f%%)\n", 100 * mean(pb_cc_idx)))
cat("Liczba bankrutów w pełnych przypadkach (64 cechy):",
    sum(pb_raw$status[pb_cc_idx] == 1), "z", sum(pb_raw$status == 1), "\n")
cat("Zmienne z największą liczbą braków (NA):\n")
print(head(sort(colSums(is.na(pb_num_all)), decreasing = TRUE), 10))
# Pozostawienie wszystkich 64 cech i na.omit() drastycznie redukuje próbę

# 2) Współliniowość w pełnym zbiorze
pb_cor_all <- cor(pb_num_all, use = "pairwise.complete.obs", method = "spearman")
cat("Liczba par cech o |r_Spearman| > 0,9 wśród 64 zmiennych:",
    sum(abs(pb_cor_all[upper.tri(pb_cor_all)]) > 0.9, na.rm = TRUE), "\n")
cat("Wskaźnik uwarunkowania kappa macierzy korelacji (64 cechy, przypadki kompletne):",
    sprintf("%.2e", kappa(cor(pb_num_all[pb_cc_idx, ]))), "\n")

# Wybór a priori d = 6 klasycznych wskaźników finansowych:
# - rentowność:  Attr1 (zysk netto / aktywa), Attr6 (zyski zatrzymane / aktywa), Attr7 (EBIT / aktywa)
# - zadłużenie:  Attr2 (zobowiązania ogółem / aktywa)
# - płynność:    Attr3 (kapitał obrotowy / aktywa), Attr4 (aktywa obrotowe / zob. krótkoterminowe)
# Kryteria wyboru: interpretowalność ekonomiczna (Attr3, Attr6, Attr7 odpowiadają
# modelowi dyskryminacyjnemu Altmana).

pb_sel_cols <- c("Attr1", "Attr2", "Attr3", "Attr4", "Attr6", "Attr7")

# Weryfikacja braków danych w 6 wybranych wskaźnikach finansowych przed usunięciem NA
cat("Braki danych (NA) w 6 wybranych wskaźnikach:\n")
print(colSums(is.na(pb_raw[, c(pb_sel_cols, "status")])))
cat("Łączna liczba brakujących komórek w wybranych cechach:",
    sum(is.na(pb_raw[, c(pb_sel_cols, "status")])), "\n")

# Wybór 6 wskaźników i usunięcie wierszy z brakami
pb_df <- pb_raw %>%
  select(all_of(pb_sel_cols), status) %>%
  na.omit()

cat("Liczba usuniętych wierszy:", nrow(pb_raw) - nrow(pb_df), "\n")
cat("Liczba obserwacji po czyszczeniu:", nrow(pb_df), "\n")
cat("Liczebność klas binarnych po czyszczeniu (0 vs 1):\n")
print(table(pb_df$status))
print(summary(pb_df))

# Diagnostyka wartości skrajnych
pb_ranges <- do.call(rbind, lapply(pb_sel_cols, function(col) {
  x  <- pb_df[[col]]
  qs <- quantile(x, probs = c(0.01, 0.99))
  data.frame(
    feature = col,
    min = min(x), q01 = qs[1], median = median(x), q99 = qs[2], max = max(x)
  )
}))
cat("Zakresy i kwantyle (1%–99%):\n")
print(pb_ranges, digits = 3, row.names = FALSE)
# Z tabeli widać skrajną różnicę między typowymi firmami a pojedynczymi skrajnościami:
# 98% obserwacji (między q01 a q99) ma normalne, umiarkowane wartości, natomiast
# skrajne 1% danych potrafi odstawać kilkaset razy bardziej. 
# Bez ograniczenia tych skrajności kilka firm całkowicie zniekształciłoby średnią,
# odchylenie standardowe oraz macierz kowariancji. Winsoryzacja 1%-99%
# przycina więc wartości poniżej q01 i powyżej q99 do tych progów.

# Podgląd statystyk opisowych oraz korelacji po winsoryzacji 1%–99%
pb_df_wins <- pb_df
for (col in pb_sel_cols) {
  qs <- quantile(pb_df_wins[[col]], probs = c(0.01, 0.99))
  pb_df_wins[[col]] <- pmin(pmax(pb_df_wins[[col]], qs[1]), qs[2])
}
cat("Statystyki opisowe Polish Bankruptcy PO winsoryzacji 1%–99%:\n")
print(summarize_eda(pb_df_wins, "Polish Bankruptcy (winsorized)"), digits = 3)
cat("Macierz korelacji 6 wskaźników PO winsoryzacji 1%–99%:\n")
print(round(cor(pb_df_wins[, pb_sel_cols]), 3))


# 3.4. Zbiorcze zestawienie statystyk opisowych (skośność i SD w klasach)

eda_summary <- rbind(
  summarize_eda(bt_df, "Breast Tissue"),
  summarize_eda(pd_df, "Parkinson's Disease"),
  summarize_eda(pb_df, "Polish Companies Bankruptcy")
)

cat("ZBIORCZE EDA (skośność i porównanie SD między klasami")
print(eda_summary, digits = 3)


# 4. Funkcje do walidacji krzyżowej (stratyfikowanej i grupowej)

make_stratified_folds <- function(y, k = 5, seed = 2026) {
  set.seed(seed)
  folds <- integer(length(y))
  for (cls in unique(y)) {
    idx <- sample(which(y == cls))
    folds[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  folds
}

make_stratified_group_folds <- function(y, groups, k = 4, seed = 2026) {
  set.seed(seed)
  grp_df <- data.frame(group = groups, y = y) %>%
    group_by(group) %>%
    summarise(y = first(y), .groups = "drop")
  
  grp_df$fold <- make_stratified_folds(grp_df$y, k = k, seed = seed)
  grp_df$fold[match(groups, grp_df$group)]
}

evaluate_dataset <- function(df, dataset_name, folds, winsorize = FALSE, u = 0.1) {
  feat_cols <- setdiff(names(df), "status")
  k <- max(folds)
  
  fold_results <- list()
  oof_list     <- list()
  
  for (method_name in names(ESTIMATORS_GEN)) {
    oof_scores <- rep(NA_real_, nrow(df))
    
    for (f in seq_len(k)) {
      train_idx <- which(folds != f)
      test_idx  <- which(folds == f)
      
      train_df <- df[train_idx, , drop = FALSE]
      test_df  <- df[test_idx,  , drop = FALSE]
      
      # 1. Winsoryzacja (1%–99%) wyznaczana wyłącznie na części uczącej
      if (winsorize) {
        for (col in feat_cols) {
          qs <- quantile(train_df[[col]], probs = c(0.01, 0.99), na.rm = TRUE)
          train_df[[col]] <- pmin(pmax(train_df[[col]], qs[1]), qs[2])
          test_df[[col]]  <- pmin(pmax(test_df[[col]],  qs[1]), qs[2])
        }
      }
      
      # 2. Standaryzacja Z-score wyznaczana wyłącznie na części uczącej
      for (col in feat_cols) {
        mu <- mean(train_df[[col]])
        sd_val <- sd(train_df[[col]])
        if (sd_val == 0) sd_val <- 1
        train_df[[col]] <- (train_df[[col]] - mu) / sd_val
        test_df[[col]]  <- (test_df[[col]]  - mu) / sd_val
      }
      
      # 3. Dopasowanie estymatora i ocena na części testowej
      t0 <- Sys.time()
      fit <- tryCatch(
        ESTIMATORS_GEN[[method_name]](train_df),
        error = function(e) list(est = rep(NA_real_, length(feat_cols)), converged = FALSE)
      )
      elapsed_ms <- as.numeric(difftime(Sys.time(), t0, units = "secs")) * 1000
      
      if (all(is.finite(fit$est))) {
        X_test <- as.matrix(test_df[, feat_cols, drop = FALSE])
        scores <- as.vector(X_test %*% fit$est)
        oof_scores[test_idx] <- scores
        
        roc_obj <- roc(response = test_df$status, predictor = scores,
                       levels = c(0, 1), direction = "<", quiet = TRUE)
        auc_val  <- as.numeric(auc(roc_obj))
        pauc_val <- as.numeric(auc(roc_obj, partial.auc = c(1, 1 - u)))
      } else {
        auc_val  <- NA_real_
        pauc_val <- NA_real_
      }
      
      fold_results[[length(fold_results) + 1]] <- data.frame(
        dataset   = dataset_name,
        method    = method_name,
        fold      = f,
        pAUC      = pauc_val,
        AUC       = auc_val,
        converged = fit$converged,
        time_ms   = elapsed_ms,
        stringsAsFactors = FALSE
      )
    }
    
    # Zbudowanie danych do gładkiej krzywej ROC z predykcji poza próbą (OOF)
    valid <- !is.na(oof_scores)
    roc_oof <- roc(response = df$status[valid], predictor = oof_scores[valid],
                   levels = c(0, 1), direction = "<", quiet = TRUE)
    
    oof_list[[method_name]] <- data.frame(
      dataset = dataset_name,
      method  = method_name,
      fpr     = 1 - roc_oof$specificities,
      tpr     = roc_oof$sensitivities,
      stringsAsFactors = FALSE
    )
  }
  
  list(
    folds = do.call(rbind, fold_results),
    roc   = do.call(rbind, oof_list)
  )
}


# 5. Przeprowadzenie walidacji krzyżowej dla wszystkich zbiorów danych

message("Ocena zbioru Breast Tissue (stratyfikowana 5-krotna CV)...")
res_bt <- evaluate_dataset(
  bt_df, "Breast Tissue (n=106, d=7)",
  folds = make_stratified_folds(bt_df$status, k = 5, seed = 2026),
  winsorize = FALSE, u = u_pauc
)

message("Ocena zbioru Parkinson's Disease (stratyfikowana grupowa 4-krotna CV)...")
res_pd <- evaluate_dataset(
  pd_df, "Parkinson's Disease (n=195, d=6)",
  folds = make_stratified_group_folds(pd_df$status, pd_patient_id, k = 4, seed = 2026),
  winsorize = FALSE, u = u_pauc
)

message("Ocena zbioru Polish Companies Bankruptcy (stratyfikowana 5-krotna CV + winsoryzacja)...")
res_pb <- evaluate_dataset(
  pb_df, "Polish Bankruptcy 5yr (n=5888, d=6)",
  folds = make_stratified_folds(pb_df$status, k = 5, seed = 2026),
  winsorize = TRUE, u = u_pauc
)

all_folds <- rbind(res_bt$folds, res_pd$folds, res_pb$folds)
all_roc   <- rbind(res_bt$roc,   res_pd$roc,   res_pb$roc)


# 6. Agregacja wyników i zapis do csv


method_levels <- c("LOGIT", "AUC_EMPIRICAL", "pAUC_ALG1", "pAUC_ALG2")
dataset_levels <- c(
  "Breast Tissue (n=106, d=7)",
  "Parkinson's Disease (n=195, d=6)",
  "Polish Bankruptcy 5yr (n=5888, d=6)"
)

summary_real <- all_folds %>%
  mutate(
    dataset = factor(dataset, levels = dataset_levels),
    method  = factor(method,  levels = method_levels)
  ) %>%
  group_by(dataset, method) %>%
  summarise(
    mean_pAUC = mean(pAUC, na.rm = TRUE),
    sd_pAUC   = sd(pAUC, na.rm = TRUE),
    mean_AUC  = mean(AUC, na.rm = TRUE),
    sd_AUC    = sd(AUC, na.rm = TRUE),
    conv_pct  = 100 * mean(converged, na.rm = TRUE),
    time_ms   = mean(time_ms, na.rm = TRUE),
    .groups   = "drop"
  ) %>%
  arrange(dataset, method)

write.csv(summary_real, file.path(agg_dir, "real_data_summary.csv"), row.names = FALSE)
print(as.data.frame(summary_real))


# 7. Generowanie wykresów: 3 pełne krzywe ROC + 3 zbliżenia na obszar pAUC


x_max <- 0.15  # Zakres osi X dla wykresów ze zbliżeniem

dataset_meta <- list(
  breast_tissue = list(
    key  = "Breast Tissue (n=106, d=7)",
    name = "Breast Tissue"
  ),
  parkinsons = list(
    key  = "Parkinson's Disease (n=195, d=6)",
    name = "Parkinson's Disease"
  ),
  bankruptcy = list(
    key  = "Polish Bankruptcy 5yr (n=5888, d=6)",
    name = "Polish Companies Bankruptcy"
  )
)

all_roc <- all_roc %>%
  mutate(method = factor(method, levels = method_levels))

method_colors <- c(
  "LOGIT"         = "darkgreen",
  "AUC_EMPIRICAL" = "darkorange",
  "pAUC_ALG1"     = "darkorchid",
  "pAUC_ALG2"     = "deeppink"
)

method_linetypes <- c(
  "LOGIT"         = "solid",
  "AUC_EMPIRICAL" = "dashed",
  "pAUC_ALG1"     = "dotted",
  "pAUC_ALG2"     = "dotdash"
)

theme_roc <- theme_bw(base_size = 14) +
  theme(
    plot.title       = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title       = element_text(size = 14),
    axis.text        = element_text(size = 13),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 10),
    legend.key.width = unit(0.9, "cm"),
    panel.grid.minor = element_blank()
  )

for (ds_id in names(dataset_meta)) {
  info <- dataset_meta[[ds_id]]
  
  # Uporządkowanie punktów krzywej ROC (zapobiega błędnemu łączeniu remisów FPR na wykresie)
  sub_roc <- all_roc %>%
    filter(dataset == info$key) %>%
    arrange(method, fpr, tpr)
  
  # Pełna krzywa ROC [0, 1]
  p_full <- ggplot(sub_roc, aes(x = fpr, y = tpr, color = method, linetype = method)) +
    annotate("rect", xmin = 0, xmax = u_pauc, ymin = 0, ymax = 1, fill = "grey85", alpha = 0.45) +
    geom_abline(slope = 1, intercept = 0, color = "grey65", linetype = "dotted", linewidth = 0.5) +
    geom_path(linewidth = 0.9) +
    scale_color_manual(values = method_colors) +
    scale_linetype_manual(values = method_linetypes) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title = paste("Krzywe ROC:", info$name),
      x     = "Odsetek fałszywych alarmów (1 - swoistość)",
      y     = "Czułość (TPR)"
    ) +
    theme_roc
  
  ggsave(file.path(figures_dir, sprintf("fig_real_%s_roc.pdf", ds_id)), p_full, width = 6.2, height = 5.4, device = cairo_pdf)
  
  # Zbliżenie na obszar pAUC [0, x_max]
  p_zoom <- ggplot(sub_roc, aes(x = fpr, y = tpr, color = method, linetype = method)) +
    annotate("rect", xmin = 0, xmax = u_pauc, ymin = 0, ymax = 1, fill = "grey85", alpha = 0.45) +
    geom_vline(xintercept = u_pauc, color = "grey45", linetype = "dashed", linewidth = 0.5) +
    geom_abline(slope = 1, intercept = 0, color = "grey65", linetype = "dotted", linewidth = 0.5) +
    geom_path(linewidth = 0.95) +
    scale_color_manual(values = method_colors) +
    scale_linetype_manual(values = method_linetypes) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1)) +
    scale_x_continuous(breaks = seq(0, x_max, by = 0.025)) +
    labs(
      title = paste("Częściowe krzywe ROC:", info$name),
      x     = "Odsetek fałszywych alarmów (1 - swoistość)",
      y     = "Czułość (TPR)"
    ) +
    theme_roc
  
  ggsave(file.path(figures_dir, sprintf("fig_real_%s_pauc.pdf", ds_id)), p_zoom, width = 6.5, height = 5.0, device = cairo_pdf)
}


# 8. Utworzenie i eksport 3 osobnych tabel LATEX

table_meta <- list(
  breast_tissue = list(
    key     = "Breast Tissue (n=106, d=7)",
    caption = "Breast Tissue"
  ),
  parkinsons = list(
    key     = "Parkinson's Disease (n=195, d=6)",
    caption = "Parkinson's Disease"
  ),
  bankruptcy = list(
    key     = "Polish Bankruptcy 5yr (n=5888, d=6)",
    caption = "Polish Companies Bankruptcy -- 5.~rok"
  )
)

generated_real_tables <- c()

for (ds_id in names(table_meta)) {
  info <- table_meta[[ds_id]]
  
  sub_tab <- summary_real %>%
    filter(dataset == info$key) %>%
    arrange(method) %>%
    mutate(
      method_tex = gsub("_", "\\\\_", as.character(method)),
      pauc_str   = sprintf("%.4f (%.4f)", mean_pAUC, sd_pAUC),
      auc_str    = sprintf("%.4f (%.4f)", mean_AUC, sd_AUC),
      conv_str   = sprintf("%.1f\\%%", conv_pct),
      time_str   = sprintf("%.1f", time_ms)
    )
  
  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    sprintf("\\caption{%s}", info$caption),
    sprintf("\\label{tab:real_%s}", ds_id),
    "\\begin{tabular}{lrrrr}",
    "\\toprule",
    "\\textbf{Metoda} & \\textbf{pAUC (SD)} & \\textbf{AUC (SD)} & \\textbf{Zbieżność [\\%]} & \\textbf{Czas [ms]} \\\\",
    "\\midrule"
  )
  
  for (i in seq_len(nrow(sub_tab))) {
    tex_lines <- c(tex_lines, sprintf(
      "%s & %s & %s & %s & %s \\\\",
      sub_tab$method_tex[i],
      sub_tab$pauc_str[i],
      sub_tab$auc_str[i],
      sub_tab$conv_str[i],
      sub_tab$time_str[i]
    ))
  }
  
  tex_lines <- c(
    tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )
  
  file_name <- sprintf("tab_real_%s.tex", ds_id)
  writeLines(tex_lines, file.path(tables_dir, file_name))
  generated_real_tables <- c(generated_real_tables, file_name)
}

message("Zapisano wykresy ROC w katalogu 'figures/' oraz 3 osobne tabele LaTeX w katalogu 'tables/'.")