# main_functions.R

# Wymagane pakiety
library(MASS)
library(pROC)


# 1. GENERATORY DANYCH

# SCENARIUSZ 1: Rozkład normalny, równe kowariancje
generuj_dane_case1 <- function(n) {
  mu_x <- c(0, 0, 0, 0)
  mu_y <- c(0.5, 0.8, 1.0, 1.5)
  Sigma <- matrix(c(
    1.0, 0.5, 0.5, 0.5,
    0.5, 1.0, 0.5, 0.5,
    0.5, 0.5, 1.0, 0.5,
    0.5, 0.5, 0.5, 1.0
  ), nrow = 4, byrow = TRUE)
  
  X <- mvrnorm(n = n, mu = mu_x, Sigma = Sigma)
  Y <- mvrnorm(n = n, mu = mu_y, Sigma = Sigma)
  
  dane <- data.frame(rbind(X, Y))
  colnames(dane) <- c("V1", "V2", "V3", "V4")
  dane$status <- c(rep(0, n), rep(1, n))
  return(dane)
}

# SCENARIUSZ 2: Rozkład normalny, nierówne kowariancje
generuj_dane_nierowne_kowariancje <- function(n) {
  mu_x <- c(0, 0, 0, 0)
  mu_y <- c(0.5, 0.8, 1.0, 1.5)
  
  Sigma_x <- matrix(0.2, 4, 4); diag(Sigma_x) <- 1.0
  Sigma_y <- matrix(0.8, 4, 4); diag(Sigma_y) <- 1.0
  
  X <- mvrnorm(n = n, mu = mu_x, Sigma = Sigma_x)
  Y <- mvrnorm(n = n, mu = mu_y, Sigma = Sigma_y)
  
  dane <- data.frame(rbind(X, Y))
  colnames(dane) <- c("V1", "V2", "V3", "V4")
  dane$status <- c(rep(0, n), rep(1, n))
  return(dane)
}

# SCENARIUSZ 3: Rozkład logarytmiczno-normalny (Silna asymetria)
generuj_dane_lognormalne <- function(n) {
  dane_norm <- generuj_dane_nierowne_kowariancje(n)
  dane_lognorm <- dane_norm
  dane_lognorm[, 1:4] <- exp(dane_norm[, 1:4])
  return(dane_lognorm)
}

# SCENARIUSZ 4: Ciężkie ogony
generuj_dane_ciezkie_ogony <- function(n) {
  # Symulacja poprzez podzielenie zmiennych normalnych przez pierwiastek z chi-kwadrat
  dane <- generuj_dane_case1(n)
  
  # Generujemy czynnik z rozkładu chi-kwadrat z 3 stopniami swobody
  chi_x <- rchisq(n, df = 3) / 3
  chi_y <- rchisq(n, df = 3) / 3
  
  dane[dane$status == 0, 1:4] <- dane[dane$status == 0, 1:4] / sqrt(chi_x)
  dane[dane$status == 1, 1:4] <- (dane[dane$status == 1, 1:4] - c(0.5, 0.8, 1.0, 1.5)) / sqrt(chi_y) + c(0.5, 0.8, 1.0, 1.5)
  
  return(dane)
}


# 2. REJESTR METOD

ESTYMATORY <- list(
  
  # 1. Regresja Logistyczna
  LOGIT = function(dane) {
    model <- glm(status ~ V1 + V2 + V3 + V4, data = dane, family = binomial)
    coefs <- coef(model)[-1]
    return(list(est = unname(coefs / max(abs(coefs))), zbiezny = model$converged))
  },
  
  # 2. Bezpośrednie AUC (Nelder-Mead)
  AUC_EMPIRICAL = function(dane) {
    X_mat <- as.matrix(dane[dane$status == 0, 1:4])
    Y_mat <- as.matrix(dane[dane$status == 1, 1:4])
    
    cel_auc <- function(beta) {
      roc_obj <- roc(controls = as.vector(X_mat %*% beta), cases = as.vector(Y_mat %*% beta), direction="<", quiet=TRUE)
      return(-as.numeric(auc(roc_obj)))
    }
    
    start_beta <- coef(suppressWarnings(glm(status ~ V1+V2+V3+V4, data=dane, family=binomial)))[-1]
    start_beta[is.na(start_beta)] <- 0.1
    
    opt <- optim(par = start_beta, fn = cel_auc, method = "Nelder-Mead", control=list(maxit=500))
    return(list(est = unname(opt$par / max(abs(opt$par))), zbiezny = (opt$convergence == 0)))
  },
  
  # 3. pAUC Algorytm I (Yu & Park)
  pAUC_ALG1 = function(dane, u = 0.1) {
    X_mat <- as.matrix(dane[dane$status == 0, 1:4])
    Y_mat <- as.matrix(dane[dane$status == 1, 1:4])
    diff_mu <- colMeans(Y_mat) - colMeans(X_mat)
    S_x <- cov(X_mat); S_y <- cov(Y_mat)
    
    alphas <- seq(-1, 1, length.out = 100)
    best_pauc <- -Inf; best_beta <- rep(1, 4); zbiezny <- FALSE
    
    for(a in alphas) {
      macierze <- list(a * S_x + S_y, a * S_x - S_y, a * S_y + S_x, a * S_y - S_x)
      for(mat in macierze) {
        try({
          beta_cand <- solve(mat) %*% diff_mu
          beta_cand <- beta_cand / max(abs(beta_cand))
          
          roc_obj <- roc(controls = as.vector(X_mat %*% beta_cand), cases = as.vector(Y_mat %*% beta_cand), direction="<", quiet=TRUE)
          pauc_val <- as.numeric(auc(roc_obj, partial.auc = c(1, 1-u)))
          
          if(pauc_val > best_pauc) {
            best_pauc <- pauc_val; best_beta <- beta_cand; zbiezny <- TRUE
          }
        }, silent = TRUE)
      }
    }
    return(list(est = as.vector(best_beta), zbiezny = zbiezny))
  },
  
  # 4. pAUC Algorytm II (uproszczony Yu & Park - Iteracyjny)
  pAUC_ALG2 = function(dane, u = 0.1) {
    X_mat <- as.matrix(dane[dane$status == 0, 1:4])
    Y_mat <- as.matrix(dane[dane$status == 1, 1:4])
    diff_mu <- colMeans(Y_mat) - colMeans(X_mat)
    S_x <- cov(X_mat); S_y <- cov(Y_mat)
    
    beta_current <- coef(suppressWarnings(glm(status ~ V1 + V2 + V3 + V4, data = dane, family = binomial)))[-1]
    beta_current[is.na(beta_current)] <- 0.1
    beta_current <- beta_current / max(abs(beta_current))
    
    zbiezny <- FALSE
    for(i in 1:100) {
      num1 <- as.numeric(sum(beta_current * diff_mu))
      var_x <- as.numeric(t(beta_current) %*% S_x %*% beta_current)
      var_y <- as.numeric(t(beta_current) %*% S_y %*% beta_current)
      var_sum <- as.numeric(t(beta_current) %*% (S_x + S_y) %*% beta_current)
      
      if(var_x <= 1e-8 || var_y <= 1e-8 || var_sum <= 1e-8) break
      
      sigma2 <- var_y / var_sum
      sigma <- sqrt(sigma2)
      v <- (num1 * sqrt(var_x)) / var_sum
      z_u <- qnorm(1 - u)
      
      c1 <- sqrt(2 * pi) * sigma * pnorm((v - z_u) / sigma)
      c2 <- sigma2 * exp(-((z_u - v)^2) / (2 * sigma2)) / (sqrt(var_x) * var_y)
      
      w1 <- c1 * (num1 / (sqrt(var_x) + sqrt(var_y))) + c2 * var_y
      w2 <- c1 * (num1 / (sqrt(var_x) + sqrt(var_y))) - c2 * var_x
      
      mat <- w1 * S_x + w2 * S_y
      beta_new <- tryCatch({ solve(mat) %*% diff_mu }, error = function(e) NULL)
      
      if(is.null(beta_new)) break
      beta_new <- as.vector(beta_new) / max(abs(beta_new))
      
      if(max(abs(beta_new - beta_current)) < 0.001) {
        zbiezny <- TRUE; beta_current <- beta_new; break
      }
      beta_current <- beta_new
    }
    return(list(est = as.vector(beta_current), zbiezny = zbiezny))
  }
)


