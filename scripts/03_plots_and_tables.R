# 03_plots_and_tables.R
# Generowanie wykresów (PDF) oraz tabel LaTeX (.tex)

# Wymagane pakiety
library(dplyr)
library(ggplot2)

# 1. Ścieżki i katalogi
input_file  <- "aggregated_results/tabela_zbiorcza_exp1.csv"
figures_dir <- "figures"
tables_dir  <- "tables"

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tables_dir,  showWarnings = FALSE, recursive = TRUE)

# 2. Wczytanie i przygotowanie danych
results <- read.csv(input_file, stringsAsFactors = FALSE)

# Etykiety do wykresów
model_labels <- c(
  "case1"                = "Scenariusz 1: Normalny (równe kow.)",
  "nierowne_kowariancje" = "Scenariusz 2: Normalny (nierówne kow.)",
  "lognormalne"          = "Scenariusz 3: Log-normalny (skośny)",
  "ciezkie_ogony"        = "Scenariusz 4: Ciężkie ogony (t, df=3)"
)

method_levels <- c("LOGIT", "AUC_EMPIRICAL", "pAUC_ALG1", "pAUC_ALG2")

results <- results %>%
  mutate(
    model_label = factor(model_labels[model], levels = unname(model_labels)),
    method      = factor(metoda, levels = method_levels),
    n_factor    = factor(n, levels = c(20, 40, 80))
  )

# Styl wykresów ggplot
theme_thesis <- theme_bw(base_size = 11) +
  theme(
    legend.position  = "bottom",
    legend.title     = element_blank(),
    strip.background = element_rect(fill = "lightgrey", color = "grey60"),
    strip.text       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

method_colors <- c(
  "LOGIT"         = "darkgreen",
  "AUC_EMPIRICAL" = "darkorange",
  "pAUC_ALG1"     = "darkorchid",
  "pAUC_ALG2"     = "deeppink"
)

# 3. Wykres 1: Predykcyjne pAUC (u = 0,1) z 95% przedziałami ufności MCSE
p_pauc <- ggplot(results, aes(x = n_factor, y = mean_pAUC, color = method, shape = method, linetype = method, group = method)) + 
  geom_line(linewidth = 0.8) + 
  geom_point(size = 2.4) + 
  geom_errorbar(aes(ymin = mean_pAUC - 1.96 * MCSE_pAUC, ymax = mean_pAUC + 1.96 * MCSE_pAUC), 
                width = 0.12, linewidth = 0.5, linetype = "solid") + 
  facet_wrap(~ model_label, scales = "free_y", ncol = 2) + 
  scale_color_manual(values = method_colors) + 
  scale_shape_manual(values = c("LOGIT" = 16, "AUC_EMPIRICAL" = 17, "pAUC_ALG1" = 15, "pAUC_ALG2" = 18)) +
  scale_linetype_manual(values = c("LOGIT" = "solid", "AUC_EMPIRICAL" = "dashed", "pAUC_ALG1" = "dotted", "pAUC_ALG2" = "dotdash")) +
  labs(x = "Liczebność próby na klasę (n)", 
       y = "Średnie predykcyjne pAUC (FPR w [0; 0,1])") + 
  theme_thesis +
  theme(legend.key.width = unit(1.2, "cm"))

ggsave(file.path(figures_dir, "fig_exp1_pauc.pdf"), p_pauc, width = 8, height = 6, device = cairo_pdf)

# 4. Wykres 2: Predykcyjne pełne AUC z 95% przedziałami ufności MCSE
p_auc <- ggplot(results, aes(x = n_factor, y = mean_AUC, color = method, shape = method, linetype = method, group = method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  geom_errorbar(aes(ymin = mean_AUC - 1.96 * MCSE_AUC, ymax = mean_AUC + 1.96 * MCSE_AUC),
                width = 0.12, linewidth = 0.5, linetype = "solid") +
  facet_wrap(~ model_label, scales = "free_y", ncol = 2) +
  scale_color_manual(values = method_colors) +
  scale_shape_manual(values = c("LOGIT" = 16, "AUC_EMPIRICAL" = 17, "pAUC_ALG1" = 15, "pAUC_ALG2" = 18)) +
  scale_linetype_manual(values = c("LOGIT" = "solid", "AUC_EMPIRICAL" = "dashed", "pAUC_ALG1" = "dotted", "pAUC_ALG2" = "dotdash")) +
  labs(x = "Liczebność próby na klasę (n)",
       y = "Średnie predykcyjne pełne AUC") +
  theme_thesis +
  theme(legend.key.width = unit(1.2, "cm"))

ggsave(file.path(figures_dir, "fig_exp1_auc.pdf"), p_auc, width = 8, height = 6, device = cairo_pdf)

# 5. Wykres 3: Średni czas obliczeń w milisekundach (skala logarytmiczna)
p_time <- ggplot(results, aes(x = n_factor, y = sredni_czas_s * 1000, fill = method)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  facet_wrap(~ model_label, ncol = 2) +
  scale_y_log10() +
  scale_fill_manual(values = method_colors) +
  labs(
    x = "Liczebność próby na klasę (n)",
    y = "Średni czas obliczeń [ms] (skala log10)"
  ) +
  theme_thesis

ggsave(file.path(figures_dir, "fig_exp1_time.pdf"), p_time, width = 8, height = 6, device = cairo_pdf)

# 6. Eksport 4 osobnych tabel LaTeX + plik podglądu
case_map <- list(
  case1 = list(raw = "case1",                title = "Scenariusz~1: Rozkład normalny (równe kowariancje)"),
  case2 = list(raw = "nierowne_kowariancje", title = "Scenariusz~2: Rozkład normalny (nierówne kowariancje)"),
  case3 = list(raw = "lognormalne",          title = "Scenariusz~3: Rozkład logarytmiczno-normalny (silna asymetria)"),
  case4 = list(raw = "ciezkie_ogony",        title = "Scenariusz~4: Rozkład o~ciężkich ogonach ($t$-Studenta, $\\text{df}=3$)")
)

generated_files <- c()

for (case_id in names(case_map)) {
  info <- case_map[[case_id]]
  
  sub_df <- results %>%
    filter(model == info$raw) %>%
    arrange(n, method) %>%
    mutate(
      method_tex = gsub("_", "\\\\_", as.character(method)),
      pauc_str   = sprintf("%.4f (%.4f)", mean_pAUC, sd_pAUC),
      auc_str    = sprintf("%.4f (%.4f)", mean_AUC, sd_AUC),
      conv_str   = sprintf("%.1f\\%%", zbieznosc_proc),
      time_str   = sprintf("%.2f", sredni_czas_s * 1000)
    )
  
  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    sprintf("\\caption{%s}", info$title),
    sprintf("\\label{tab:exp1_%s}", case_id),
    "\\begin{tabular}{clrrrr}",
    "\\toprule",
    "\\textbf{$n$} & \\textbf{Metoda} & \\textbf{pAUC (SD)} & \\textbf{AUC (SD)} & \\textbf{Zbieżność [\\%]} & \\textbf{Czas [ms]} \\\\",
    "\\midrule"
  )
  
  prev_n <- NA
  for (i in seq_len(nrow(sub_df))) {
    curr_n <- sub_df$n[i]
    if (i > 1 && curr_n != prev_n) {
      tex_lines <- c(tex_lines, "\\addlinespace")
    }
    n_cell <- ifelse(is.na(prev_n) || curr_n != prev_n, as.character(curr_n), "")
    prev_n <- curr_n
    
    row_str <- sprintf(
      "%s & %s & %s & %s & %s & %s \\\\",
      n_cell,
      sub_df$method_tex[i],
      sub_df$pauc_str[i],
      sub_df$auc_str[i],
      sub_df$conv_str[i],
      sub_df$time_str[i]
    )
    tex_lines <- c(tex_lines, row_str)
  }
  
  tex_lines <- c(
    tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )
  
  file_name <- sprintf("tab_exp1_%s.tex", case_id)
  writeLines(tex_lines, file.path(tables_dir, file_name))
  generated_files <- c(generated_files, file_name)
}

# # Samodzielny plik do szybkiej kompilacji i podglądu wszystkich 4 tabel
# preview_tex <- c(
#   "\\documentclass[11pt, a4paper]{article}",
#   "\\usepackage[utf8]{inputenc}",
#   "\\usepackage[T1]{fontenc}",
#   "\\usepackage[polish]{babel}",
#   "\\usepackage{amsmath}",
#   "\\usepackage{booktabs}",
#   "\\usepackage[margin=2.5cm]{geometry}",
#   "\\begin{document}",
#   sprintf("\\input{%s}", generated_files),
#   "\\end{document}"
# )
# writeLines(preview_tex, file.path(tables_dir, "preview_tables.tex"))

message("Zapisano 4 osobne tabele LaTeX w katalogu 'tables/'.")