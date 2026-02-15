# =================================================================
#  Sahelian regime-aware evaluation Monte-Carlo simulation protocol
# =================================================================

rm(list = ls())
root_folder <- dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(root_folder)

set.seed(20260215)
Sys.setenv(TZ = "UTC")
options(stringsAsFactors = FALSE)

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(readr)
library(lubridate)
library(hydroGOF)
library(patchwork)
library(scales)


# ============================================================
# Output folders
# ============================================================
out_dir <- "outputs"
fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Helpers for graphs outputs (theme, clipping)
# ============================================================
theme_paper <- function() {
  theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      strip.text = element_text(face = "italic", size = 12),
      
      axis.text  = element_text(color = "black", size = 12),
      axis.title = element_text(face = "bold", size = 12),
      
      panel.grid.minor = element_blank(),
      
      legend.title = element_text(face = "bold"),
      legend.text  = element_text(size = 12),
      
      # Panel tags (a,b,c,...) in dark blue + bold
      plot.tag = element_text(face = "bold", color = "darkblue", size = 14)
    )
}

qclip_limits <- function(x, lo = 0.05, hi = 0.95) {
  c(
    quantile(x, lo, na.rm = TRUE, names = FALSE),
    quantile(x, hi, na.rm = TRUE, names = FALSE)
  )
}

# ============================================================
# Sahelian Q-truth generator (pulse + zeros, wet season JJAS)
# ============================================================
generate_sahel_truth <- function(n_years = 30, base_year = 1991, intermittency = 0.6) {
  
  n <- n_years * 12
  dates <- seq.Date(as.Date(sprintf("%d-01-01", base_year)), by = "month", length.out = n)
  
  m <- month(dates)
  wet <- m %in% 6:9
  
  # Pulse magnitudes in wet season (gamma), zeros elsewhere
  q_true <- numeric(n)
  q_true[wet] <- rgamma(sum(wet), shape = 2.2, scale = 5.5)
  
  # Intermittency: probability of a zero month (higher in dry season)
  p0_dry <- pmin(0.97, intermittency + 0.18)
  p0_wet <- pmax(0.03, intermittency - 0.22)
  p0 <- ifelse(wet, p0_wet, p0_dry)
  
  q_true[runif(n) < p0] <- 0
  
  tibble(date = dates, month = m, wet = wet, q_true = q_true)
}

# ============================================================
# Model simulator: regime-dependent realistic structural errors
#   - keep NSE/KGE mostly >= 0 (plausible)
#   - creates regime sensitivity
# ============================================================
simulate_model <- function(df, intermittency) {
  
  q <- df$q_true
  wet <- df$wet
  
  # --- Structural underestimation of peaks (stronger in higher intermittency)
  peak_bias_base <- runif(1, -0.12, -0.03)
  peak_bias <- peak_bias_base * (1 + 0.55 * intermittency)
  
  q_sim <- q
  q_sim[wet & q > 0] <- q_sim[wet & q > 0] * (1 + peak_bias)
  
  # --- Event smoothing / "missed sharp peaks" effect:
  #     apply a mild temporal smoothing to wet-season pulses
  #     (doesn't change RMSE drastically but affects NSE/KGE via dynamics)
  smooth_strength <- runif(1, 0.05, 0.20) * (1 + 0.40 * intermittency)
  q_smooth <- stats::filter(q_sim, rep(1/3, 3), sides = 2)
  q_smooth <- as.numeric(q_smooth)
  q_smooth[is.na(q_smooth)] <- q_sim[is.na(q_smooth)]
  q_sim <- (1 - smooth_strength) * q_sim + smooth_strength * q_smooth
  
  # --- False positives (dry-season leakage), increases with intermittency
  leak_rate <- runif(1, 0.02, 0.08) * (1 + 0.9 * intermittency)
  leak_scale <- runif(1, 0.10, 0.35)
  leak <- rgamma(length(q), shape = leak_rate, scale = leak_scale)
  leak[wet | q > 0] <- 0
  q_sim <- q_sim + leak
  
  # --- Heteroscedastic noise (kept moderate to avoid blow-up)
  #     NOTE: higher intermittency => lower variance => same absolute noise hurts NSE more
  eps0 <- runif(1, 0.08, 0.35)
  eps1 <- runif(1, 0.04, 0.10)
  q_sim <- q_sim + rnorm(length(q), 0, eps0 + eps1 * q)
  
  q_sim[q_sim < 0] <- 0
  q_sim
}

# ============================================================
# Observation simulator: moderate error, regime-aware
#   - includes slightly larger relative error at low flows
# ============================================================
simulate_obs <- function(q_true) {
  
  abs_sd <- runif(1, 0.05, 0.25)
  rel_sd_hi <- runif(1, 0.08, 0.20)
  rel_sd_lo <- runif(1, 0.15, 0.35)
  
  # More relative noise when q is small (harder to measure low flows)
  w <- q_true / (q_true + 8)
  rel_sd <- rel_sd_lo * (1 - w) + rel_sd_hi * w
  
  q_obs <- q_true +
    rnorm(length(q_true), 0, abs_sd) +
    rnorm(length(q_true), 0, rel_sd * q_true)
  
  q_obs[q_obs < 0] <- 0
  q_obs
}

# ============================================================
# Data gaps/Missingness generator
# ============================================================
apply_missingness <- function(df, pattern, frac) {
  
  pattern <- as.character(pattern)
  pattern <- trimws(pattern)
  
  allowed <- c("none", "random", "dry_season", "wet_season", "event_biased")
  if (!pattern %in% allowed) {
    stop("unknown pattern: ", pattern,
         "\nAllowed patterns: ", paste(allowed, collapse = ", "))
  }
  
  if (frac <= 0 || pattern == "none") {
    df$keep <- TRUE
    return(df)
  }
  
  n <- nrow(df)
  target <- floor(frac * n)
  
  if (pattern == "random") {
    miss <- sample(seq_len(n), target)
    
  } else if (pattern == "dry_season") {
    idx <- which(!df$wet)
    miss <- sample(idx, min(target, length(idx)))
    
  } else if (pattern == "wet_season") {
    idx <- which(df$wet)
    miss <- sample(idx, min(target, length(idx)))
    
  } else if (pattern == "event_biased") {
    # more likely to miss high-flow months (rating curve failures, floods)
    w <- (df$q_true + 1e-3)^2
    miss <- sample(seq_len(n), target, prob = w)
  }
  
  df$keep <- TRUE
  df$keep[miss] <- FALSE
  df
}

# ============================================================
# Metrics evaluation
# ============================================================
compute_metrics <- function(obs, sim) {
  
  ok <- is.finite(obs) & is.finite(sim)
  obs <- obs[ok]; sim <- sim[ok]
  
  if (length(obs) < 24) return(NULL)
  if (sd(obs, na.rm = TRUE) == 0) return(NULL)
  
  out <- tibble(
    NSE   = NSE(sim, obs),
    KGE   = KGE(sim, obs, method = "2012"),
    RMSE  = rmse(sim, obs),
    PBIAS = pbias(sim, obs)
  )
  
  # remove non-finite computations
  if (any(!is.finite(unlist(out)))) return(NULL)
  out
}

# ============================================================
# Seasonal benchmark (computed on full OBS)
# This helps making ΔSkill meaningful
# ============================================================
benchmark_clim_full <- function(df_full) {
  clim <- df_full %>%
    group_by(month) %>%
    summarise(qb = mean(q_obs, na.rm = TRUE), .groups = "drop")
  left_join(df_full, clim, by = "month")$qb
}

# ============================================================
# Generate Scenario grid
# ============================================================
inter_levels <- c(0, 0.2, 0.5, 0.8)
gap_patterns <- c("none", "random", "dry_season", "wet_season", "event_biased")
gap_fracs <- c(0, 0.2, 0.4)

grid <- expand_grid(
  intermittency = inter_levels,
  gap_pattern   = gap_patterns,
  gap_frac      = gap_fracs
) %>%
  mutate(scenario_id = row_number())


# ============================================================
# Monte Carlo (with rejection sampling for plausibility)
# We do not allow NSE/KGE < 0, nor |PBIAS| > 100
# Also, we ensure each scenario has enough accepted samples.
# ============================================================
n_keep <- 250      # accepted replicates per scenario
max_tries <- 4000  # avoid infinite loops

simulate_one_rep <- function(intermittency, gap_pattern, gap_frac) {
  
  df <- generate_sahel_truth(intermittency = intermittency)
  
  df$q_sim <- simulate_model(df, intermittency = intermittency)
  df$q_obs <- simulate_obs(df$q_true)
  
  # seasonal benchmark computed BEFORE missingness
  qb_full <- benchmark_clim_full(df)
  
  df <- apply_missingness(df, gap_pattern, gap_frac)
  
  obs_eval   <- ifelse(df$keep, df$q_obs, NA)
  sim_eval   <- ifelse(df$keep, df$q_sim, NA)
  bench_eval <- ifelse(df$keep, qb_full, NA)
  
  met_model <- compute_metrics(obs_eval, sim_eval)
  met_bench <- compute_metrics(obs_eval, bench_eval)
  
  if (is.null(met_model) || is.null(met_bench)) return(NULL)
  
  # plausibility constraints (as requested)
  if (met_model$NSE < 0) return(NULL)
  if (met_model$KGE < 0) return(NULL)
  if (abs(met_model$PBIAS) > 100) return(NULL)
  
  tibble(
    intermittency = intermittency,
    gap_pattern   = gap_pattern,
    gap_frac      = gap_frac,
    NSE   = met_model$NSE,
    KGE   = met_model$KGE,
    RMSE  = met_model$RMSE,
    PBIAS = met_model$PBIAS,
    dNSE  = met_model$NSE - met_bench$NSE,
    dKGE  = met_model$KGE - met_bench$KGE
  )
}

message("Running simulations ...")

results <- pmap_dfr(grid, function(intermittency, gap_pattern, gap_frac, scenario_id){
  
  cat("\rScenario", scenario_id, "/", nrow(grid),
      " | Accepted:", n_acc, "/", n_keep,
      " | Tries:", tries, "     ")
  flush.console()
  
  acc <- vector("list", n_keep)
  n_acc <- 0
  tries <- 0
  
  while(n_acc < n_keep && tries < max_tries){
    
    tries <- tries + 1
    one <- simulate_one_rep(intermittency, gap_pattern, gap_frac)
    
    if(!is.null(one)){
      n_acc <- n_acc + 1
      acc[[n_acc]] <- one
    }
  }
  
  bind_rows(acc[1:n_acc])
})

write_csv(results, file.path(tab_dir, "simulation_metrics_plausible.csv"))

# ============================================================
# Figure 1 — hydrographs
# ============================================================
make_example_plot <- function(inter,
                              show_legend = FALSE,
                              show_xlabel = FALSE) {
  
  # Generate truth and modelled data
  df <- generate_sahel_truth(intermittency = inter)
  df$q_sim <- simulate_model(df, intermittency = inter)
  
  q <- df$q_true
  
  zero_frac <- mean(q == 0)
  q_sd      <- sd(q)
  q_cv      <- q_sd / mean(q[q > 0], na.rm = TRUE)
  
  subtitle_txt <- sprintf(
    "Zero-flow = %.0f%%   |   SD = %.2f   |   CV = %.2f",
    100 * zero_frac, q_sd, q_cv
  )
  
  df_long <- df %>%
    select(date, Truth = q_true, Model = q_sim) %>%
    pivot_longer(-date, names_to = "Series", values_to = "Q")
  
  ggplot(df_long, aes(date, Q, color = Series, linetype = Series)) +
    
    geom_line(linewidth = 0.55) +
    
    scale_color_manual(values = c("Truth" = "black",
                                  "Model" = "red")) +
    scale_linetype_manual(values = c("Truth" = "dotted",
                                     "Model" = "solid")) +
    
    labs(
      title    = paste("Intermittency =", inter),
      subtitle = subtitle_txt,
      x        = if (show_xlabel) "\ndate" else NULL,
      y        = "Monthly discharge\n",
      color    = NULL,
      linetype = NULL
    ) +
    
    theme_paper() +
    theme(
      legend.position = if (show_legend) "bottom" else "none",
      plot.subtitle = element_text(size = 12, color = "black", face = "italic")
    )
}


pA <- make_example_plot(0.2) /
  make_example_plot(0.5) /
  make_example_plot(0.8, show_legend = TRUE, show_xlabel = TRUE) +
  plot_annotation(tag_levels = "a")

ggsave(file.path(fig_dir, "Fig1_example_hydrographs.png"),
       pA, width = 10, height = 9, dpi = 350)

# ============================================================
# Figure 2 — heatmaps
# ============================================================
summ <- results %>%
  group_by(intermittency, gap_pattern, gap_frac) %>%
  summarise(
    NSE   = median(NSE, na.rm = TRUE),
    KGE   = median(KGE, na.rm = TRUE),
    RMSE  = median(RMSE, na.rm = TRUE),
    PBIAS = median(PBIAS, na.rm = TRUE),
    dNSE  = median(dNSE, na.rm = TRUE),
    dKGE  = median(dKGE, na.rm = TRUE),
    .groups = "drop"
  )

gap_order <- c("none", "random", "dry_season", "wet_season", "event_biased")

summ <- summ %>%
  mutate(
    gap_pattern = factor(gap_pattern, levels = gap_order),
    gap_frac_lab = factor(
      gap_frac,
      levels = c(0, 0.2, 0.4),
      labels = c("gap fraction: 0%", "gap fraction: 20%", "gap fraction: 40%")
    )
  )

heat_cont <- function(var, title, show_y = TRUE, show_x = TRUE,
                      lo = 0.05, hi = 0.95) {
  
  lim <- qclip_limits(summ[[var]], lo, hi)
  
  ggplot(summ, aes(factor(intermittency), gap_pattern, fill = .data[[var]])) +
    geom_tile() +
    facet_wrap(~gap_frac_lab, nrow = 1) +
    scale_fill_gradient(limits = lim, oob = squish) +
    labs(
      title = title,
      x = if(show_x) "\nIntermittency" else NULL,
      y = if(show_y) "Gap pattern\n" else NULL
    ) +
    theme_paper()
}

heat_pbias <- function(show_y = TRUE, show_x = TRUE, lo = 0.05, hi = 0.95) {
  
  lim <- qclip_limits(summ$PBIAS, lo, hi)
  L <- max(abs(lim))
  
  ggplot(summ, aes(factor(intermittency), gap_pattern, fill = PBIAS)) +
    geom_tile() +
    facet_wrap(~gap_frac_lab, nrow = 1) +
    scale_fill_gradient2(limits = c(-L, L), midpoint = 0, oob = squish) +
    labs(
      title = "Median PBIAS",
      x = if(show_x) "\nIntermittency" else NULL,
      y = if(show_y) "Gap pattern\n" else NULL
    ) +
    theme_paper()
}

pB <- (heat_cont("KGE", "Median KGE", show_y = TRUE,  show_x = FALSE) |
         heat_cont("NSE", "Median NSE", show_y = FALSE, show_x = FALSE)) /
  (heat_cont("RMSE","Median RMSE", show_y = TRUE,  show_x = TRUE) |
     heat_pbias(show_y = FALSE, show_x = TRUE)) +
  plot_annotation(tag_levels = "a")

ggsave(file.path(fig_dir, "Fig2_heatmaps.png"),
       pB, width = 14, height = 8, dpi = 350)

# ============================================================
# Figure 3 — RMSE vs NSE/KGE
# ============================================================

nbins <- 20
rmse_breaks <- pretty(range(results$RMSE, na.rm = TRUE), n = nbins)
results <- results %>%
  mutate(RMSE_bin = cut(RMSE, breaks = rmse_breaks, include.lowest = TRUE)) %>%
  mutate(inter_label = factor(intermittency))

binned <- results %>%
  group_by(inter_label, RMSE_bin) %>%
  summarise(
    RMSE_mid = median(RMSE, na.rm = TRUE),
    NSE_med  = median(NSE,  na.rm = TRUE),
    NSE_q25  = quantile(NSE, 0.25, na.rm = TRUE),
    NSE_q75  = quantile(NSE, 0.75, na.rm = TRUE),
    KGE_med  = median(KGE,  na.rm = TRUE),
    KGE_q25  = quantile(KGE, 0.25, na.rm = TRUE),
    KGE_q75  = quantile(KGE, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

pC1 <- ggplot(results, aes(RMSE, NSE, color = inter_label)) +
  geom_point(alpha = 0.70, size = 1.2) +
  labs(
    title = "NSE vs RMSE under intermittency",
    x = "\nRMSE", y = "NSE\n",
    color = "Intermittency"
  ) +
  theme_paper() +
  theme(legend.position = "none")

pC2 <- ggplot(results, aes(RMSE, KGE, color = inter_label)) +
  geom_point(alpha = 0.70, size = 1.2) +
  labs(
    title = "KGE vs RMSE under intermittency",
    x = "\nRMSE", y = "KGE\n",
    color = "Intermittency"
  ) +
  theme_paper() +
  theme(legend.position = "none")

pC <- (pC1 | pC2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal"
  )

ggsave(file.path(fig_dir, "Fig3_RMSE_vs_NSE_KGE.png"),
       pC, width = 10, height = 5.5, dpi = 350)


# ============================================================
# Figure 4 — ΔSkill heatmaps
# ============================================================
pD <- (heat_cont("dNSE", "Median ΔNSE vs seasonal benchmark", lo = 0.05, hi = 0.95) |
         heat_cont("dKGE", "Median ΔKGE vs seasonal benchmark", lo = 0.05, hi = 0.95, show_y = F)) +
  plot_annotation(tag_levels = "a")

ggsave(file.path(fig_dir, "Fig4_delta_skill.png"),
       pD, width = 14, height = 5.0, dpi = 350)

message("\nAll Done.")