################################################################################
# Calibration of daily PurpleAir PM2.5 against an Oizom Dustroid near-reference
# monitor in Pretoria, South Africa (4 Feb 2025 to 31 Mar 2026).
# Linear regression, random forest and a neural network, each with RH or AH,
# evaluated with chronological, random, leave-one-season-out and blocked
# cross-validation, block-bootstrap CIs and Diebold-Mariano tests.
#
# Inputs: read from data/ (see README), or taken from the R session if the
# objects already exist:
#   master_data_pa_clean : PurpleAir records, columns
#                          timestamp, source ("Sensor1"/"Sensor2"),
#                          pm25_cf1 (= pm2_5_cf_1, channel A),
#                          pm2_5_cf_1_b (channel B), humidity (PurpleAir's RH)
#   master_15min         : Oizom 15-min records, columns
#                          datetime, pm25, temperature, humidity
#
# Outputs: tables (CSV), figures (PDF) and session information in out_dir.
################################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(lubridate); library(ggplot2)
  library(ranger); library(nnet)
})

#---- Settings -----------------------------------------------------------------
tz_local     <- "Africa/Johannesburg"           # days defined in local time
period       <- as.Date(c("2025-02-04", "2026-03-31"))
min_frac_day <- 0.75                            # completeness rule for a valid day
met_fault    <- as.Date(c("2025-04-24", "2025-05-13"))  # Oizom RH/T fault, from table_S0
out_dir      <- "revision_outputs"
n_boot       <- 2000                            # bootstrap replicates
block_len    <- 7                               # days per bootstrap block
seeds        <- 1:10                            # repeated fits for RF and MLP
set.seed(2026)
dir.create(out_dir, showWarnings = FALSE)
if (!exists("master_data_pa_clean")) master_data_pa_clean <- readRDS("data/purpleair_clean.rds")
if (!exists("master_15min"))         master_15min         <- readRDS("data/oizom_15min.rds")
save_csv <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE)

season_of <- function(d) {
  m <- month(d)
  factor(case_when(m %in% c(12, 1, 2) ~ "Summer", m %in% 3:5 ~ "Autumn",
                   m %in% 6:8 ~ "Winter", TRUE ~ "Spring"),
         levels = c("Summer", "Autumn", "Winter", "Spring"))
}
abs_hum <- function(T, RH) {                     # g m-3, Magnus formula
  es <- 6.112 * exp((17.67 * T) / (T + 243.5))
  216.68 * (es * RH / 100) / (T + 273.15)
}

#---- 1. Daily data with completeness rules and local-time days ----
# Days are calendar days in local time (SAST). PurpleAir timestamps (UTC) are
# converted to local time first, and as.Date() is given tz explicitly because
# its default is UTC.
# Channels: in the SD-card files, pm2_5_cf_1 is channel A and pm2_5_cf_1_b is
# channel B. The predictor is the mean of A and B, after the PurpleAir QC of
# Barkjohn et al. (2021): a record is dropped when the channels differ by more
# than 5 ug m-3 AND by more than 70% of their mean. Where only one channel is
# present the record is dropped (set allow_single_channel <- TRUE to keep it).
allow_single_channel <- FALSE
pa <- master_data_pa_clean %>%
  mutate(timestamp = with_tz(as.POSIXct(timestamp, tz = "UTC"), tz_local),
         date = as.Date(timestamp, tz = tz_local),
         ch_a = pm25_cf1, ch_b = pm2_5_cf_1_b,
         ch_diff = abs(ch_a - ch_b),
         ch_rpd = ch_diff / ((ch_a + ch_b) / 2),
         ch_fail = !is.na(ch_diff) & ch_diff > 5 & ch_rpd > 0.70)
channel_qc <- pa %>%
  group_by(source) %>%
  summarise(records = n(),
            both_channels = sum(!is.na(ch_a) & !is.na(ch_b)),
            failed_ab_check = sum(ch_fail),
            pct_failed = round(100 * failed_ab_check / both_channels, 2),
            r_ab = cor(ch_a, ch_b, use = "complete.obs"),
            mean_a = mean(ch_a, na.rm = TRUE), mean_b = mean(ch_b, na.rm = TRUE),
            .groups = "drop")
save_csv(channel_qc, "table_S2b_channel_AB_qc.csv")
pa <- pa %>%
  mutate(pm25_cf1 = case_when(
    ch_fail ~ NA_real_,
    !is.na(ch_a) & !is.na(ch_b) ~ (ch_a + ch_b) / 2,
    allow_single_channel ~ coalesce(ch_a, ch_b),
    TRUE ~ NA_real_))
pa_expected <- pa %>% count(source, date) %>% group_by(source) %>%
  summarise(expected = as.numeric(quantile(n, 0.9)), .groups = "drop")   # typical full day
pa_daily <- pa %>%
  group_by(source, date) %>%
  summarise(pm = mean(pm25_cf1, na.rm = TRUE), rh_pa = mean(humidity, na.rm = TRUE),
            n = sum(!is.na(pm25_cf1)), .groups = "drop") %>%
  left_join(pa_expected, by = "source") %>%
  filter(n >= min_frac_day * expected) %>%
  select(source, date, pm, rh_pa) %>%
  pivot_wider(names_from = source, values_from = c(pm, rh_pa))

oz <- master_15min %>%
  mutate(datetime = with_tz(as.POSIXct(datetime), tz_local),
         date = as.Date(datetime, tz = tz_local))
# Flag Oizom meteorological faults: the documented fault period, zero temperature,
# and flat-lined humidity (6 h or more of identical values)
oz <- oz %>% arrange(datetime) %>%
  mutate(run_id = cumsum(c(TRUE, diff(humidity) != 0 | is.na(diff(humidity))))) %>%
  group_by(run_id) %>% mutate(run_len = n()) %>% ungroup() %>%
  mutate(met_bad = (date >= met_fault[1] & date <= met_fault[2]) |
                   temperature == 0 | run_len >= 24 |
                   temperature < -10 | temperature > 45 |       # physically implausible in Pretoria
                   humidity < 1 | humidity > 100)

# Diagnostic: days with any flagged meteorological record, to set met_fault from the data
flag_days <- oz %>% group_by(date) %>%
  summarise(n_flagged = sum(met_bad), share_flagged = mean(met_bad),
            T_min = min(temperature, na.rm = TRUE), T_max = max(temperature, na.rm = TRUE),
            RH_min = min(humidity, na.rm = TRUE), RH_max = max(humidity, na.rm = TRUE),
            .groups = "drop") %>%
  filter(n_flagged > 0)
save_csv(flag_days, "table_S0_days_with_flagged_meteorology.csv")
cat("Days with flagged meteorological records (first 40):\n"); print(head(flag_days, 40), width = Inf)
oz_daily <- oz %>%
  group_by(date) %>%
  summarise(pm_ref = mean(pm25, na.rm = TRUE),
            T  = mean(temperature[!met_bad], na.rm = TRUE),
            RH = mean(humidity[!met_bad], na.rm = TRUE),
            n_pm  = sum(!is.na(pm25)), n_met = sum(!met_bad & !is.na(humidity)),
            .groups = "drop") %>%
  mutate(valid_pm = n_pm >= min_frac_day * 96, valid_met = n_met >= min_frac_day * 96)

all_days <- tibble(date = seq(period[1], period[2], by = "day"))
daily <- all_days %>%
  left_join(pa_daily, by = "date") %>%
  left_join(oz_daily, by = "date") %>%
  mutate(pa    = rowMeans(cbind(pm_Sensor1, pm_Sensor2), na.rm = TRUE),
         rh_pa = rowMeans(cbind(rh_pa_Sensor1, rh_pa_Sensor2), na.rm = TRUE),
         pa    = ifelse(is.nan(pa), NA, pa),
         AH    = abs_hum(T, RH),
         season = season_of(date))
model_days <- daily %>%
  filter(!is.na(pa), valid_pm %in% TRUE, valid_met %in% TRUE, !is.na(T), !is.na(RH)) %>%
  arrange(date)

# Data-availability table
availability <- tibble(
  item = c("Days in study period", "Valid PurpleAir days (at least one unit)",
           "Valid PurpleAir days (both units)", "Valid Oizom PM2.5 days",
           "Valid Oizom meteorology days", "Days excluded for meteorological faults",
           "Days used for calibration"),
  days = c(nrow(all_days), sum(!is.na(daily$pa)),
           sum(!is.na(daily$pm_Sensor1) & !is.na(daily$pm_Sensor2)),
           sum(daily$valid_pm %in% TRUE), sum(daily$valid_met %in% TRUE),
           sum(daily$date >= met_fault[1] & daily$date <= met_fault[2]),
           nrow(model_days)))
save_csv(availability, "table_S1_data_availability.csv")
print(availability)

#---- 2. Agreement between the two PurpleAir units ----
both <- daily %>% filter(!is.na(pm_Sensor1), !is.na(pm_Sensor2))
d12 <- both$pm_Sensor1 - both$pm_Sensor2
inter_unit <- tibble(
  n_days = nrow(both), mean_diff = mean(d12), sd_diff = sd(d12),
  loa_lower = mean(d12) - 1.96 * sd(d12), loa_upper = mean(d12) + 1.96 * sd(d12),
  pearson_r = cor(both$pm_Sensor1, both$pm_Sensor2),
  cv_percent = 100 * mean(abs(d12) / sqrt(2) / rowMeans(cbind(both$pm_Sensor1, both$pm_Sensor2))))
save_csv(inter_unit, "table_S2_inter_unit_agreement.csv")

#---- 3. Collinearity of the predictors ----
vif_of <- function(df) sapply(names(df), function(v) {
  r2 <- summary(lm(reformulate(setdiff(names(df), v), v), data = df))$r.squared
  1 / (1 - r2)})
vif_table <- bind_rows(
  tibble(set = "RH", predictor = c("pa", "T", "RH"), VIF = vif_of(model_days[c("pa", "T", "RH")])),
  tibble(set = "AH", predictor = c("pa", "T", "AH"), VIF = vif_of(model_days[c("pa", "T", "AH")])))
save_csv(vif_table, "table_S3_vif.csv")
cat(sprintf("Correlation of daily RH and AH: %.2f\n", cor(model_days$RH, model_days$AH)))

#---- 4. Metrics ----
# R2 is the coefficient of determination 1 - SSE/SST. The original yardstick::rsq
# is the squared correlation, which can be high for a biased model.
metrics_of <- function(obs, pred) {
  ok <- !is.na(obs) & !is.na(pred); o <- obs[ok]; p <- pred[ok]
  fit <- lm(p ~ o)
  ccc <- 2 * cov(o, p) / (var(o) + var(p) + (mean(o) - mean(p))^2)
  c(n = length(o), obs_mean = mean(o), obs_min = min(o), obs_max = max(o),
    RMSE = sqrt(mean((p - o)^2)), MAE = mean(abs(p - o)),
    NMAE_pct = 100 * mean(abs(p - o)) / mean(o), MBE = mean(p - o),
    R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2), r2 = cor(o, p)^2,
    slope = unname(coef(fit)[2]), intercept = unname(coef(fit)[1]), CCC = ccc)
}

#---- 5. Models: MLR, random forest and neural network ----
# All models predict Oizom PM2.5 directly from raw PurpleAir PM2.5 (CF=1, mean of
# both units), temperature and one humidity variable (RH or AH). Tuning uses
# contiguous blocks within the training data only, and scaling uses training data only.
block_folds <- function(n, k = 5) cut(seq_len(n), breaks = k, labels = FALSE)

fit_predict <- function(model, train, test, hum, seed = 1) {
  f <- reformulate(c("pa", "T", hum), "pm_ref")
  if (model == "MLR") return(predict(lm(f, data = train), test))
  train <- arrange(train, date); folds <- block_folds(nrow(train))
  cv_rmse <- function(fun) mean(sapply(unique(folds), function(k) {
    tr <- train[folds != k, ]; va <- train[folds == k, ]
    sqrt(mean((fun(tr, va) - va$pm_ref)^2))}))
  if (model == "RF") {
    grid <- expand.grid(mtry = 1:3, min.node.size = c(3, 5, 10))
    rf_fun <- function(g) function(tr, va) predict(ranger(f, tr, num.trees = 500,
      mtry = g$mtry, min.node.size = g$min.node.size, seed = seed), va)$predictions
    best <- grid[which.min(sapply(seq_len(nrow(grid)), function(i) cv_rmse(rf_fun(grid[i, ])))), ]
    return(rf_fun(best)(train, test))
  }
  if (model == "MLP") {
    x <- c("pa", "T", hum)
    mlp_fun <- function(g) function(tr, va) {
      mu <- sapply(tr[x], mean); s <- sapply(tr[x], sd)
      ym <- mean(tr$pm_ref); ys <- sd(tr$pm_ref)
      Xtr <- scale(as.matrix(tr[x]), mu, s); Xva <- scale(as.matrix(va[x]), mu, s)
      set.seed(seed)
      net <- nnet(Xtr, (tr$pm_ref - ym) / ys, size = g$size, decay = g$decay,
                  linout = TRUE, maxit = 2000, trace = FALSE)
      as.vector(predict(net, Xva)) * ys + ym
    }
    grid <- expand.grid(size = c(2, 4, 8), decay = c(0.001, 0.01, 0.1))
    best <- grid[which.min(sapply(seq_len(nrow(grid)), function(i) cv_rmse(mlp_fun(grid[i, ])))), ]
    return(mlp_fun(best)(train, test))
  }
}

# Baselines on the same held-out days: raw PurpleAir and the
# US EPA correction of Barkjohn et al. (2021), using PurpleAir's own RH.
baseline_preds <- function(test) tibble(
  Raw_PurpleAir = test$pa,
  EPA_corrected = 0.524 * test$pa - 0.0862 * test$rh_pa + 5.75)

#---- 6. Validation schemes ----
# A: chronological 75:25 (the original design: test = last 25% of days)
# B: random 75:25 (for comparison only: shows the optimism of random splits)
# C: leave-one-season-out (each season predicted by models trained on the others)
# D: blocked 5-fold (contiguous blocks of days)
n_days <- nrow(model_days)
idx_chrono <- seq_len(floor(0.75 * n_days))
set.seed(42); idx_random <- sort(sample(n_days, floor(0.75 * n_days)))
splits <- c(
  list(A_chronological = list(list(train = idx_chrono, test = setdiff(seq_len(n_days), idx_chrono))),
       B_random        = list(list(train = idx_random, test = setdiff(seq_len(n_days), idx_random)))),
  list(C_leave_one_season_out = lapply(levels(model_days$season), function(s) {
         te <- which(model_days$season == s); list(train = setdiff(seq_len(n_days), te), test = te)})),
  list(D_blocked_5fold = lapply(1:5, function(k) {
         te <- which(block_folds(n_days) == k); list(train = setdiff(seq_len(n_days), te), test = te)})))

models <- c("MLR", "RF", "MLP"); hums <- c("RH", "AH")
preds <- list()
for (scheme in names(splits)) for (sp in splits[[scheme]]) {
  tr <- model_days[sp$train, ]; te <- model_days[sp$test, ]
  out <- te %>% select(date, season, pm_ref, RH) %>% bind_cols(baseline_preds(te))
  for (m in models) for (h in hums) out[[paste0(m, "_", h)]] <- fit_predict(m, tr, te, h, seed = 1)
  preds[[length(preds) + 1]] <- mutate(out, scheme = scheme)
}
preds <- bind_rows(preds)
save_csv(preds, "heldout_predictions.csv")
model_cols <- c("Raw_PurpleAir", "EPA_corrected", paste0(rep(models, each = 2), "_", hums))

#---- 7. Metrics with block-bootstrap confidence intervals ----
block_boot_idx <- function(n, L = block_len) {
  starts <- sample(seq_len(n), ceiling(n / L), replace = TRUE)
  idx <- unlist(lapply(starts, function(s) ((s - 1 + 0:(L - 1)) %% n) + 1))
  idx[seq_len(n)]
}
summarise_scheme <- function(d) {
  d <- arrange(d, date)
  boot <- replicate(n_boot, block_boot_idx(nrow(d)), simplify = FALSE)
  bind_rows(lapply(model_cols, function(mc) {
    est <- metrics_of(d$pm_ref, d[[mc]])
    bs <- t(sapply(boot, function(i) metrics_of(d$pm_ref[i], d[[mc]][i])[c("RMSE", "MAE", "R2")]))
    tibble(model = mc, !!!as.list(est),
           RMSE_lo = quantile(bs[, "RMSE"], .025), RMSE_hi = quantile(bs[, "RMSE"], .975),
           MAE_lo  = quantile(bs[, "MAE"], .025),  MAE_hi  = quantile(bs[, "MAE"], .975),
           R2_lo   = quantile(bs[, "R2"], .025),   R2_hi   = quantile(bs[, "R2"], .975))
  }))
}
metrics_all <- preds %>% group_by(scheme) %>% group_modify(~ summarise_scheme(.x)) %>% ungroup()
save_csv(metrics_all, "table_1_revised_metrics_by_scheme.csv")
print(metrics_all %>% select(scheme, model, n, RMSE, RMSE_lo, RMSE_hi, MAE, MBE, R2, slope),
      n = Inf, width = Inf)

#---- 8. Paired comparisons: RF vs MLR and RH vs AH ----
# Paired block bootstrap of the difference in squared error, plus a Diebold-Mariano
# test with a Newey-West variance.
dm_test <- function(e1, e2) {
  d <- e1^2 - e2^2; n <- length(d); h <- floor(n^(1/3))
  g <- sapply(0:h, function(k) sum((d[(k + 1):n] - mean(d)) * (d[1:(n - k)] - mean(d))) / n)
  v <- g[1] + 2 * sum((1 - (1:h) / (h + 1)) * g[-1])
  stat <- mean(d) / sqrt(v / n); c(DM = stat, p = 2 * pnorm(-abs(stat)))
}
contrasts <- list(c("RF_RH", "MLR_RH"), c("RF_AH", "MLR_AH"),
                  c("MLP_RH", "MLR_RH"), c("MLP_AH", "MLR_AH"),
                  c("MLP_RH", "RF_RH"), c("MLP_AH", "RF_AH"), c("RF_RH", "RF_AH"),
                  c("MLR_RH", "MLR_AH"), c("MLP_RH", "MLP_AH"), c("RF_RH", "EPA_corrected"))
paired <- preds %>% group_by(scheme) %>% group_modify(function(d, key) {
  d <- arrange(d, date)
  bind_rows(lapply(contrasts, function(cc) {
    e1 <- d[[cc[1]]] - d$pm_ref; e2 <- d[[cc[2]]] - d$pm_ref
    diff_rmse <- function(i) sqrt(mean(e1[i]^2)) - sqrt(mean(e2[i]^2))
    bs <- replicate(n_boot, diff_rmse(block_boot_idx(nrow(d))))
    dm <- dm_test(e1, e2)
    tibble(contrast = paste(cc, collapse = " minus "), RMSE_difference = diff_rmse(seq_len(nrow(d))),
           CI_lo = quantile(bs, .025), CI_hi = quantile(bs, .975),
           DM_statistic = dm["DM"], DM_p = dm["p"])
  }))
}) %>% ungroup()
save_csv(paired, "table_S4_paired_model_comparisons.csv")
print(paired, n = Inf, width = Inf)

#---- 9. Sensitivity to random seeds ----
sp <- splits$A_chronological[[1]]
seed_runs <- bind_rows(lapply(seeds, function(s) bind_rows(lapply(c("RF", "MLP"), function(m)
  bind_rows(lapply(hums, function(h) {
    p <- fit_predict(m, model_days[sp$train, ], model_days[sp$test, ], h, seed = s)
    tibble(seed = s, model = paste0(m, "_", h), RMSE = sqrt(mean((p - model_days$pm_ref[sp$test])^2)))
  }))))))
seed_summary <- seed_runs %>% group_by(model) %>%
  summarise(RMSE_mean = mean(RMSE), RMSE_sd = sd(RMSE), RMSE_min = min(RMSE), RMSE_max = max(RMSE))
save_csv(seed_summary, "table_S5_seed_sensitivity.csv")

#---- 10. Errors by humidity, season and concentration ----
loso <- preds %>% filter(scheme == "C_leave_one_season_out")
strata <- loso %>%
  mutate(RH_band = cut(RH, c(-Inf, 40, 60, 75, Inf), labels = c("<40%", "40-60%", "60-75%", ">75%")),
         conc_band = cut(pm_ref, c(-Inf, 15, 25, Inf), labels = c("<15", "15-25", ">25"))) %>%
  pivot_longer(c(RH_band, season, conc_band), names_to = "stratifier", values_to = "stratum",
               values_transform = as.character) %>%
  pivot_longer(all_of(model_cols), names_to = "model", values_to = "pred") %>%
  group_by(stratifier, stratum, model) %>%
  summarise(n = n(), RMSE = sqrt(mean((pred - pm_ref)^2)), MBE = mean(pred - pm_ref),
            MAE = mean(abs(pred - pm_ref)), .groups = "drop")
save_csv(strata, "table_S6_errors_by_humidity_season_concentration.csv")

#---- 12. Figures ----
theme_pub <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())

# Figs. 2, 3, 7 and 8 are drawn by 03_figures.R (run it after this script).

# Fig. 7: observed vs predicted on the chronological test set, labelled consistently
f7 <- preds %>% filter(scheme == "A_chronological") %>%
  pivot_longer(all_of(paste0(rep(models, each = 2), "_", hums)), names_to = "model", values_to = "pred") %>%
  mutate(model = factor(model, paste0(rep(models, each = 2), "_", hums),
    paste0("(", letters[1:6], ") ", c("MLR (RH)", "MLR (AH)", "RF (RH)", "RF (AH)", "MLP (RH)", "MLP (AH)"))))
lab7 <- f7 %>% group_by(model) %>% summarise(lab = sprintf("n = %d\nRMSE = %.2f\nR\u00b2 = %.2f",
  n(), sqrt(mean((pred - pm_ref)^2)), 1 - sum((pm_ref - pred)^2) / sum((pm_ref - mean(pm_ref))^2)))
p7 <- ggplot(f7, aes(pm_ref, pred)) + geom_point(alpha = 0.6, size = 1.2) +
  geom_abline(linetype = "dashed") + facet_wrap(~ model, ncol = 2) +
  geom_text(data = lab7, aes(label = lab), x = -Inf, y = Inf, hjust = -0.1, vjust = 1.2, size = 3) +
  labs(x = expression("Observed (Oizom) PM"[2.5]~"("*mu*"g m"^-3*")"),
       y = expression("Predicted PM"[2.5]~"("*mu*"g m"^-3*")")) + theme_pub
ggsave(file.path(out_dir, "fig7_observed_vs_predicted_test.pdf"), p7, width = 7, height = 9)

#---- 13. Reproducibility record ----
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
cat("Done. Outputs written to", normalizePath(out_dir), "\n")
