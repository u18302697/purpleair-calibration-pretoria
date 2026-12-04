################################################################################
# Figures 2, 3, 7 and 8 of the manuscript
#
# Run AFTER 01_calibration.R in the same R session. It uses the objects
# that script creates: oz (15-min Oizom data with fault flags), model_days,
# met_fault, period and preds. Fig. 8 can also be drawn from the saved file
# revision_outputs/heldout_predictions.csv if preds is not in the session.
#
#   Fig. 2: daily temperature and RH, co-location period only, fault period marked
#   Fig. 3: raw and EPA-corrected PurpleAir vs Oizom, with n, mean bias and
#           median ratio in each panel (instead of R2)
#   Fig. 7: observed vs predicted on the chronological test set, with R²
#           written in plotmath so the superscript renders in any PDF font
#   Fig. 8: out-of-sample time series with lines broken at data gaps
################################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(lubridate); library(ggplot2)
})

out_dir <- "revision_outputs"
dir.create(out_dir, showWarnings = FALSE)
for (obj in c("oz", "model_days", "met_fault", "period"))
  if (!exists(obj)) stop("Object '", obj, "' not found: run 01_calibration.R first.")

theme_pub <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"))
fault_band <- function(ymin = -Inf, ymax = Inf)
  annotate("rect", xmin = met_fault[1] - 0.5, xmax = met_fault[2] + 0.5,
           ymin = ymin, ymax = ymax, fill = "grey80", alpha = 0.6)
all_dates <- tibble(date = seq(period[1], period[2], by = "day"))

#---- Fig. 2: meteorology during the co-location period -------------------------
# Daily means of all 15-min records (valid ones in black). Faulty records are
# drawn in red, so the reader sees why the period was excluded.
met_daily <- oz %>%
  filter(date >= period[1], date <= period[2]) %>%
  group_by(date) %>%
  summarise(T_valid  = mean(temperature[!met_bad], na.rm = TRUE),
            RH_valid = mean(humidity[!met_bad], na.rm = TRUE),
            T_fault  = mean(temperature[met_bad], na.rm = TRUE),
            RH_fault = mean(humidity[met_bad], na.rm = TRUE), .groups = "drop") %>%
  mutate(across(-date, ~ ifelse(is.nan(.x), NA, .x)))
met_daily <- all_dates %>% left_join(met_daily, by = "date")   # gaps break the lines

met_long <- met_daily %>%
  pivot_longer(-date, names_to = c("variable", "status"), names_sep = "_", values_to = "value") %>%
  mutate(variable = factor(variable, c("T", "RH"),
                           c("(a) Temperature (\u00b0C)", "(b) Relative humidity (%)")),
         status = factor(status, c("valid", "fault"), c("Valid", "Sensor fault (excluded)")))

p2 <- ggplot(met_long, aes(date, value, colour = status)) +
  fault_band() +
  geom_line(linewidth = 0.35, na.rm = TRUE) +
  geom_point(data = filter(met_long, status == "Sensor fault (excluded)"), size = 0.8, na.rm = TRUE) +
  facet_wrap(~ variable, ncol = 1, scales = "free_y", strip.position = "left") +
  scale_colour_manual(values = c("Valid" = "black", "Sensor fault (excluded)" = "#C0392B"), name = NULL) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y", expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = NULL,
       caption = sprintf("Daily means of the Oizom sensors, %s to %s. Shaded: %s to %s, excluded from the analysis.",
                         format(period[1], "%d %b %Y"), format(period[2], "%d %b %Y"),
                         format(met_fault[1], "%d %b"), format(met_fault[2], "%d %b %Y"))) +
  theme_pub + theme(legend.position = "top", strip.placement = "outside")
ggsave(file.path(out_dir, "met_vars.pdf"), p2, width = 9, height = 5.5)

#---- Fig. 3: raw and EPA-corrected PurpleAir vs Oizom ---------------------------
f3 <- model_days %>%
  mutate(EPA = 0.524 * pa - 0.0862 * rh_pa + 5.75) %>%
  pivot_longer(c(pa, EPA), names_to = "series", values_to = "value") %>%
  filter(!is.na(value), !is.na(pm_ref)) %>%
  mutate(series = factor(series, c("pa", "EPA"),
                         c("(a) Raw PurpleAir", "(b) EPA-corrected PurpleAir")))
# Panel labels as plotmath, so the unit renders correctly in any PDF font
lab3 <- f3 %>% group_by(series) %>%
  summarise(n_lab = sprintf("'n = %d'", n()),
            bias_lab = sprintf("'Mean bias = %s%.1f '*mu*g~m^{-3}",
                               ifelse(mean(value - pm_ref) >= 0, "+", "\u2212"), abs(mean(value - pm_ref))),
            ratio_lab = sprintf("'Median ratio = %.2f'", median(value / pm_ref)), .groups = "drop")
lim3 <- c(0, max(f3$value, f3$pm_ref) * 1.03)
x_lab <- min(f3$pm_ref) + 0.02 * diff(range(f3$pm_ref))
lab3_pos <- lab3 %>%                       # three label lines at fixed heights
  pivot_longer(c(n_lab, bias_lab, ratio_lab), names_to = "line", values_to = "label") %>%
  mutate(x = x_lab, y = lim3[2] * c(n_lab = 0.96, bias_lab = 0.89, ratio_lab = 0.82)[line])

p3 <- ggplot(f3, aes(pm_ref, value)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.5, size = 1.1) +
  facet_wrap(~ series) +
  geom_text(data = lab3_pos, aes(x = x, y = y, label = label), hjust = 0, size = 3.2, parse = TRUE) +
  coord_cartesian(ylim = lim3) +
  labs(x = expression("Oizom (near-reference) PM"[2.5]~"("*mu*"g m"^-3*")"),
       y = expression("PurpleAir PM"[2.5]~"("*mu*"g m"^-3*")"),
       caption = "Daily means. Dashed line: 1:1. Median ratio: median of PurpleAir / Oizom.") +
  theme_pub
ggsave(file.path(out_dir, "fig3_purpleair_vs_oizom.pdf"), p3, width = 9, height = 4.5)

#---- Fig. 8: out-of-sample time series with gaps ---------------------------------
if (!exists("preds")) {
  preds <- read.csv(file.path(out_dir, "heldout_predictions.csv")) %>% mutate(date = as.Date(date))
}
#---- Fig. 7: observed vs predicted, chronological test set ------------------------
mods7 <- c("MLR_RH", "MLR_AH", "RF_RH", "RF_AH", "MLP_RH", "MLP_AH")
f7 <- preds %>% filter(scheme == "A_chronological") %>%
  pivot_longer(all_of(mods7), names_to = "model", values_to = "pred") %>%
  mutate(model = factor(model, mods7,
    paste0("(", letters[1:6], ") ", c("MLR (RH)", "MLR (AH)", "RF (RH)", "RF (AH)", "MLP (RH)", "MLP (AH)"))))
lim7 <- range(c(f7$pm_ref, f7$pred), na.rm = TRUE)
lab7 <- f7 %>% group_by(model) %>%
  summarise(n_lab    = sprintf("'n = %d'", n()),
            rmse_lab = sprintf("'RMSE = %.2f'", sqrt(mean((pred - pm_ref)^2))),
            r2_lab   = sprintf("R^2*' = %.2f'",
                               1 - sum((pm_ref - pred)^2) / sum((pm_ref - mean(pm_ref))^2)),
            .groups = "drop") %>%
  pivot_longer(-model, names_to = "line", values_to = "label") %>%
  mutate(x = lim7[1], y = lim7[2] * c(n_lab = 1, rmse_lab = 0.9, r2_lab = 0.8)[line])
p7 <- ggplot(f7, aes(pm_ref, pred)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_text(data = lab7, aes(x = x, y = y, label = label), hjust = 0, size = 3, parse = TRUE) +
  facet_wrap(~ model, ncol = 2) +
  coord_equal(xlim = lim7, ylim = lim7) +
  labs(x = expression("Observed (Oizom) PM"[2.5]~"("*mu*"g m"^-3*")"),
       y = expression("Predicted PM"[2.5]~"("*mu*"g m"^-3*")")) +
  theme_pub
ggsave(file.path(out_dir, "fig7_observed_vs_predicted_test.pdf"), p7, width = 7, height = 9)

loso <- preds %>% filter(scheme == "C_leave_one_season_out") %>%
  select(date, pm_ref, RF_RH, RF_AH)
# Complete the calendar: days without data become NA, so the lines break there
loso_full <- all_dates %>% left_join(loso, by = "date")
f8 <- loso_full %>%
  pivot_longer(-date, names_to = "series", values_to = "value") %>%
  mutate(series = factor(series, c("RF_RH", "RF_AH", "pm_ref"),
                         c("Random forest (RH)", "Random forest (AH)", "Observed (Oizom)"))) %>%
  arrange(series)                                   # observed drawn last, on top
ymax8 <- max(f8$value, na.rm = TRUE)

p8 <- ggplot(f8, aes(date, value, colour = series)) +
  fault_band() +
  annotate("text", x = met_fault[1] + as.numeric(diff(met_fault)) / 2, y = ymax8 * 0.97,
           label = "Sensor fault\n(excluded)", size = 3, colour = "grey30", lineheight = 0.9) +
  geom_line(linewidth = 0.4, na.rm = TRUE) +
  scale_colour_manual(values = c("Observed (Oizom)" = "black", "Random forest (RH)" = "#0072B2",
                                 "Random forest (AH)" = "#D55E00"),
                      breaks = c("Observed (Oizom)", "Random forest (RH)", "Random forest (AH)"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.2))) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y", expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = expression("PM"[2.5]~"("*mu*"g m"^-3*")"),
       caption = "All predictions are out-of-sample (leave-one-season-out validation). Breaks in the lines are days without valid data.") +
  theme_pub + theme(legend.position = "top")
ggsave(file.path(out_dir, "fig8_out_of_sample_time_series.pdf"), p8, width = 9, height = 4.5)

cat("Saved met_vars.pdf, fig3_purpleair_vs_oizom.pdf, fig7_observed_vs_predicted_test.pdf and fig8_out_of_sample_time_series.pdf in",
    normalizePath(out_dir), "\n")
