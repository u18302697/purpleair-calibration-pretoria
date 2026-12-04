################################################################################
# Table S8: gravimetric-target models over the exact 10:00-10:00 filter windows
#
# Run AFTER 01_calibration.R in the same R session. It uses these objects
# from that script: pa (PurpleAir records, channel A/B mean in pm25_cf1),
# oz (Oizom 15-min records with met_bad flags), abs_hum(), metrics_of(),
# min_frac_day, tz_local, save_csv() and out_dir.
#
# Input: a CSV with one row per gravimetric filter, with the sampling start date
# (the window runs 10:00 that day to 10:00 the next) and the blank-corrected
# PM2.5 in ug m-3. Recognised column names include col_date / Date and
# "final PM2.5 conc" / Gravimetric / pm25_grav.
# Expected file: data/gravimetric_samples.csv (see README).
################################################################################

filter_windows_file <- "data/gravimetric_samples.csv"

suppressPackageStartupMessages({ library(dplyr); library(lubridate) })
for (obj in c("pa", "oz", "abs_hum", "metrics_of", "min_frac_day", "tz_local", "save_csv", "out_dir"))
  if (!exists(obj)) stop("Object '", obj, "' not found: run 01_calibration.R first.")
if (!file.exists(filter_windows_file))
  stop("Gravimetric file not found: ", normalizePath(filter_windows_file, mustWork = FALSE),
       "\nSet filter_windows_file at the top of this script.")

#---- Gravimetric samples ----
grav_raw <- read.csv(filter_windows_file, check.names = FALSE)
# Drop unnamed columns (a trailing comma in the CSV creates one)
grav_raw <- grav_raw[, !is.na(names(grav_raw)) & nzchar(trimws(names(grav_raw))), drop = FALSE]
# Find the date and gravimetric columns whatever their exact names
pick <- function(candidates, what) {
  hit <- names(grav_raw)[tolower(names(grav_raw)) %in% tolower(candidates)][1]
  if (is.na(hit)) stop("Could not find the ", what, " column. Columns in the file: ",
                       paste(names(grav_raw), collapse = ", "),
                       "\nAdd the right name to the list in pick() and run again.")
  hit
}
date_col <- pick(c("col_date", "Date", "date", "Sampling_date", "sampling_date", "start_date", "Date_sampled"), "date")
grav_col <- pick(c("final PM2.5 conc", "Gravimetric", "pm25_grav", "grav", "gravimetric_pm25", "PM2.5", "pm25",
                   "PM25", "Concentration", "conc", "grav_pm25"), "gravimetric PM2.5")
cat("Using columns:", date_col, "(date) and", grav_col, "(gravimetric PM2.5)\n")
parse_d <- function(x) {                        # handles 2025-03-04, 04/03/2025 and 2025/03/04
  x <- substr(as.character(x), 1, 10)
  d <- suppressWarnings(as.Date(x))
  if (any(is.na(d) & !is.na(x))) d <- as.Date(lubridate::parse_date_time(x, c("Ymd", "dmY", "mdY")))
  d
}
grav <- grav_raw %>%
  transmute(date = parse_d(.data[[date_col]]), gravimetric = as.numeric(.data[[grav_col]])) %>%
  filter(!is.na(gravimetric), !is.na(date))
# Duplicate samples: on some dates two filters ran side by side. The first sample listed is the primary one;
# the second is a duplicate for precision and is not used as a separate window.
n_dup <- sum(duplicated(grav$date))
grav <- grav %>% distinct(date, .keep_all = TRUE)
cat(sprintf("Duplicate samples set aside: %d (one primary sample kept per date)\n", n_dup))
cat(sprintf("Gravimetric samples read: %d (%s to %s)\n", nrow(grav), min(grav$date), max(grav$date)))

# Is the date the day sampling STARTED or the day the filter was COLLECTED?
# Check: the Oizom 10:00-10:00 mean should track gravimetric best under the
# right alignment. "start" means the window is 10:00 on the date to 10:00 next day.
date_is <- "start"                              # set to "end" if col_date is the collection day
oz_day10 <- oz %>%
  mutate(t_loc = with_tz(datetime, tz_local),
         win = as.Date(t_loc, tz = tz_local) - ifelse(hour(t_loc) < 10, 1, 0)) %>%
  group_by(win) %>% summarise(oz = mean(pm25, na.rm = TRUE), .groups = "drop")
align_check <- sapply(c(start = 0, end = 1), function(k) {
  m <- grav %>% mutate(win = date - k) %>% inner_join(oz_day10, by = "win")
  cor(m$gravimetric, m$oz, method = "spearman", use = "complete.obs")
})
cat(sprintf("Alignment check (Spearman, gravimetric vs Oizom): date = start %.2f | date = end %.2f\n",
            align_check["start"], align_check["end"]))
if (align_check["end"] > align_check["start"] + 0.1 && date_is == "start")
  warning("The data fit better if col_date is the collection (end) day. Check, and set date_is <- 'end'.")
if (date_is == "end") grav <- grav %>% mutate(date = date - 1)   # convert to window start

#---- Average every instrument over the same 10:00-10:00 window ----
# A record at time t belongs to the window that starts at 10:00 on date d,
# where d is the local date of t, minus one day if t is before 10:00.
win_of <- function(t) {
  t_loc <- with_tz(t, tz_local)
  as.Date(t_loc, tz = tz_local) - ifelse(hour(t_loc) < 10, 1, 0)
}
pa_win <- pa %>%
  mutate(win = win_of(timestamp)) %>%
  group_by(win) %>%
  summarise(pa = mean(pm25_cf1, na.rm = TRUE), n_pa = sum(!is.na(pm25_cf1)), .groups = "drop")
pa_full <- as.numeric(quantile(pa_win$n_pa, 0.9))           # records in a typical full window

oz_win <- oz %>%
  mutate(win = win_of(datetime)) %>%
  group_by(win) %>%
  summarise(oizom = mean(pm25, na.rm = TRUE),
            T  = mean(temperature[!met_bad], na.rm = TRUE),
            RH = mean(humidity[!met_bad], na.rm = TRUE),
            n_oz = sum(!is.na(pm25)), n_met = sum(!met_bad & !is.na(humidity)), .groups = "drop")

gw_all <- grav %>%
  left_join(pa_win, by = c("date" = "win")) %>%
  left_join(oz_win, by = c("date" = "win"))
gw <- gw_all %>%
  filter(n_pa >= min_frac_day * pa_full,          # 75% completeness, as for daily data
         n_oz >= min_frac_day * 96, n_met >= min_frac_day * 96) %>%
  mutate(AH = abs_hum(T, RH)) %>%
  filter(!is.na(pa), !is.na(T), !is.na(RH), !is.na(oizom))
cat(sprintf("Windows with complete PurpleAir, Oizom and meteorology: %d of %d\n", nrow(gw), nrow(grav)))
save_csv(gw, "table_S8_filter_window_data.csv")      # the data behind Table S8

#---- Leave-one-out validation ----
loocv_lm <- function(f, d) sapply(seq_len(nrow(d)), function(i)
  predict(lm(f, data = d[-i, ]), newdata = d[i, ]))
metrics_plus <- function(o, p) c(
  metrics_of(o, p),
  MAPE       = 100 * mean((abs(p - o) / o)[o > 0]),          # undefined for o <= 0
  sMAPE      = 100 * mean(2 * abs(p - o) / (abs(o) + abs(p))),
  median_APE = 100 * median((abs(p - o) / o)[o > 0]),
  MAPE_above2 = 100 * mean((abs(p - o) / o)[o >= 2]),   # excludes days below 2 ug m-3
  n_above2   = sum(o >= 2))

grav_models <- list(
  "Gravimetric ~ PurpleAir + T + RH" = gravimetric ~ pa + T + RH,
  "Gravimetric ~ PurpleAir + T + AH" = gravimetric ~ pa + T + AH,
  "Gravimetric ~ PurpleAir"          = gravimetric ~ pa,
  "Gravimetric ~ Oizom"              = gravimetric ~ oizom)
grav_table <- bind_rows(lapply(names(grav_models), function(nm)
  tibble(model = nm, !!!as.list(metrics_plus(gw$gravimetric, loocv_lm(grav_models[[nm]], gw))))))

# For comparison: Oizom values scored directly against gravimetric (no fitting).
# Shows how a biased prediction can have a positive r2 but a negative R2.
grav_table <- bind_rows(grav_table,
  tibble(model = "Oizom values, unfitted", !!!as.list(metrics_plus(gw$gravimetric, gw$oizom))))

save_csv(grav_table, "table_S8_gravimetric_target_models.csv")
print(grav_table %>% select(any_of(c("model", "n", "RMSE", "MAE", "NMAE_pct", "MBE", "R2", "r2",
                                     "MAPE", "sMAPE", "median_APE", "MAPE_above2", "n_above2"))),
      width = Inf)
cat("Saved table_S8_gravimetric_target_models.csv and table_S8_filter_window_data.csv in",
    normalizePath(out_dir), "\n")
