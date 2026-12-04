# Machine-learning calibration of PurpleAir PM2.5 in Pretoria, South Africa

R code for the calibration of daily PM2.5 from two co-located PurpleAir PA-II
sensors against an Oizom Dustroid near-reference monitor at the School of Health
Systems and Public Health, University of Pretoria (4 February 2025 to 31 March 2026).

Manuscript: Mokganya, M., Shirinde, J., Watne, Å., Bhuda, M., Hallquist, M., Molnár, P.
and Wichmann, J. Machine-learning calibration of low-cost PM2.5 sensors in Pretoria,
South Africa: humidity representation, validation design and the transfer of the
US EPA correction. *Air Quality, Atmosphere & Health* (under review).

## Scripts

Run in this order, in one R session, with the repository folder as the working directory:

| Script | What it does | Main outputs |
|---|---|---|
| `01_calibration.R` | Daily data with completeness and quality rules (local time, PurpleAir channel A/B check, meteorological faults), model fitting (MLR, random forest, neural network, each with RH or AH), four validation schemes, block-bootstrap CIs, Diebold-Mariano tests, seed sensitivity and errors by season, humidity and concentration | Table 2, Tables S1-S7, `heldout_predictions.csv` |
| `02_table_S8_gravimetric.R` | Gravimetric-target models over the exact 10:00-10:00 filter windows, leave-one-out validation | Table S8 |
| `03_figures.R` | Figures 2, 3, 7 and 8 | PDF figures |

All outputs are written to `revision_outputs/`.

## Input data

The data are owned by the University of Pretoria and are **not included** in this
repository. They are available from the corresponding author on reasonable request,
subject to institutional approval. To run the code, place the following files in `data/`:

| File | Content | Required columns |
|---|---|---|
| `data/purpleair_clean.rds` | PurpleAir records (2-min), both units | `timestamp` (POSIXct, UTC), `source` (`"Sensor1"`/`"Sensor2"`), `pm25_cf1` (channel A, CF=1), `pm2_5_cf_1_b` (channel B, CF=1), `humidity` |
| `data/oizom_15min.rds` | Oizom 15-min records | `datetime` (POSIXct), `pm25`, `temperature`, `humidity` |
| `data/gravimetric_samples.csv` | One row per gravimetric filter | sampling start date (`col_date` or `Date`) and blank-corrected PM2.5 in µg m⁻³ (`final PM2.5 conc`, `Gravimetric` or `pm25_grav`) |

If `master_data_pa_clean` and `master_15min` already exist in the R session,
`01_calibration.R` uses them instead of reading the `.rds` files.

## Software

R 4.6.0 with ranger 0.18.0, nnet 7.3-20, dplyr 1.2.1, tidyr 1.3.2, lubridate 1.9.5
and ggplot2 4.0.3. Random seeds are set in the scripts (seed 1 for the reported
fits, seeds 1-10 for the sensitivity analysis, 42 for the random split and 2026 for
the bootstrap). `01_calibration.R` writes `session_info.txt` to the output folder.

## Licence

MIT (see `LICENSE`).

## Contact

Matome S. Mokganya, School of Health Systems and Public Health, University of Pretoria
(matome.mokganya@tuks.co.za)
