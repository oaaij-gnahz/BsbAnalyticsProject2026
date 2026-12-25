# Pitch-to-contact talent evaluation

To run existing analysis in a R terminal:
- First run `source("scripts/preapre_data.R")` - this downloads and preprocesses the batter event data, saving versioned RDS files under `output/preprocessed_data/`.
- Then run the following analysis scripts:
  - `source("scripts/fit_xlw3.R")` - Fit the xLW3 model from batted-ball characteristics to linear weights.
  - `source("scripts/fit_xgb.R")` - Predict batted-ball characteristics from pitch data (Trackman features) and perform group analysis and visualization. Run after `fit_xlw4.R`.
  - `source("scripts/fit_rfcde.R")` - Fit RFCDE model (currently still in process of debugging)