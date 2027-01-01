# Pitch-to-contact talent evaluation

## Introduction
[TODO]

## Running the scripts
To run existing analysis in a R terminal:
- First run `source("scripts/preapre_data.R")` - this downloads and preprocesses the batter event data, saving versioned RDS files under `output/preprocessed_data/`.
- Then run the following model fitting scripts:
  - `source("scripts/fit_xlw3.R")` - Fit the xLW3 model from batted-ball characteristics to linear weights.
  - `source("scripts/fit_xgb.R")` - Predict batted-ball characteristics from pitch data (Trackman features) and perform group analysis and visualization. Run after `fit_xlw3.R`.
  - `source("scripts/fit_rfcde_usePython.R")` - Fit RFCDE model (use Python multiprocessing to parallelize inference); this script filters rows for batted ball events with finite values in endog and exog columns, and then use 80% of data as training and 20% as heldout.
    - OR - `source("scripts/fit_rfcde_usePython_splithalf.R"`. This script splits data based on game dates rather than events, and then perform training and inference on each split. For example `split1` is the result where the 1st split serves as heldout and the rest serves as training data. Since the data are split based on game date, splits can have unequal number of batted ball events (games on the same date are guaranteed to be on the same split). A summary of splits will be produced as a .csv file. Default is split-half.
    - OR - `source("scripts/fit_rfcde_usePython_splithalf_stablization.R"`. This script splits data based on game dates rather than events, and then perform training and inference on progressively more splits in chronological order. The purpose is to test the stabilization of the model.
- Model interpretation
  - `scripts/method_comparison_multivariate3.R` - Calculate likelihood scores of RFCDE and the empirical-histogram baseline on train and held-out data. Also integrate xLW3 over both CDEs and compare RMSE, predictive R-squared, and Pearson's R at event and pitcher/pitch-type levels. Event-level held-out metrics include game-cluster bootstrap confidence intervals; results are saved under `output/rfcde_mvpy20261222_fullbigger/analysis/xxlw3_comparison/`.
  - `scripts/proc_cde_xxlw3.R` - Integrate xLW3 over the RFCDE CDE of batted-ball trajectories for "expected xLW3" ("xxLW3") based on the pitch itself. Prints RMSE, predictive R-squared, and Pearson's R at event and pitcher/pitch-type levels. Uses the `output/rfcde_mvpy20261222_fullbigger/` RFCDE results.
  - `scripts/plot_event_examples.R` - Visualize single events by specifying pitcher, pitch type and batter handedness.

