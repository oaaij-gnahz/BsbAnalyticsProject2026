###
## Fit xLW3 from batted-ball characteristics and linear weights.
#%% load data -----------
source("R/data_loader.R")
source("R/utils.R")
source("R/xlw3.R")
REDO <- TRUE
data_dir_statsapi <- "./data"
data_dir_baseballsavant <- "./data"
proc_idstr <- "xgb20261222"
preproc_idstr <- "20261222"
data_agg_battedball <- readRDS(file.path(
  "output/preprocessed_data",
  sprintf("data_agg_battedball_%s.rds", preproc_idstr)
))

#%% fit xLW3
linear_weight <- read.csv("data/linear_weight.csv")
data_agg_battedball_with_lw <- lookup_linearweight(data_agg_battedball, linear_weight)
xgb_hparams <- list(
  max_depth = 5,
  min_child_weight = 15,
  learning_rate = 0.1
)
xlw3_model_path <- sprintf("output/xlw3_model_xgb_%s.rds", proc_idstr)
data_with_xlw3_path <- sprintf("output/battedball_with_xlw3_%s.rds", proc_idstr)
if (!REDO && file.exists(xlw3_model_path)) {
  xlw3_model <- readRDS(xlw3_model_path)
} else {
  print("Estimating XLW3")
  ts <- Sys.time()
  xlw3_model <- fit_xlw3(data_agg_battedball_with_lw, xgb_hparams)
  print(sprintf("XGBoost for XLW3 fitted in %.2f secs\n",
    as.numeric(difftime(Sys.time(), ts, unit = "secs"))
  ))
  saveRDS(xlw3_model, file = xlw3_model_path)
}

if (!REDO && file.exists(data_with_xlw3_path)) {
  data_with_xlw3 <- readRDS(data_with_xlw3_path)
} else {
  xlw3_preds <- predict_xlw3(data_agg_battedball_with_lw, xlw3_model)
  data_with_xlw3 <- data_agg_battedball_with_lw |>
    dplyr::mutate(xlw3 = xlw3_preds)
  saveRDS(data_with_xlw3, file = data_with_xlw3_path)
}

cat("xLW3 RMSE:", sqrt(mean((data_with_xlw3$linear_weight - data_with_xlw3$xlw3)^2)), "\n")
cat("xLW3 mean signed error:", mean((data_with_xlw3$linear_weight - data_with_xlw3$xlw3)), "\n")
cat("xLW3 mean abs error:", mean(abs(data_with_xlw3$linear_weight - data_with_xlw3$xlw3)), "\n")
