#%%
source("R/data_loader.R")
source("R/utils.R")
source("R/xlw3.R")

load(file="output/processed_data20261118.RData")
linear_weight <- read.csv("data/linear_weight.csv")
data_agg_battedball_with_lw <- lookup_linearweight(data_agg_battedball, linear_weight)
#%% calculate
# calcualte pitcher weak contact rate
pitcher_weak_contact_rate <- data_agg_battedball_with_lw |>
  dplyr::group_by(pitcher_id) |>
  dplyr::summarise(
    n_batted_balls = dplyr::n() - sum(is.na(launch_speed_angle)),
    n_weak_contact = sum(launch_speed_angle <= 3, na.rm = TRUE),
    weak_contact_rate = n_weak_contact / n_batted_balls
  )
# caclulate total pitcher linear weight
pitcher_avg_lw <- data_event |>
  get_batter_events_statsapi() |>
  lookup_linearweight(linear_weight) |>
  dplyr::group_by(pitcher_id) |>
  dplyr::summarise(
    batters_faced = dplyr::n(),
    lw_per_pa = mean(linear_weight)
  )

pitcher_stats_valid <- pitcher_avg_lw |>
  dplyr::left_join(pitcher_weak_contact_rate, by = dplyr::join_by(pitcher_id)) |>
  dplyr::filter(batters_faced >= 200)

fit_lm <- lm(lw_per_pa ~ weak_contact_rate, pitcher_stats_valid, weights = batters_faced)
summary(fit_lm)

valid <- pitcher_stats_valid |>
  dplyr::filter(
    is.finite(weak_contact_rate),
    is.finite(lw_per_pa)
  ) |>
  dplyr::arrange(pitcher_id)

n_decile <- ceiling(nrow(valid) * 0.10)

lowest_rate <- valid |>
  dplyr::arrange(weak_contact_rate, pitcher_id) |>
  dplyr::slice_head(n = n_decile) |>
  dplyr::mutate(group = "Lowest weak-contact rate")

highest_rate <- valid |>
  dplyr::arrange(dplyr::desc(weak_contact_rate), pitcher_id) |>
  dplyr::slice_head(n = n_decile) |>
  dplyr::mutate(group = "Highest weak-contact rate")

decile_summary <- dplyr::bind_rows(lowest_rate, highest_rate) |>
  dplyr::group_by(group) |>
  dplyr::summarise(
    pitchers = dplyr::n(),
    avg_weak_contact_rate = mean(weak_contact_rate),
    avg_lw_per_pa = mean(lw_per_pa),
    bf_weighted_lw_per_pa = stats::weighted.mean(lw_per_pa, batters_faced),
    .groups = "drop"
  )

decile_summary
decile_summary$bf_weighted_lw_per_pa[1] -
  decile_summary$bf_weighted_lw_per_pa[2]