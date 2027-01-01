source("R/evaluation_plot_utils.R")

context_path <- file.path(
  "output",
  "rfcde_mvpy20261222_fullbigger",
  "analysis",
  "plot_context.rds"
)
plot_context <- readRDS(context_path)

example_specs <- list(
  list(
    pitcher_name = "Bailey Ober",
    pitch_type = "CH",
    bat_side = NULL,
    event_keys = NULL,
    seed = 20261231L,
    n_examples = 10L,
    viz_subdir = "example2_viz_Ober_CH",
    cde_unit = "mass"
  ),
  list(
    pitcher_name = "Bailey Ober",
    pitch_type = "FF",
    bat_side = NULL,
    event_keys = NULL,
    seed = 20261231L,
    n_examples = 10L,
    viz_subdir = "example2_viz_Ober_FF",
    cde_unit = "mass"
  ),
  list(
    pitcher_name = "Bailey Ober",
    pitch_type = "ST",
    bat_side = NULL,
    event_keys = NULL,
    seed = 20261231L,
    n_examples = 10L,
    viz_subdir = "example2_viz_Ober_ST",
    cde_unit = "mass"
  ),
  list(
    pitcher_name = "Cristopher Sánchez",
    pitch_type = "SI",
    bat_side = NULL,
    event_keys = NULL,
    seed = 20261231L,
    n_examples = 10L,
    viz_subdir = "example2_viz_Sanchez_SI",
    cde_unit = "mass"
  ),
  list(
    pitcher_name = "Cristopher Sánchez",
    pitch_type = "CH",
    bat_side = NULL,
    event_keys = NULL,
    seed = 20261231L,
    n_examples = 10L,
    viz_subdir = "example2_viz_Sanchez_CH",
    cde_unit = "mass"
  )
)

created_paths <- lapply(example_specs, function(spec) {
  pitcher_name <- spec$pitcher_name
  spec$pitcher_name <- NULL
  do.call(
    plot_pitcher_examples,
    c(
      list(pitcher_name = pitcher_name, plot_context = plot_context),
      spec
    )
  )
})

print(created_paths)
