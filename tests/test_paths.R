# Run from the repository root with: Rscript tests/test_paths.R
local({
  source("config/paths.R", local = TRUE)
  vg_paths$raw_root <- file.path(tempdir(), "var-groups-raw")
  vg_paths$raw_layout <- "repository"
  cases <- c(
    "55004" = "scenario01_no_tradeoff",
    "60101" = "scenario02_strong_tradeoff",
    "60296" = "scenario02_weak_tradeoff",
    "40175" = "scenario03_recombination_load",
    "10086" = "scenario04_fitness_recombination"
  )
  for (id in names(cases)) {
    stopifnot(identical(
      vg_database_path(as.integer(id)),
      file.path(vg_paths$raw_root, unname(cases[id]),
                paste0("sim_", id), "outputs", paste0("sim_", id, "_r0_sd.sqlite"))
    ))
  }
  stopifnot(identical(
    vg_database_path(55004, replicate = 4),
    file.path(vg_paths$raw_root, "scenario01_no_tradeoff", "sim_55004",
              "outputs", "sim_55004_r4_sd.sqlite")
  ))
  stopifnot(inherits(try(vg_database_path(99999), silent = TRUE), "try-error"))

  vg_paths$raw_layout <- "historical"
  stopifnot(identical(
    vg_database_path(55004, replicate = 4),
    file.path(vg_paths$raw_root, "seasonal", "semi-open", "sim_55004",
              "sqlitesDir", "sim_55004_r4_sd.sqlite")
  ))
  stopifnot(identical(
    vg_database_path(55004, seasonality = "nonseasonal", openness = "closed",
                     prefix = "example"),
    file.path(vg_paths$raw_root, "nonseasonal", "closed", "example_55004",
              "sqlitesDir", "example_55004_r0_sd.sqlite")
  ))

  task_output <- tempfile("var-groups-path-test-")
  on.exit(unlink(task_output, recursive = TRUE), add = TRUE)
  vg_paths$processed_root <- file.path(task_output, "processed")
  vg_paths$figure_root <- file.path(task_output, "figures")
  processed <- vg_processed_dir("notradeoff", "seasonal", "semi-open", "PTS",
                                create = TRUE)
  figures <- vg_figure_dir("notradeoff", "10-31-2026", create = TRUE)
  stopifnot(dir.exists(processed), dir.exists(figures))
  stopifnot(endsWith(processed, "/"), endsWith(figures, "/"))
  stopifnot(identical(
    processed,
    paste0(file.path(task_output, "processed", "notradeoff", "seasonal",
                     "semi-open", "PTS"), "/")
  ))
  cat("Path checks passed for both layouts, all five scenario folders, and output creation.\n")
})
