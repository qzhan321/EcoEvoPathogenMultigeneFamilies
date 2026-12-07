# Shared data paths. Run analysis and plotting scripts from the repository root.
# Override these values with environment variables or edit the defaults here.
vg_paths <- list(
  raw_root = path.expand(Sys.getenv(
    "VARGROUPS_RAW_ROOT",
    unset = Sys.getenv("SCRATCH_BASE", unset = file.path("data", "raw"))
  )),
  raw_layout = Sys.getenv("VARGROUPS_RAW_LAYOUT", unset = "repository"),
  processed_root = path.expand(Sys.getenv(
    "VARGROUPS_PROCESSED_ROOT", unset = file.path("data", "processed")
  )),
  figure_root = path.expand(Sys.getenv(
    "VARGROUPS_FIGURE_ROOT", unset = file.path("results", "figures")
  ))
)

if (!vg_paths$raw_layout %in% c("repository", "historical")) {
  stop("VARGROUPS_RAW_LAYOUT must be 'repository' or 'historical'.")
}

# Keep a trailing slash because the original scripts append data filenames.
vg_directory <- function(root, ..., create = FALSE) {
  directory <- file.path(root, ...)
  if (create) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) {
      stop("Could not create output directory: ", directory)
    }
  }
  paste0(sub("/+$", "", directory), "/")
}

vg_processed_dir <- function(..., create = FALSE) {
  vg_directory(vg_paths$processed_root, ..., create = create)
}

vg_figure_dir <- function(..., create = FALSE) {
  vg_directory(vg_paths$figure_root, ..., create = create)
}

# Match the scenario directory names used by simulation/launchers/.
vg_scenario_directory <- function(num) {
  if (num >= 55001 && num <= 55096) return("scenario01_no_tradeoff")
  if (num >= 60101 && num <= 60196) return("scenario02_strong_tradeoff")
  if (num >= 60201 && num <= 60296) return("scenario02_weak_tradeoff")
  if (num >= 40101 && num <= 40196) return("scenario03_recombination_load")
  if (num >= 10001 && num <= 10096) return("scenario04_fitness_recombination")
  stop("No repository-layout scenario mapping for simulation ID: ", num)
}

vg_database_path <- function(num, replicate = 0, seasonality = "seasonal",
                             openness = "semi-open", prefix = "sim") {
  run_name <- paste0(prefix, "_", num)
  filename <- paste0(run_name, "_r", replicate, "_sd.sqlite")
  if (vg_paths$raw_layout == "historical") {
    return(file.path(vg_paths$raw_root, seasonality, openness,
                     run_name, "sqlitesDir", filename))
  }
  if (seasonality != "seasonal" || openness != "semi-open") {
    stop("The repository launchers use the seasonal/semi-open configuration.")
  }
  file.path(vg_paths$raw_root, vg_scenario_directory(num),
            run_name, "outputs", filename)
}
