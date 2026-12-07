# Data and figure paths

All manuscript analysis and plotting scripts load [paths.R](paths.R).
Run them from the repository root. Configure the three roots in that file,
or set the environment variables below before invoking R.

| Setting | Default | Purpose |
| --- | --- | --- |
| `VARGROUPS_RAW_ROOT` | `SCRATCH_BASE` if set, otherwise `data/raw` | Root containing simulation run directories |
| `VARGROUPS_RAW_LAYOUT` | `repository` | Select `repository` or `historical` |
| `VARGROUPS_PROCESSED_ROOT` | `data/processed` | Scenario summaries and Figure 5 input datasets |
| `VARGROUPS_FIGURE_ROOT` | `results/figures` | Figure exports |

Paths may be absolute or relative to the repository root. Original intermediate
filenames, scenario names, and dated subdirectories below these roots are retained.

## New simulations using the repository launchers

Use the same `SCRATCH_BASE` for submission and analysis:

```bash
export SCRATCH_BASE="/scratch/midway2/$USER/EcoEvoPathogenMultigeneFamilies"
export VARGROUPS_RAW_LAYOUT="repository"

# Submit the simulation jobs first and wait for the required runs to finish.
sbatch simulation/launchers/launch_scenario01_no_tradeoff.sbatch

# Then run the required analysis scripts, for example:
Rscript analysis/scenario01/scenario01_summarize_trait_means_and_variances_part01.R
```

In this layout, the configured raw root contains scenario-specific directories.
For example:

```text
$SCRATCH_BASE/scenario01_no_tradeoff/sim_55004/outputs/sim_55004_r0_sd.sqlite
```

The scenario directory is determined from the original simulation ID, using the
same names as the launchers. Strong and weak Scenario 2 runs use separate folders.
These launchers and the repository layout represent the seasonal/semi-open runs.

## Existing Midway simulation and processed outputs

To read the historical data without moving the databases:

```bash
export VARGROUPS_RAW_LAYOUT="historical"
export VARGROUPS_RAW_ROOT="/scratch/midway2/qizhan/PhD/projects/var-groups/fall2024/simulation/actualRuns"

# Use existing processed datasets as plotting inputs:
export VARGROUPS_PROCESSED_ROOT="/project2/pascualmm/QZ/PhD/projects/var-groups/fall2024/files/simulation/actualRuns"

# Keep newly generated figures in the local repository:
export VARGROUPS_FIGURE_ROOT="$PWD/results/figures"

Rscript plots/main/figure01_scenario01_no_tradeoff.R
```

The historical raw root is the `actualRuns` directory immediately above the
seasonality and openness folders:

```text
$VARGROUPS_RAW_ROOT/seasonal/semi-open/sim_55004/sqlitesDir/sim_55004_r0_sd.sqlite
```

Analysis scripts write summaries under `VARGROUPS_PROCESSED_ROOT`. For a
separate analysis rerun, set it to a fresh directory; plotting scripts must then
use that same root. Output directories are created recursively as needed.

## Data organization and checks

The helpers select paths only. They do not change which simulation IDs, replicates,
time points, populations, genes, or traits the scripts analyze. Missing-database
handling follows the original scripts; selecting a layout does not verify that all
required files are present.

Complete-gene PTS remains in `PTS/`, and allele-level sharing remains in
`PTSAlleles/`. Figure 5 inputs retain their `04-23-2025/` and
`05-24-2026/` subdirectories.

Run the path checks with:

```bash
Rscript tests/test_paths.R
```

These checks exercise both directory layouts and output-directory creation.
Running the complete analyses and comparing regenerated figures still requires
the simulation databases and intermediate datasets.
