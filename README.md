# EcoEvoPathogenMultigeneFamilies

Simulation, analysis, and figure code for studying evolutionary trade-offs in
pathogen multigene families, using the *Plasmodium falciparum var* gene family.
The stochastic agent-based model represents transmission, host immunity, and the
evolution of parasite gene repertoires.

The study considers four scenarios: a baseline without trade-offs, a trade-off
between transmissibility and expression duration, a trade-off between mitotic
recombination rate and recombination load, and a trade-off between absolute fitness
and mitotic recombination rate.

## Repository contents

| Location | Contents |
| --- | --- |
| [ABM/](ABM/README.md) | Standard and time-series model variants and their scenario assignments |
| [simulation/parameter_generators/](simulation/parameter_generators/) | Four R scripts generating the scenario parameter tables |
| [simulation/run_inputs/](simulation/run_inputs/) | Parameter CSVs, Python input generator, input template, and seasonal mosquito-distribution input |
| [simulation/launchers/](simulation/launchers/) | Six Slurm launchers for the four scenarios and additional Scenario 1 replicates |
| [analysis/](analysis/README.md) | Scenario summaries and Figure 5 input calculations |
| [plots/](plots/README.md) | Figure 1–5 and Supplementary Figure S3–S7 plotting scripts |
| [config/](config/README.md) | Shared raw-data, processed-data, and figure-output paths |
| [tests/](tests/) | Checks for the shared path configuration |

[The figure map](plots/FIGURE_SCRIPT_MAP.csv) identifies the plotting entry point,
preprocessing, and data inputs for each figure. Supplementary Figures S1 and S2
are schematics; their editable artwork is not included in this code collection.

## Software requirements

- R and the packages listed in [analysis/R_packages.txt](analysis/R_packages.txt).
- Python 3.6 or later for the simulation input generator.
- C and C++ compilers with C++11 support for the model. SQLite source is bundled
  with each model variant.
- Git for cloning the repository and recording source information during builds.
- A Slurm cluster for the supplied launchers, with suitable compiler and Python
  modules available.

The launchers retain historical Midway2 module names, partition, and resource
requests. Adapt those settings to the execution environment and specify a Slurm
allocation if required. The R package list records dependencies rather than exact
historical package versions.

## Workflow

Run commands below from the repository root.

### 1. Install R packages and prepare parameter tables

To install the listed R dependencies:

```r
install.packages(scan("analysis/R_packages.txt", what = character(), quiet = TRUE))
```

The four parameter CSVs are already included in
`simulation/run_inputs/actualRuns/`. To regenerate them:

```bash
Rscript simulation/parameter_generators/scenario01_generate_no_tradeoff_parameters.R
Rscript simulation/parameter_generators/scenario02_generate_transmissibility_duration_tradeoff_parameters.R
Rscript simulation/parameter_generators/scenario03_generate_recombination_load_tradeoff_parameters.R
Rscript simulation/parameter_generators/scenario04_generate_fitness_recombination_tradeoff_parameters.R
```

### 2. Configure data locations

All analysis and plotting scripts load [config/paths.R](config/paths.R).
For new simulations, use the same scratch root for the launchers and analyses:

```bash
export SCRATCH_BASE="/scratch/midway2/$USER/EcoEvoPathogenMultigeneFamilies"
export VARGROUPS_RAW_ROOT="$SCRATCH_BASE"
export VARGROUPS_RAW_LAYOUT="repository"
```

Processed datasets default to `data/processed/`, and figure exports default to
`results/figures/`. See [the path guide](config/README.md) for overrides and
instructions for reading existing Midway outputs in their historical layout.

### 3. Run simulations

Choose the launcher for the required scenario using [the model guide](ABM/README.md).
For example, submit the primary Scenario 1 runs with:

```bash
sbatch simulation/launchers/launch_scenario01_no_tradeoff.sbatch
```

Pass `--account=YOUR_ACCOUNT` to `sbatch` if an allocation is required.
The Scenario 1 additional-replicates launcher is run after the primary runs
complete. It adds replicates 1–4 for its selected parameter rows.

The launchers retain their historical array selections; some arrays use fewer
parameter rows than the CSV grids contain. Analysis and plotting scripts also
retain their original inclusion rules.

### 4. Calculate summaries and generate figures

After the required simulation runs have completed, run the relevant analysis
scripts. For example, the Scenario 1 analyses and Figure 1 plot are:

```bash
for script in analysis/scenario01/*.R; do
  Rscript "$script"
done
Rscript plots/main/figure01_scenario01_no_tradeoff.R
```

See [the analysis guide](analysis/README.md) for processing order, including the
additional Figure 5 calculations, and [the plotting guide](plots/README.md) for
the other figures. Several plotting scripts also require raw SQLite databases.

## Data, provenance, and reproducibility

This repository contains code, parameter tables, the input template, and the
seasonal mosquito-distribution input. The separate figure-data archive contains
54 archived processed files, 63 SQLite table subsets, and original
per-run inputs and compiled parameter headers for 336 simulation/replicate pairs.
Its reproduction wrapper was tested from a freshly extracted archive and
generated ten quantitative figure PDFs. See the
[data-package guide](docs/figure_data_package.md) for contents, scope, and the
three restored replay seeds. The archive is kept outside Git history and is
publicly available from the
[`scientific-reports-v1.0.0` release](https://github.com/qzhan321/EcoEvoPathogenMultigeneFamilies/releases/tag/scientific-reports-v1.0.0).
Compatible code is pinned by the
[`scientific-reports-v1.0.0`](https://github.com/qzhan321/EcoEvoPathogenMultigeneFamilies/tree/scientific-reports-v1.0.0)
tag. The 20 December release records exact compatible code-file
checksums after the final Figure 5 and S5 labeling updates.

New input generation draws fresh random seeds. Reproducing individual published
stochastic realizations requires their original input files and seeds.
[The source manifest](analysis/SOURCE_MANIFEST.csv) records the original locations
and checksums of the collected analysis and plotting scripts, together with the
checksums of the repository versions after path configuration.

The code was tested from clean temporary clones using new simulations and
archived Midway data. All 34 analysis scripts execute; 88 processed data objects
match archived values for the tested runs, and all nine plotting scripts export.
Four of five complete original-input replays match all scientific data tables.
Exact historical trajectory reproduction is not universal, and the complete
simulation grid has not been regenerated. See the
[validation report](docs/reproducibility_check_2026-12-06.md) for methods, fixes,
test records, and limits. Final Figure 5 and S5 exports were matched to the
manuscript; a final full-PDF proof remains an author-review step.

The `.gitignore` excludes generated raw/processed data directories, default figure
exports, build artifacts, logs, and session metadata. It keeps parameter CSVs and
scripts visible to Git. The separate data package preserves the selected figure
inputs and original run settings; it does not contain the complete historical
raw-output collection.

## Checks

Run the shared-path checks without launching simulations:

```bash
Rscript tests/test_paths.R
```

These path checks cover both directory layouts, scenario mapping, replicate
filenames, and output-directory creation without running the model.

To build and run a small isolated simulation without Slurm:

```bash
python3 tests/smoke_simulation.py
```

Use `--scenario all` to exercise all four scenarios, including both Scenario 2
trade-off strengths. These smoke tests use 80 hosts per population and one
360-day year; their overrides are recorded in their generated parameter files.
They check execution and output structure and do not reproduce the manuscript's
full simulation design. The command prints the temporary directory containing
the inputs, build logs, and outputs.

## Attribution

The model extends earlier malaria *var*-gene simulation code. The
[model guide](ABM/standard/README.md) describes the implemented biology,
transmission, inputs, and outputs while preserving the original model lineage
and attribution to Ed Baskerville. The [model overview](ABM/README.md) maps the
two variants to manuscript scenarios and launchers.
