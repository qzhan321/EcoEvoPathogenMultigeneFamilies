# Agent-based simulation models

This directory contains the two model variants used for the manuscript simulations.
Choose the variant associated with the scenario below; the Slurm launchers already
make this choice.

| Scenario | Model directory | Launcher in `simulation/launchers/` |
| --- | --- | --- |
| 1: no trade-off | [standard/](standard/) | `launch_scenario01_no_tradeoff.sbatch` |
| 1: additional replicates | [standard/](standard/) | `launch_scenario01_additional_replicates.sbatch` |
| 2: strong transmissibility-duration trade-off | [standard/](standard/) | `launch_scenario02_strong_tradeoff.sbatch` |
| 2: weak transmissibility-duration trade-off | [time_series/](time_series/) | `launch_scenario02_weak_tradeoff.sbatch` |
| 3: recombination-rate/recombination-load trade-off | [standard/](standard/) | `launch_scenario03_recombination_load.sbatch` |
| 4: absolute-fitness/recombination-rate trade-off | [time_series/](time_series/) | `launch_scenario04_fitness_recombination_tradeoff.sbatch` |

## Difference between the variants

The variants differ only in `src/varmodel.cpp`. The `time_series` variant
additionally records `group1NumGenes` and `group2NumGenes` in the SQLite
`summary` table and prints these counts in the run log. At each summary sample,
these quantities count gene copies by group across the repertoires of blood-stage
infections in each population; they are not counts of distinct gene types.

The source differences add this reporting without changing the event dynamics.

## Running the manuscript simulations

The simulation workflow is organized in three locations:

- [Parameter generators](../simulation/parameter_generators/) create the scenario
  parameter CSV files.
- [Run inputs](../simulation/run_inputs/) contain the parameter CSV files, the
  Python input generator and template, and the seasonal mosquito-distribution file.
- [Slurm launchers](../simulation/launchers/) prepare a separate working directory
  for each array task, generate its input, build the selected model, and run it.

Submit a launcher from the repository root on the cluster, for example:

```bash
sbatch simulation/launchers/launch_scenario01_no_tradeoff.sbatch
```

The launchers retain the historical Midway2 module names, partition, resource
requests, and array ranges. Adjust the cluster settings for the environment where
the jobs will run. If an allocation is required, pass `--account=YOUR_ACCOUNT`
to `sbatch`.

By default, the repository location is the directory from which `sbatch` is
called, and run directories are created below
`/scratch/midway2/$USER/EcoEvoPathogenMultigeneFamilies/`.
Set `REPO_DIR` or `SCRATCH_BASE` before submission to override these paths.

Each primary task creates:

```text
scenario_directory/sim_TASK_ID/
├── model_source/   # Copy of the selected model variant
├── run_inputs/     # Parameter CSVs, template, and generated inputs
├── run_models/     # Compiled model and generated C++ parameters
└── outputs/        # Simulation output databases
```

The Scenario 1 additional-replicates launcher uses the same run directory as
the primary launcher. Run it after replicate 0 completes; it generates and runs
replicates 1–4 for the selected parameter rows.

The parameter CSVs contain more rows than some of the historical launcher arrays
select. Inspect the array ranges when choosing which parameter settings to run.
New input generation draws fresh random seeds. Preserve the generated
`*_input.py` files, including their seeds, to reproduce individual realizations.

## Source files and inherited documentation

Each variant contains `src/`, the bundled SQLite source in `sqlite3/`, and
the Python scripts used to generate and compile the model. The compiled executable
is named `varRdiv`.

The build helpers use the Python interpreter that launched `build.py`, pass
compiler paths as separate arguments so spaces are supported, and return a
nonzero status if generation or compilation fails. These packaging changes
preserve the C++ model source and default optimization flags.

The inherited [standard model documentation](standard/README.md) and
[time-series model documentation](time_series/README.md) preserve the original
model description and attribution to Ed Baskerville. They include historical
names such as `varmodel2`; use the launcher paths and executable name above for
this repository layout.

The earlier model files that were directly under `ABM/` remain available in
the repository's Git history.
