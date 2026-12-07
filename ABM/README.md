# Agent-based simulation models

This branch contains the two archived C++ model variants used for the manuscript
simulations. Both represent *Plasmodium falciparum* transmission between coupled
host populations, sequential *var*-gene expression, allele-specific immunity,
and gene innovation. The supplied study inputs use 60 genes per repertoire,
two epitope loci per gene, two host populations, and 360-day years.

The [standard-model guide](standard/README.md) describes the implementation,
parameters, outputs, and direct-run instructions. The
[time-series guide](time_series/README.md) explains the additional reporting.
Both replace the inherited 2017 README with descriptions checked against the
current source on 7 December 2026, while preserving its attribution.

## Which model to use

| Scenario | Model directory | Launcher in `simulation/launchers/` |
| --- | --- | --- |
| 1: no trade-off | [standard/](standard/) | `launch_scenario01_no_tradeoff.sbatch` |
| 1: additional replicates | [standard/](standard/) | `launch_scenario01_additional_replicates.sbatch` |
| 2: strong transmissibility–duration trade-off | [standard/](standard/) | `launch_scenario02_strong_tradeoff.sbatch` |
| 2: weak transmissibility–duration trade-off | [time_series/](time_series/) | `launch_scenario02_weak_tradeoff.sbatch` |
| 3: recombination-rate/recombination-load trade-off | [standard/](standard/) | `launch_scenario03_recombination_load.sbatch` |
| 4: absolute-fitness/recombination-rate trade-off | [time_series/](time_series/) | `launch_scenario04_fitness_recombination_tradeoff.sbatch` |

The model source differs only in `src/varmodel.cpp`. The time-series variant
adds `group1NumGenes` and `group2NumGenes` to the SQLite `summary` table
and run log. They count gene copies across repertoires of active blood-stage
infections in each population, not unique gene variants. These source
differences add reporting without changing event dynamics.

## Running simulations

For a short local execution check, run from the repository root:

~~~bash
python3 tests/smoke_simulation.py --scenario 1
~~~

Use `--scenario all` to check both variants and all scenario/strength
combinations. The smoke tests override population sizes and run length; the
manuscript inputs configure 200 years.

The full workflow uses:

- [Parameter generators](../simulation/parameter_generators/) for scenario CSVs.
- [Run inputs](../simulation/run_inputs/) for the CSVs, Python input generator,
  complete template, and seasonal mosquito-distribution file.
- [Slurm launchers](../simulation/launchers/) to prepare, build, and run each
  array task in a separate directory.

For example, from the repository root on the cluster:

~~~bash
sbatch simulation/launchers/launch_scenario01_no_tradeoff.sbatch
~~~

The launchers retain the historical Midway2 module names, partition, resource
requests, and array ranges. Adjust those settings for the target cluster and
pass `--account=YOUR_ACCOUNT` to `sbatch` if needed.

By default, the repository location is the directory from which `sbatch`
is called. Run directories are created below
`/scratch/midway2/$USER/EcoEvoPathogenMultigeneFamilies/`.
Set `REPO_DIR` or `SCRATCH_BASE` before submission to override these paths.

Each primary task creates:

~~~text
scenario_directory/sim_TASK_ID/
├── model_source/   # Copy of the selected model variant
├── run_inputs/     # Parameter CSVs, template, and generated inputs
├── run_models/     # Compiled model and generated C++ parameters
└── outputs/        # Simulation output databases
~~~

Run the Scenario 1 additional-replicates launcher after the primary tasks
complete. It generates and runs replicates 1–4 for its selected parameter rows.
The CSV grids contain more rows than some launcher arrays select; the analysis
and plotting scripts retain their own inclusion rules.

New input generation draws fresh seeds. Preserve generated `*_input.py`
files and compiled `parameters.hpp` headers to record the settings actually
used. Exact replay of all historical stochastic trajectories is not guaranteed;
see the [validation report](../docs/reproducibility_check_2026-12-06.md).

## Implementation and source history

Each variant contains `src/`, bundled SQLite in `sqlite3/`, and Python
generation/build scripts. The executable is `varRdiv`.
The build helpers use the invoking Python interpreter, support paths with
spaces, and report generation/compiler failures.

Use complete generated scenario inputs. The inherited
`parameters-example.py` files predate required parameters and are not
ready-to-run examples for the current schema. The manuscript template disables
checkpointing; restart routines have not been validated for all later extensions.

Original attribution and the model lineage are recorded in the
[standard-model guide](standard/README.md). Earlier README versions and the
single-model layout that was directly under `ABM/` remain in Git history.
The main branch retains that older layout until the submission branch is merged;
its README documents that branch separately.
