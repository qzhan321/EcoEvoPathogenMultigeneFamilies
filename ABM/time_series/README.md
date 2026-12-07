# Time-series model variant

This directory contains the archived model used for Scenario 2 with a weak
transmissibility–duration trade-off and Scenario 4 (absolute fitness versus
mitotic recombination rate). The [model overview](../README.md) lists their
launchers.

The biological dynamics, spatial coupling, gene traits, immunity, and build
interface are the same as in the [standard-model guide](../standard/README.md).
That guide describes the shared implementation and output tables. This README
records the additional reporting and the commands specific to this variant,
reviewed against the source on 7 December 2026.

## What differs from the standard variant

The model source differs only in `src/varmodel.cpp`. This variant adds two columns
to the SQLite `summary` table and prints the same counts in the run log:

| Column | Meaning |
| --- | --- |
| `group1NumGenes` | Copies of genes with `upsGroup == 0` in repertoires of active blood-stage infections in the population |
| `group2NumGenes` | Copies of genes with `upsGroup == 1` in those repertoires |

These are copy counts across infections, not numbers of distinct gene variants
or counts of currently expressed genes alone. The `summary` table has 13
columns, compared with 11 in the standard variant. The source difference adds
reporting and does not change event dynamics.

## Running this variant

From the repository root, run a short isolated check with either:

~~~bash
python3 tests/smoke_simulation.py --scenario 2-weak
python3 tests/smoke_simulation.py --scenario 4
~~~

Each command builds and runs a one-year model with 80 hosts per population and
checks the extra summary columns. These are execution checks rather than
reproductions of the complete manuscript experiments.

For the full configured Slurm runs:

~~~bash
sbatch simulation/launchers/launch_scenario02_weak_tradeoff.sbatch
sbatch simulation/launchers/launch_scenario04_fitness_recombination_tradeoff.sbatch
~~~

Adapt the Midway2 modules, allocation, partition, and resources for the target
cluster. The launchers generate complete inputs and select this model.

For a manual build with a complete generated input:

~~~bash
python3 ABM/time_series/build.py \
  -p /absolute/path/to/generated_input.py -d /absolute/path/to/new_model
~~~

Run `/absolute/path/to/new_model/bin/varRdiv` from a fresh output directory.
A positive integer argument overrides the compiled seed. Preserve the input
and `generated/parameters.hpp` for provenance. The inherited
`parameters-example.py` is incomplete for the current parameter schema;
use the scenario template and generator or the smoke-test workflow.

See the [standard-model guide](../standard/README.md) for sampling limitations,
disabled checkpointing, and the original model attribution, and the
[validation report](../../docs/reproducibility_check_2026-12-06.md) for historical
replay limits.
