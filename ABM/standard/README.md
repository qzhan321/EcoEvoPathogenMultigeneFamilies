# Standard model variant

This directory contains the archived C++ agent-based model used for Scenario 1
(no trade-off), Scenario 2 with a strong transmissibility–duration trade-off,
and Scenario 3 (mitotic recombination rate versus recombination load).
The [model overview](../README.md) maps all four scenarios to their launchers.
Scenario 2 with a weak trade-off and Scenario 4 use the
[time-series variant](../time_series/README.md).

The model extends the malaria *var*-gene framework originally documented by
Ed Baskerville in 2017. This README describes the code and manuscript workflow
present in this branch, reviewed on 7 December 2026.

## Run the model

Run commands from the repository root. A small, isolated execution check is:

~~~bash
python3 tests/smoke_simulation.py --scenario 1
~~~

Use `--scenario 2-strong` or `--scenario 3` for the other standard-model
cases. These tests use 80 hosts per population and one 360-day year, record the
overrides, and check compilation and SQLite output. They do not reproduce the
200-year manuscript experiments.

For manuscript runs on Slurm, use the
[scenario launchers](../../simulation/launchers/), for example:

~~~bash
sbatch simulation/launchers/launch_scenario01_no_tradeoff.sbatch
~~~

The launchers select this model, copy it into an isolated run directory, generate
inputs, compile, and execute it. Their Midway2 modules and resource requests
need adapting for other clusters.

For a direct run without Slurm, the following generates one complete Scenario 1
input and runs its full configured simulation:

~~~bash
task_run=$(mktemp -d)
cp -R simulation/run_inputs "$task_run/run_inputs"
(
  cd "$task_run/run_inputs/actualRuns"
  python3 writeParameters.py -p paramsNoTradeoff.csv -i parameters-template.py \
    -n 55001 -r 1 -x sim -s -o semi-open
)
python3 ABM/standard/build.py \
  -p "$task_run/run_inputs/actualRuns/sim_55001_r0_input.py" \
  -d "$task_run/model"
mkdir "$task_run/outputs"
(
  cd "$task_run/outputs"
  "$task_run/model/bin/varRdiv"
)
~~~

This uses the supplied 200-year settings and draws a new seed; use the smoke
test above for a short check. The [validation report](../../docs/reproducibility_check_2026-12-06.md)
describes the tested environments and limits of historical trajectory replay.

### Build and parameter files

The build requires Python 3 and C/C++ compilers with C++11 support. SQLite source
is bundled. `build.py` uses the active Python interpreter for code generation,
supports paths with spaces, and propagates generator/compiler failures.

A complete Python or JSON input supplies the names and types in
[`src/parameters.hpp.template`](src/parameters.hpp.template). The build
generates `generated/parameters.hpp` and `generated/managers/*.cpp`,
copies source/provenance files, and produces `bin/varRdiv`.
Parameters are compiled constants; changing them requires a new build, except
for a positive integer seed override passed to the executable.

Python lists become C++ initializer lists; enum strings are passed as C++
tokens. Filename values require embedded quotes, for example
`SAMPLE_DB_FILENAME = '"samples.sqlite"'`.
The inherited `parameters-example.py` is incomplete for the current schema.
Use [the scenario template](../../simulation/run_inputs/actualRuns/parameters-template.py)
with its CSVs and generator, or the smoke-test workflow.

Use a fresh build and output directory for each run. The model refuses an
existing output database, and relative database paths resolve from the
execution directory. A seed override such as
`/absolute/path/to/model/bin/varRdiv 1234` must also run in a fresh output
directory. Preserve the generated input and compiled header to record a run's
actual settings and seed.

## Biological and spatial representation

Hosts belong to explicitly coupled populations. Strains carry
`N_GENES_PER_STRAIN` genes, and each gene is represented by `N_LOCI` ordered
epitope loci with discrete alleles. The supplied manuscript inputs use 60 genes,
two loci, two host populations, and a 360-day year.

Genes store `upsGroup`, `is_functional`, `recombRate`, `avTransRate`,
and `dur`, as well as their allele vector and origin metadata. The stored
group labels 0 and 1 correspond to manuscript groups 1 and 2. Group labels
refer to the trait classes defined in each scenario, which we use to explore
hypotheses about differences between upsA and upsB/C.

For directly assigned traits, `avTransRate` is functionality multiplied by
the group's `FUNCTION_CATEGORY`, and `dur` is functionality multiplied by
`DURATION_CATEGORY`. The infection's baseline transmissibility also includes
`GENE_TRANSMISSIBILITY`. The manuscript's gene-level absolute fitness,
`Td`, denotes transmissibility times expression duration, excluding the
population contact rate. It is not the stored `is_functional` value.
Immune recognition can shorten realized expression.

Infections enter a nontransmissible liver stage and then express genes
sequentially. Their expression order is shuffled unless
`HIGH_FUNCTION_EXPRESS_FIRST` is enabled. With receptor partitioning disabled,
`MAX_LIVER_MOI` and `MAX_ACTIVE_MOI` constrain establishment at the
respective stages. Hosts that die are replaced by immunologically naive hosts.

### Contact events and repertoire reassortment

At a bite from population `i`, a donor host is selected uniformly. Recipient
population `j` has weight
`N_HOSTS[j] * DISTANCE_MAT[i][j]^(-DIST_POWER)`; a recipient host is then drawn
uniformly within that population. Thus local and cross-population transmission
are both explicit. This coupling is separate from external regional immigration,
which is disabled in the manuscript inputs.

When scheduling a bite, the event rate is
`BITING_RATE_MEAN[i] * N_HOSTS[i] * seasonal_multiplier`. A daily vector of
length `T_YEAR` supplies the multiplier when present; otherwise the code
uses its sinusoidal fallback. Optional IRS factors multiply this rate.
The next waiting time is drawn from an exponential distribution with that rate.

With receptor partitioning disabled, an active infection is selected for
transmission with probability `GENE_TRANSMISSIBILITY * active_gene->avTransRate`,
divided by the donor's active-infection count when
`COINFECTION_REDUCES_TRANSMISSION` is enabled. Two strains are sampled with
replacement from the resulting source set for each transmitted repertoire.
Different parental strains exchange existing genes; identical parents transmit
unchanged. This meiotic repertoire reassortment is distinct from the mitotic
creation of new genes during blood-stage infection.

### Gene traits and immune memory

| Parameters | Meaning |
| --- | --- |
| `GROUP_GENE_RATIOS`, `FIX_GENE_RATIO` | Initial repertoire proportions and whether newly assembled repertoires retain fixed proportions |
| `FUNCTION_CATEGORY`, `DURATION_CATEGORY`, `FUNC_DUR_DIRECT_SPECIFIFICATION` | Group-specific traits assigned directly or through the implemented trait relationship |
| `TRADE_OFF_S` | Weight of the gene-duration trait in the expression-transition calculation |
| `CONTINUOUS_FUNCTION`, `MINIMUM_FUNCTION` | Functionality distribution and expression cutoff |
| `IMMUNITY_LOSS_RATE`, `TRANSITION_RATE_IMMUNE`, `TRANSITION_RATE_NOT_IMMUNE` | Immune-memory loss and gene-expression transition settings |

Under the supplied `SPECIFIC_IMMUNITY` mode, completion of expression adds
allele-specific memory. Recognition of a gene's epitopes accelerates switching;
genes with `is_functional <= MINIMUM_FUNCTION` are skipped. Both immune
recognition and the configured trait relationship affect expression duration.
The `GENERAL_IMMUNITY` and `NEUTRALITY` enums are inherited options, not
the selection modes validated by the manuscript workflow.

### Mitotic recombination, mutation, and load

The source retains the prefix `ECTOPIC_RECOMBINATION` for mitotic
recombination. Per-gene rates come from `ECTOPIC_RECOMBINATION_RATE` and
`RECOMB_UNIFORM_DIST`. An eligible pair has rate weight
`gene_i->recombRate * gene_j->recombRate`. The infection's total rate sums
the weights and is multiplied by `RECOMBINATION_ON`.
`GROUPS_DO_NOT_SHARE_ALLELE` separates initial allele pools and restricts
mitotic recombination to within-group pairs.

Recombination exchanges epitope alleles and can generate new alleles when
configured. Offspring functionality depends on parental sequence similarity
and the recombination settings. If `RECOMBINATION_LOAD` is false,
nonfunctional offspring do not replace their parental repertoire entries;
if true, they can remain in repertoires but are skipped during expression.
Mutation introduces a new allele at one randomly chosen locus of one gene.

Zero mitotic-recombination and mutation rates suppress new-gene generation in
Scenario 2. `RECOMBINATION_ON` governs mitotic events and does not disable
meiotic repertoire reassortment during transmission.

## Events and SQLite outputs

The simulation uses discrete events in continuous time. Separate indexed queues
track host death, bites, expression transitions, mutation, mitotic recombination,
and immune-memory loss, with additional events for enabled regional-pool,
intervention, sampling, verification, and checkpoint operations.

| Tables | Contents |
| --- | --- |
| `summary`, `summary_alleles` | Population infection/transmission counts and circulating strain, gene, and allele diversity |
| `sampled_infections` | Active blood-stage infections in sampled hosts |
| `sampled_strains`, `sampled_genes`, `sampled_alleles` | Sampled repertoire membership, gene metadata, and allele identities |
| `sampled_immunity` | Existing allele-specific memory entries in sampled hosts |
| `sampled_duration` | Recorded durations of cleared infections |
| `extinct_genes`, `extinct_geneAlleles` | Extinct gene-variant metadata and alleles |

The standard `summary` table has 11 columns and does not include
`group1NumGenes` or `group2NumGenes`; those two columns are added by the
time-series variant. `OUTPUT_HOSTS`, `OUTPUT_STRAINS`, and `OUTPUT_GENES`
control additional history tables.

`HOST_SAMPLING_PERIOD` is a vector of within-year days, combined with
`HOST_SAMPLING_START_YEAR`. Hosts are sampled independently with probability
`HOST_SAMPLE_SIZE / total_host_count`, so the realized sample size varies.
A sampled host without immune memory has no `sampled_immunity` rows, and a host
without active blood-stage infections has no `sampled_infections` rows.
Consequently, these tables alone do not identify every sampled host.

Checkpoint routines exist, but checkpoint restart has not been validated for
all later extensions. Checkpointing is disabled by the supplied manuscript
template. Preserve original outputs rather than assuming exact historical
trajectory replay across compilers or platforms.

## Source map and attribution

The main implementation is in [`src/varmodel.cpp`](src/varmodel.cpp):
`initialize_gene_pool`, `draw_random_destination_host`, `transmit`,
`get_gene_pair_recomb_rates`, `recombine_infection`,
`update_transition_time`, `sample_hosts`, and `write_summary` implement
the behavior described above. Data structures are in `src/datamodel/`;
event queues are in `src/util/EventQueue.hpp`.

The inherited documentation credits Ed Baskerville's implementation of a model
by Qixin He, building on a model by Yael Artzy-Randrup implemented by
Ed Baskerville. The current repository extends that framework with gene-group
traits, spatial coupling, and manuscript scenarios. The earlier README is
preserved in Git history.
