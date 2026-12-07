# Malaria var-gene transmission model — main branch

This branch contains a single C++ agent-based model directly under `ABM/`.
It represents *Plasmodium falciparum* transmission, host immunity, and evolution
of multigene repertoires. It extends the original framework documented by
Ed Baskerville in 2017; that date describes the inherited documentation,
not the current functionality.

For the manuscript's four scenarios, complete parameter grids, launchers,
analyses, and plots, use the
[scientific-reports-submission branch](https://github.com/qzhan321/EcoEvoPathogenMultigeneFamilies/tree/scientific-reports-submission).
That branch separates archived simulation sources into `ABM/standard/` and
`ABM/time_series/`. Those directories do not exist on this version of `main`.

## Model representation

Hosts belong to one or more explicitly simulated populations. Strains carry
`N_GENES_PER_STRAIN` genes, each represented by an ordered allele vector of
length `N_LOCI`. Genes have a group label, functionality value, mitotic
recombination rate, transmissibility multiplier, and expression-duration trait.
The two groups are stored as `upsGroup = 0` and `1`, corresponding to groups
1 and 2 in the manuscript. Group labels refer to the trait classes defined in
each scenario, which we use to explore hypotheses about differences between
upsA and upsB/C.

Infections pass through a nontransmissible liver stage and sequential
blood-stage gene expression. The expression order is shuffled per infection
unless `HIGH_FUNCTION_EXPRESS_FIRST` is enabled. Host replacement maintains
population size. With receptor partitioning disabled, `MAX_LIVER_MOI` and
`MAX_ACTIVE_MOI` govern establishment at the liver and blood stages.

The simulation advances through discrete events in continuous time using
indexed event queues. Events include transmission, expression transitions,
mutation, mitotic recombination, immunity loss, host death, and optional
immigration or interventions.

## Spatial coupling and transmission

Populations are coupled. A donor is drawn from the population whose biting
event occurs. Recipient population `j` for donor population `i` is selected
with weight `N_HOSTS[j] * DISTANCE_MAT[i][j]^(-DIST_POWER)`; the recipient
host is drawn uniformly within that population. The matrix needs positive
within-population and between-population entries. Cross-population bites are
distinct from immigration from an external regional gene pool.

When scheduling the next bite, `update_biting_time` calculates the rate as

~~~text
BITING_RATE_MEAN[i] * N_HOSTS[i] * seasonal_multiplier
~~~

If `DAILY_BITING_RATE_DISTRIBUTION` has `T_YEAR` entries, the multiplier is
the vector entry for the current day. Otherwise, the code uses
`1 + amplitude * cos(2*pi*(now/T_YEAR - phase))`. An active IRS multiplier is
applied afterward. The next waiting time is exponentially distributed with
the calculated rate; this expression is not the mean waiting time.

Only active blood-stage infections can be transmitted. Without receptor
partitioning, an infection's transmission probability is
`GENE_TRANSMISSIBILITY * active_gene->avTransRate`, divided by the donor's
active-infection count if `COINFECTION_REDUCES_TRANSMISSION` is enabled.
Different parental strains sampled from the source set produce recombinant
repertoires by reassorting existing genes; identical parents transmit an
unchanged repertoire.

External immigration, when enabled, introduces strains from the regional
gene pool. Its rate scales with the current biting rate, the recorded
infected-bite fraction, and configured immigration/intervention factors.

## Gene traits, immunity, and innovation

| Parameters | Role |
| --- | --- |
| `GROUP_GENE_RATIOS`, `FIX_GENE_RATIO` | Initial repertoire composition and whether newly assembled repertoires retain a fixed composition |
| `FUNCTION_CATEGORY`, `DURATION_CATEGORY`, `FUNC_DUR_DIRECT_SPECIFIFICATION` | Assign group-specific transmission and expression-duration traits directly, or use the implemented trait relationship |
| `TRADE_OFF_S` | Determines how the gene-duration trait enters the expression-transition rate |
| `ECTOPIC_RECOMBINATION_RATE`, `RECOMB_UNIFORM_DIST` | Assign per-gene mitotic recombination rates |
| `GROUPS_DO_NOT_SHARE_ALLELE` | Separates initial allele pools and restricts mitotic recombination to within-group pairs |
| `RECOMBINATION_ON`, `RECOMBINATION_LOAD` | Enable mitotic recombination and determine handling of nonfunctional recombinant offspring |
| `MUTATION_RATE`, `ECTOPIC_RECOMBINATION_CREATE_NEW_ALLELE`, `P_ECTOPIC_RECOMBINATION_CREATE_NEW_ALLELE` | Control antigenic innovation |

The source uses `ECTOPIC_RECOMBINATION` for mitotic recombination. An eligible
gene pair's event-rate weight is the product of its per-gene rates. The total
infection rate sums these weights and is multiplied by `RECOMBINATION_ON`.
That switch does not disable repertoire reassortment during transmission.

Under `SPECIFIC_IMMUNITY`, hosts gain allele-specific memory after expression,
and recognition accelerates expression transitions. Genes at or below
`MINIMUM_FUNCTION` are skipped. `GENERAL_IMMUNITY` and `NEUTRALITY` also
exist; check their behavior for the intended experiment rather than inferring
it from the manuscript's specific-immunity simulations.

## Building and running this branch

The legacy helper requires C/C++ compilers, C++11, Git, and a working `python`
executable for the generator shebangs. It retains Linux link flags and shell
command construction; use paths without spaces. The submission branch provides
the updated, tested build helper.

Supply a complete Python or JSON input matching
[`src/parameters.hpp.template`](src/parameters.hpp.template). The inherited
`parameters-example.py` and `RdivTestTemplate.py` predate required parameters
and are not ready-to-run manuscript inputs.

From the repository root:

~~~bash
python ABM/build.py -p /absolute/path/to/complete_input.py -d /absolute/path/to/new_run
cd /absolute/path/to/new_run
./bin/varRdiv
~~~

The executable is `varRdiv`. Check that it was produced: this legacy helper
does not reliably propagate failed generator or compiler exit statuses.

A positive integer argument overrides `RANDOM_SEED`, for example
`/absolute/path/to/new_run/bin/varRdiv 1234`. Use a fresh output directory
for every run, including seed overrides; the model refuses an existing output
database. Relative database filenames resolve from the execution directory.

Parameters are compiled into `generated/parameters.hpp`. Lists become C++
initializer lists; strings representing enums are passed as tokens. Filename
values need embedded double quotes, for example
`SAMPLE_DB_FILENAME = '"samples.sqlite"'` in a Python input.

`MIDWAY_ARRAYJOBS_EXAMPLE.sbatch` is a historical example with specific users'
paths, allocation, and module settings. Use the submission branch's launchers
for the organized manuscript workflow.

## SQLite outputs and sampling

| Tables | Contents |
| --- | --- |
| `summary`, `summary_alleles` | Population-level infection, transmission, repertoire, gene, and allele summaries |
| `sampled_infections` | Active blood-stage infections in sampled hosts, including host/population IDs, strain, and currently expressed gene |
| `sampled_strains`, `sampled_genes`, `sampled_alleles` | Repertoire membership, gene metadata, and allele identities |
| `sampled_immunity` | Stored allele-specific immune-memory entries for sampled hosts |
| `sampled_duration` | Recorded durations of cleared infections |
| `extinct_genes`, `extinct_geneAlleles` | Extinct gene-variant metadata and allele identities |

This branch also writes `group1NumGenes` and `group2NumGenes` to `summary`.
They count gene copies in repertoires of active blood-stage infections, not
unique variants or currently expressed genes alone. `OUTPUT_HOSTS`,
`OUTPUT_STRAINS`, and `OUTPUT_GENES` control additional history tables.

`HOST_SAMPLING_PERIOD` is a vector of within-year sampling days, combined
with `HOST_SAMPLING_START_YEAR`. Hosts are sampled independently with
probability `HOST_SAMPLE_SIZE / total_host_count`; this is an expected
sample size, not a fixed count of infected hosts. `sampled_immunity` has no
explicit zero-memory rows, and `sampled_infections` has no rows for hosts
without active blood-stage infections. Their union does not identify every
sampled host with neither memory nor active infection.

## Checkpoints, validation, and attribution

Checkpoint save/load routines exist, but are not a validated restart workflow
for every later extension. The manuscript input template disables checkpointing.
The submission branch's
[validation report](https://github.com/qzhan321/EcoEvoPathogenMultigeneFamilies/blob/scientific-reports-submission/docs/reproducibility_check_2026-12-06.md)
describes tested builds, simulations, analyses, and historical replay limits.

The inherited documentation credits Ed Baskerville's implementation of a model
by Qixin He, building on a model by Yael Artzy-Randrup implemented by
Ed Baskerville. This repository extends that framework with gene-group traits,
spatial coupling, and the experiments above. Earlier documentation remains in
Git history. Documentation reviewed against this branch's source:
7 December 2026.
