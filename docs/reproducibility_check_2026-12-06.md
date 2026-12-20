# Repository workflow validation — 6 December 2026

The organized repository was tested from temporary Git snapshots and clean local
clones, using new simulation runs and read-only copies of archived Midway data.
The tests found and corrected build, output-directory, and preprocessing-version
issues. They establish execution of the collected workflow on the tested inputs;
they do not establish exact replay of every historical stochastic trajectory.

## Results

| Check | Result |
| --- | --- |
| Four R parameter generators | Regenerated CSV files exactly match the included tables |
| Python input generation for five archived settings | All parameter values match the original inputs except newly drawn seeds |
| Shared path configuration | Historical and repository layouts pass path checks |
| Clean-clone portable simulations | All five cases pass, including both Scenario 2 trade-off strengths |
| Midway primary launchers | All five launchers complete 200-year low-contact test runs |
| Additional-replicates launcher | Replicates 1–4 complete; replicate 0's input checksum remains unchanged |
| Archived-input replay with final build helper | All five compiled parameter headers exactly match their archived headers; four runs match all scientific data tables |
| Scenario analysis and Figure 5 preprocessing | All 34 scripts execute on representative archived inputs |
| Numerical comparison of processed results | All 88 tested data objects across 54 generated RData files match archived values within tolerance |
| Plot execution | All nine scripts complete, producing ten PDFs for Figures 1–5 and S3–S7 |
| Figure 5 from regenerated representative inputs | PDF export completes |

The portable smoke runs use 80 hosts per population and one 360-day year.
They check compilation, execution, sampling, and database integrity rather than
the manuscript's full design. The final clean-clone checks used the finished
build helpers, including paths containing spaces.

Run the self-contained model smoke test with:

```bash
python3 tests/smoke_simulation.py --scenario all
```

## Corrections made during testing

### Build helpers

Both model variants now invoke their Python generators through
`sys.executable`. This fixes systems where `python3` exists but an unversioned
`python` command does not. Generation and compiler failures now propagate as
nonzero exit statuses; an intentionally failing compiler was checked.

Compiler arguments are passed as a list, supporting paths containing spaces.
The historical source-file and link-argument ordering, C++11 setting, and default
`-O2 -g` flags are retained. The Linux `-ldl` flag is omitted on macOS.
The C++ model source was not edited.

### Output directories

A fresh directory tree exposed missing intermediate folders that were already
present on the historical cluster. The affected R scripts now create output
directories recursively. Calculation and plotting expressions remain those of
the named archived sources.

### Scenario 4 preprocessing version

The initial source collection selected the root `groupRatioFitness1.R`–`3.R`
versions. Those versions omit the duration/transmissibility summaries and
replicate identifiers present in the saved figure inputs. This left missing
columns and missing replicate keys in the Figure 5 compilation.

The repository now uses the archived `04-23-2025/groupRatioFitness1.R`–`3.R`
versions. Their checksums were verified against Midway. They provide
`meanDur`, `varDur`, `meanTrans`, `varTrans`, and `rep`, and retain their
archived run-selection rules. The source manifest records this correction.
After rerunning these scripts and the Figure 5 compiler, all 88 compared data
objects match the stored results.

## Comparison of complete archived simulation runs

The final tests compiled the original per-run inputs unchanged, including their
original seeds, and ran for the original 200-year duration. All five generated
C++ parameter headers were identical to their archived versions.

SQLite comparisons canonicalized row ordering and excluded the machine-dependent
`summary.exec_time` column. All other columns in all 14 data tables were compared.
This compares database contents rather than the physical SQLite file bytes.

| Simulation ID | Scenario | Complete scientific-table match |
| --- | --- | --- |
| 55001 | 1 | Yes |
| 60101 | 2, strong trade-off | No |
| 60201 | 2, weak trade-off | Yes |
| 40101 | 3 | Yes |
| 10001 | 4 | Yes |

These deliberately small full-run comparisons use low contact rates. Several
runs become extinct before late host sampling. They do not validate every
endemic or high-transmission setting.

For run 60101, the first differing summary row occurs on day 41,820, approximately
116.17 simulated years. The archived executable, when rerun, also diverges from
the stored database at that point. Repeated executions on a diagnostic node
were internally repeatable. The cause of the historical mismatch was not
isolated, and exact cross-environment trajectory replay should not be promised.

An additional higher-transmission probe used run 55014's original input with
only `T_END` shortened to three years. It executed successfully but did not match
the stored run's early summary prefix; the first stored summary is at day 720.
This deliberately altered-duration probe is not a complete unchanged-input
replay. Its mismatch is retained in the records and reinforces the limitation
on blanket claims of bit-for-bit trajectory reproduction.

No test here establishes statistical equivalence of entire replicate
distributions or regenerates the complete simulation grid.

## Analysis and plotting data

Representative archived runs covered all three initial-composition batches in
each of the five scenario/strength combinations:

```text
Scenario 1:        55004, 55030, 55057
Scenario 2 strong: 60101, 60129, 60157
Scenario 2 weak:   60204, 60231, 60258
Scenario 3:        40101, 40130, 40158
Scenario 4:        10004, 10030, 10057
```

Only queried SQLite tables were copied for these checks; their stored rows and
columns were preserved. The analysis sweep used the saved databases, separately
from the new simulation/replay tests. Results were compared for the tested
simulation/replicate keys, allowing numerical tolerance of `1e-10` and ignoring
non-numerical object attributes and row ordering.

All 34 scripts ran. The resulting 54 RData files contain 88 compared data-frame
objects; every comparison passed. Figure 5 was also exported using the freshly
regenerated representative inputs.

All nine plotting entry points were separately tested with the full archived
processed figure inputs and the required raw-table copies. They produced ten
PDFs. Figures 1, 3, and 5 were rendered and visually inspected for successful
drawing and layout. A subsequent presentation update adds scripted panel letters
to Figures 1–5 and S5; all nine plotting entry points pass again, with exactly
the expected bold letters in the six affected exports. See the
[panel-letter update](panel_labels_2026-12-06.md). External artwork assembly and
identity with the manuscript's final PDFs remain author-review steps.

A separate local figure-data package was subsequently prepared with 54 archived
processed files, 63 SQLite subsets retaining 138 complete tables, and inputs and
compiled parameter headers for 336 simulation/replicate pairs. The 54 processed
files match their original Midway sources byte for byte. The smaller raw-table
selection removes validation-only copies and tables unused by the plots.
The package is approximately 171 MB compressed, remains outside Git history,
and is distributed as an asset of the `scientific-reports-v1.0.0` release.
Its reproduction wrapper was tested from a fresh archive extraction: all nine
plotting scripts complete and export ten PDFs, and input checksums remain
unchanged. Final Figure 5 and Supplementary Figure S5 exports were subsequently
regenerated on Midway with R 3.6.1 and verified against the manuscript artwork
on 20 December 2026. See the
[data-package guide](figure_data_package.md) and
[package test record](validation_2026-12-06/figure_data_package.json).

### Archived-input seed audit

The audit of the 336 preserved input/header pairs found three replicate-0 saved
seeds overwritten by the historical additional-replicates input generation:
55004 (7217165049 versus compiled 6812910309), 55005 (700333661 versus compiled
7184804998), and 55006 (5171789805 versus compiled 7969237234). Unchanged saved
inputs are preserved separately. Replay copies restore only these seeds, and
all 336 replay inputs regenerate headers identical to their archived headers.
No simulation outputs were altered. This settings audit does not change the
historical trajectory-replay limitations described above.

## Environments and operational notes

- Release-package validation environment (not the original Midway plotting
  environment): Apple arm64, Apple Clang 21.0.0, Python 3.9.6, R 4.5.3. R
  dependencies were installed into an isolated temporary library.
- Midway builds and simulations: CentOS 7.9, GCC 6.1.0, Python 3.7.0, one CPU per
  task. The final five-case replay array ran at most two tasks concurrently.
  The final Figure 5 and S5 PDFs identify their plotting environment as R 3.6.1.
- Scratch-space quota prevented new test writes. New outputs were placed in an
  isolated home-directory test workspace. Historical runs remained read-only.
- The user's default allocation had a zero-CPU limit on the selected partition;
  tests used another eligible allocation already associated with the user.

Selected Slurm records: primary tests 50364293–50364297; additional replicates
50364316; final archived-input replay array 50364371; higher-transmission final
probe 50364377. Compilation and simulation completed for the probe; its job
returned nonzero because its explicit numerical-equality assertion failed.

The validation work initially used temporary snapshot commits to exercise clean
cloning. The organized workflow was subsequently committed and pushed to the
public `scientific-reports-submission` branch.

## Test records

- [Analysis execution checks](validation_2026-12-06/analysis_checks.json)
- [Numerical analysis comparison](validation_2026-12-06/analysis_numeric_comparison.csv)
- [Plot execution checks](validation_2026-12-06/plot_checks.json)
- [Portable simulation checks](validation_2026-12-06/portable_smoke_checks.json)
- [Final complete simulation comparisons](validation_2026-12-06/simulation_comparison.json)
- [Exploratory executable repeatability checks](validation_2026-12-06/exploratory_determinism_checks.json)
- [Higher-transmission shortened-run probe](validation_2026-12-06/higher_transmission_probe.json)
- [R session information for the later macOS package-validation environment](validation_2026-12-06/R_sessionInfo.txt)

The records document workflow execution and its limits. Figure datasets and
original run inputs are now preserved in the separate local package.
Publication still requires final artwork review and public code/data release
references.
