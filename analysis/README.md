# Simulation analysis scripts

These 34 R scripts process simulation SQLite databases into the intermediate
datasets used by the manuscript figures. Filenames identify the scenario and
calculation; [SOURCE_MANIFEST.csv](SOURCE_MANIFEST.csv) records the original
sources and SHA256 checksums for both analysis and plotting scripts.

## Organization

| Folder | Scripts | Purpose |
| --- | ---: | --- |
| [scenario01/](scenario01/) | 9 | Host-immunity summaries, trait means and variances, and complete-gene type sharing |
| [scenario02/](scenario02/) | 4 | Group composition, fitness, and host immunity under the transmissibility-duration trade-off |
| [scenario03/](scenario03/) | 6 | Group composition, recombination, and host immunity under the recombination-load trade-off |
| [scenario04/](scenario04/) | 6 | Group composition, fitness, and immunity by functional gene group |
| [figure05/](figure05/) | 9 | Allele sharing, group susceptibility, final gene-group abundance, and compilation of Figure 5 inputs |

Names ending in `part01`, `part02`, and `part03` identify the original
simulation-ID batches. In Scenario 2, these parts span both strong and weak
trade-offs; they do not correspond to just one initial composition per part.

## Processing order

1. Run the scenario-specific summary scripts against the simulation databases.
2. For Figure 5, run the allele-sharing scripts for Scenarios 1 and 4 and the
   group-susceptibility and final-abundance calculations. The compilation script
   requires the allele-sharing outputs and the scenario-specific trait summaries.
3. Run the [plotting scripts](../plots/README.md) with their required intermediate
   datasets available.

The original complete-gene sharing outputs in `PTS/` and allele-sharing outputs
in `PTSAlleles/` represent different quantities. Keep these datasets separate.
The Figure 5 compilation script reads `PTSAlleles/`.

Scenario 4 composition/fitness preprocessing uses the archived `04-23-2025`
versions, which supply the duration/transmissibility summaries and replicate IDs
required by Figure 5. The older root versions omit those fields. This source
selection was verified by comparison with the saved intermediate datasets.

## Data paths and current status

All analysis and plotting scripts load the shared [path configuration](../config/README.md)
from `config/paths.R`. Set the raw database root and layout, processed-data root,
and figure-output root there or through environment variables. The configuration
supports both historical Midway `sim_ID/sqlitesDir/` locations and the new launchers'
scenario-specific `sim_ID/outputs/` locations.

The path update preserves the calculation code, simulation-ID selections,
replicates, and sampling times. Existing intermediate filenames and subdirectories
are retained, and output roots are created recursively when used.

All 34 scripts were executed on representative archived inputs during
[workflow validation](../docs/reproducibility_check_2026-12-06.md). All 88
compared data objects match the saved values within numerical tolerance.
Raw SQLite databases and intermediate figure-supporting datasets are not included
in this source collection.

## Dependencies and provenance

[R_packages.txt](R_packages.txt) lists the R packages imported or explicitly
referenced by the collected analysis and plotting scripts. It is a dependency
list rather than a record of historical package versions.

[SOURCE_MANIFEST.csv](SOURCE_MANIFEST.csv) uses paths relative to the repository
root in its `package_path` column and records original local source locations,
roles, associated figures, checksums, and version status. The 43 sourced R scripts
now use the shared path configuration; their original source checksums are retained,
and `packaged_sha256` records the current copies.
The local configuration and path checks are separate from these sourced scripts.
Simulation sources are documented separately in [ABM](../ABM/README.md).
