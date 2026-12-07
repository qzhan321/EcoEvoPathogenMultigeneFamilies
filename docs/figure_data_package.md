# Separate figure-data package

The local data-release candidate is stored in the submission directory's
`publication_data/` folder, alongside this repository. It is approximately
171 MB compressed and is deliberately kept outside Git. It has not been
deposited publicly; the final archive DOI and compatible code release are
pending.

The archive `figure_supporting_data_2026-12-06.tar.gz` contains:

- 54 original processed RData files containing 88 inventoried objects;
- 63 SQLite table subsets preserving 138 complete tables needed directly by
  the selected plotting scripts;
- saved Python inputs, compiled C++ parameter headers, and verified replay
  inputs for 336 simulation/replicate pairs;
- the four parameter-grid CSVs and seasonal mosquito-distribution input;
- figure-to-file mappings, object structures, run coverage, source locations,
  parameter and seed audits, SHA-256 checksums, and a plotting wrapper.

The processed files are preserved whole and contain some observations excluded
by the plotting scripts. The 336 pairs comprise 334 pairs represented in
processed objects and two additional raw plotting inputs. They are not a count
of plotted points or the complete historical simulation grid.

The raw SQLite files contain selected tables, not full databases. They support
the plotting queries but cannot replace the full original outputs for every
preprocessing script. The archive supplies processed files for direct plotting.
Supplementary Figures S1 and S2 require their separate schematic artwork.

## Use

Extract the data archive, install the packages in `analysis/R_packages.txt`,
and use the code snapshot identified by the archive's `CODE_MANIFEST.csv`.

The currently prepared archive matches commit
[`41bef4c21b4b55154e72a867dbf71f49f443c56a`](https://github.com/qzhan321/EcoEvoPathogenMultigeneFamilies/tree/41bef4c21b4b55154e72a867dbf71f49f443c56a).
Its compatibility check includes README hashes. In a separate clone used for
archive reproduction, select that snapshot before running the wrapper:

```bash
git checkout --detach 41bef4c21b4b55154e72a867dbf71f49f443c56a
```

The 7 December model-guide revisions change documentation, not the simulation,
analysis, or plotting code. The archive's compatible-code manifest still needs
refreshing against the final code release before public deposit.

With that code snapshot selected, run:

```bash
bash /path/to/figure_supporting_data_2026-12-06/reproduce_figures.sh \
  /path/to/EcoEvoPathogenMultigeneFamilies /path/to/new_figure_outputs
```

The wrapper checks code-file hashes, configures the shared input paths, and
runs all nine plotting entry points. It directs preview graphics to a null
device so a read-only code checkout can be used. Explicit figure exports
are unchanged. It refuses an existing output directory.

The current plotting scripts generate a–c panel letters for Figures 1–5 and a/b
for S5. The [panel-letter update](panel_labels_2026-12-06.md) records the change
and PDF-level checks. The data package uses the refreshed compatible-code hashes.

The packaged inputs were tested after fresh extraction. All nine entry points
passed, producing the ten PDFs for Figures 1–5 and S3–S7. All input checksums
were unchanged after plotting. The 54 processed files were also checked against
their original Midway files and match exactly. The
[test record](validation_2026-12-06/figure_data_package.json) records the PDF
outputs. Matching these to the final manuscript's artwork remains necessary.

## Preserved seeds

Three historical replicate-0 inputs had saved seeds different from the archived
compiled headers. The original saved files are retained; separate replay copies
restore the compiled seeds:

| Simulation | Replicate | Saved seed | Compiled seed restored in replay copy |
| --- | --- | --- | --- |
| 55004 | 0 | 7217165049 | 6812910309 |
| 55005 | 0 | 700333661 | 7184804998 |
| 55006 | 0 | 5171789805 | 7969237234 |

All 336 replay inputs regenerate complete headers identical to the archived
ones. The other 333 inputs require no repair. This establishes the recorded
settings and seeds, not universal exact replay of historical trajectories;
the limitations in the [validation report](reproducibility_check_2026-12-06.md)
still apply. Original cluster outputs were not modified.

## Release preparation

The sibling folder includes checksums, the file and figure indices, and
regenerated PDFs under `regenerated_for_review/`. These PDFs are for comparison
with the final manuscript. Before deposit, associate the archive with the final
code release, confirm final figure inputs and artwork, and update the manuscript's
availability statements with the permanent archive and code references.
