# Manuscript plotting scripts

The nine R scripts in this folder support Figures 1–5 and Supplementary Figures
S3–S7. One script generates both S3 and S4. Their input datasets and analysis
dependencies are listed in [FIGURE_SCRIPT_MAP.csv](FIGURE_SCRIPT_MAP.csv);
paths in that table are relative to the repository root.

## Figure entry points

| Figure | Script |
| --- | --- |
| 1 | [figure01_scenario01_no_tradeoff.R](main/figure01_scenario01_no_tradeoff.R) |
| 2 | [figure02_scenario02_weak_tradeoff.R](main/figure02_scenario02_weak_tradeoff.R) |
| 3 | [figure03_scenario03_recombination_load.R](main/figure03_scenario03_recombination_load.R) |
| 4 | [figure04_scenario04_fitness_recombination_tradeoff.R](main/figure04_scenario04_fitness_recombination_tradeoff.R) |
| 5 | [figure05_invasion_probability_and_trait_variance.R](main/figure05_invasion_probability_and_trait_variance.R) |
| S3 and S4 | [figures_s03_s04_scenario01_trait_variance.R](supplementary/figures_s03_s04_scenario01_trait_variance.R) |
| S5 | [figure_s05_scenario02_tradeoff_strength.R](supplementary/figure_s05_scenario02_tradeoff_strength.R) |
| S6 | [figure_s06_scenario03_host_immunity.R](supplementary/figure_s06_scenario03_host_immunity.R) |
| S7 | [figure_s07_scenario04_immunity_by_gene_group.R](supplementary/figure_s07_scenario04_immunity_by_gene_group.R) |

## Versions included

- Figures 2 and 4 and S5 use the revised scripts supplied on 14 November 2026,
  preserving the smoother and confidence-band changes.
- Figures 1 and 3 and S3/S4, S6, and S7 use the updated scripts from the
  `10-31-2026-plots` folders in the later `Downloads/fall2024` collection.
- Figure 5 uses the `10-31-2026/phaseDiagramPinvFinaln.R` version, which retains
  the selected final-year group-abundance method.

These are the selected local sources, pending confirmation against the final
figure exports. Each source and its checksum is recorded in
[the source manifest](../analysis/SOURCE_MANIFEST.csv). The shared path
configuration changes file locations while preserving calculation and plotting
expressions.

Figures 1–5 now export bold lowercase panel letters a–c, and Supplementary
Figure S5 exports a/b for its upper weak-trade-off and lower strong-trade-off
blocks. Letters are assigned to the conceptual panels, leaving facets and
separately extracted legends untagged. These presentation additions preserve
the original calculations and data-selection rules.

## Running and completing the figure archive

Prepare the required datasets using the [analysis scripts](../analysis/README.md)
and set the shared [data and output paths](../config/README.md) before running a
plotting script. Some figures also read raw SQLite databases directly; the figure
map identifies these dependencies.

The R files still use their historical export filenames and dated output
subdirectories. Their descriptive script names identify the manuscript figures
even when the exported PDF uses an older name.

After paths and data are prepared, invoke a script from the repository root, for
example:

```bash
Rscript plots/main/figure01_scenario01_no_tradeoff.R
```

All nine entry points were executed with the required archived data during
[workflow validation](../docs/reproducibility_check_2026-12-06.md), producing ten
PDFs. Figure 5 also exported from regenerated representative inputs. Matching
these exports to the final manuscript PDFs remains to be completed. Any final
panel lettering or assembly performed outside R should be retained as editable
artwork.

Supplementary Figures S1 and S2 are schematics; their creation scripts were not
identified in the supplied analysis collection.
