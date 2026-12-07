# Scripted figure-panel letters — 6 December 2026

Figures 1–5 now export bold lowercase panel letters a, b, and c.
Supplementary Figure S5 exports a for the upper weak-trade-off block and b for
the lower strong-trade-off block. The six plotting scripts add explicit tags
to complete conceptual panels; facets and separately extracted legends remain
untagged.

Figure 3 assigns a to recombination load, b to gene-group composition, and c to
gene ages. Figure 5 assigns a, b, and c from left to right to duration variance,
transmissibility variance, and Td variance.

Each script uses `labs(tag = ...)` with a bold `plot.tag` theme positioned at
the upper left. Tag sizes follow the script's existing `sizeV` setting. Other
figure typography, legend titles, calculations, smoothing, filters, and sampled
runs are unchanged. Removing the added tag blocks recovers the previous six
scripts exactly.

## Validation

The compatible-code manifest was refreshed, and all nine plotting entry points
were run using a freshly extracted data archive. They produced ten PDFs.
For the six affected figures, PDF text and font inspection verified exactly
one of each required letter, bold formatting, the intended row/column order,
and placement within the page boundaries. Rendered examples were also inspected
visually.

All 1,130 data and run-input files have the same payload-manifest checksum as
before the change. The data package's compatible-code hashes, source manifest,
validation records, and regenerated figure copies were refreshed together.
The [package test record](validation_2026-12-06/figure_data_package.json)
contains the tag and output checks.

Final manuscript placement and readability, including Figure 5's size and legend
wording, remain separate presentation checks. Public release is pending.
