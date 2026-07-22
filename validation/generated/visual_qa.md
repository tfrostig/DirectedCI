# PDF visual QA

First-page rasters were inspected for `ar_ci_all.pdf`, `simulation_summary_result.pdf`, `fcr_cond_compare_combined.pdf`, and `surpass_forest.pdf`.

- Page boundaries and facet panels are not clipped.
- Legends, axis labels, method labels, and panel headings are present and readable.
- No missing, `NaN`, or infinite plotted values are visible.
- Expected selection gaps and topology discontinuities remain visible in the conditional plots.
- Plot-layer warnings correspond to intentionally undefined regime gaps or segments outside fixed display scales; numerical result files and rendered PDF text contain no non-finite values.

Machine-readable page counts, sizes, extracted-text checks, and non-finite scans are recorded in `pdf_qa.csv`.
