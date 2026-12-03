# Choose and interpret analyses

Most optional branches use the selected downstream tables. `optional.analysis_cohort.exclude_groups` selects groups for these analyses after metadata plotting and full-cohort batch correction. Excluded biological groups remain in QC, decontamination, the Sankey, metadata plots and diversity. Grouping diagnostics apply the same group selection before batch correction. Cohort audits record the samples kept and excluded. Read [decontamination](decontamination.md) before enabling control-based filtering and [VOC statistics](VOC_STATISTICS.md) before interpreting repeated-participant associations. Use the [process reference](PROCESS_REFERENCE.md) to trace individual inputs and outputs.

## Standard and Optional Branches

The standard final-table sections are `standard.mito`,
`standard.filter_counts`, `standard.general_stats`, and
`standard.metadata_plots`. They perform non-target screening, final count
filtering, run summaries, and metadata-linked final-table construction.

See [analysis table preparation](analysis-tables.md) for cohort selection, grouping diagnostics and label augmentation.

Selectable analyses live under `optional` and are controlled by their
`enabled` flags:

- `optional.plot_upset`, `optional.bubbleplotter`, `optional.umap_clustering`: metadata visualization branches.
- `optional.batch_correction` and `optional.outlier_detection`: corrected ASV tables and outlier checks.
- `optional.collectors_curve`: rarefaction/collector curve summaries.
- `optional.diversity`: Shannon, Bray-Curtis, Jaccard, and patient-aware diversity workflows.
- `optional.indicspecies`: indicator species tables, standard plots, and aligned indicator plots.
- `optional.voc_correlation`: VOC-ASV association analysis and VOC abundance visualizations.
- `optional.clustermaps`: ASV and metadata heatmaps.
- `optional.spieceasi`: SPIEC-EASI inference, module detection, network visualization, and optional module/MAG anchor tables.
- `optional.network_topology`: SPARK-compatible global topology statistics and degree-preserving null-network comparison.
- `optional.power_analysis`: patient-aware power analysis using metadata-linked ASV tables.
- `optional.taxonomy_patient_aware`: patient-aware taxonomic comparisons.
- `optional.lung_status_analysis`: patient-aware lung-status comparisons.
- `optional.asv_mag_link`: ASV-to-MAG/barrnap linkage and module anchoring.
- `optional.sankey`: data-loss and filtering Sankey summaries.
- `optional.master_summary`: final combined ASV summary export.


## Power and outlier review

Power analysis resamples patient profiles to estimate detection across patient-count grids. It evaluates the pilot study’s observed effects and configured simulation scenarios; it does not estimate the benefit of additional sequencing depth. Use the [power configuration guidance](CONFIGURATION.md#power-analysis-execution-and-precision) to distinguish simulation precision from biological uncertainty.

Outlier methods that cannot produce a valid classification are marked unavailable. Consensus records the number of available detectors and is unknown when there are fewer available detectors than the configured vote threshold. Inspect availability and diagnostics before interpreting a consensus call.


## Indicator Species Analysis

`INDICSPECIES` runs the primary analyses listed in `optional.indicspecies.group_cols` when enabled, preserving the standard outputs such as `Type_Group_indicator_species_summary.tsv` and `Case_indicator_species_summary.tsv`.

Each required primary grouping needs at least two eligible levels after filtering. For a single-specimen-type subset, check the grouping columns before running ISA. A skipped required grouping leaves its expected output files missing and the Nextflow task fails.

Associations spanning every group are removed as non-distinct. A grouping can
therefore produce a header-only result table, especially in a small test dataset.
ISA plotting preserves that empty table and skips plots requiring those rows;
other groupings continue normally.

Additional nested ISA runs can be requested with `optional.indicspecies.stratified`. Each analysis tests `group_col` separately within each selected `within_col` value. For example, the VOC-enabled example config tests cancer/control indicators within each respiratory sample type:

```yaml
optional:
  indicspecies:
    stratified:
      enabled: true
      analyses:
        - within_col: Type_Group
          group_col: Case
          levels:
            - Oral Rinse
            - BAL
            - Bronchial Brush
```

These stratified runs write per-level and pooled tables named like `stratified_Case_within_Type_Group_Bronchial_Brush_indicator_species_summary.tsv` and `stratified_Case_within_Type_Group_indicator_species_summary.tsv`.


## VOC Correlation

`VOC_CORRELATION` links filtered ASV abundances to measurements of Volatile Organic Compounds (VOCs). It requires `optional.voc_correlation.enabled: true`, a metadata table, the final filtered ASV counts, and `optional.voc_correlation.voc_table`.

Direction filtering is controlled by:

```yaml
optional:
  voc_correlation:
    enabled: true
    correlation_direction: positive  # positive, negative, or both
```

This setting applies to ASV-VOC correlation tables and ASV-VOC correlation heatmaps. For example, `positive` keeps only positive ASV-VOC correlations in the reported long table and correlation clustermap, allowing statements such as "VOC abundance was positively correlated with ASV X." Multiple-testing q-values are computed across the tested ASV-VOC pairs before direction filtering.

ASV–VOC correlation clustermaps put **VOCs on the y-axis and ASVs on the
x-axis**, with a landscape layout and clustering on both axes. ASV indicator
colors follow the columns. A singleton axis is displayed without a dendrogram.
The exported correlation matrices retain ASV rows and VOC columns for tabular use.

VOC abundance plots are different from correlation plots:

- `asv_voc_clustermap*` shows ASV-VOC correlation values and respects `correlation_direction`.
- `sample_voc_clustermap*` shows per-sample VOC abundance z-scores, not correlations. Blue indicates lower-than-average VOC abundance for that VOC, white is near the VOC mean, and orange indicates higher-than-average abundance.
- `patient_case_voc_barplots*` displays per-VOC patient z-scores so VOCs are visually comparable on one axis; statistical tests are still run on original patient-level VOC values.


## SPARK Supplement Functionality

The mapping from analyses reported in the SPARK and ASPIRE
manuscripts to workflow switches, implementations, and outputs is documented in
[`docs/SPARK_FUNCTIONALITY.md`](SPARK_FUNCTIONALITY.md). The private
full-study run uses 1,000 degree-preserving null networks. The public mock
configuration uses 100 draws to demonstrate the same method in less time.
