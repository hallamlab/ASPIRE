# Community profiles, indicators and study contrasts

Start with the [prepared cohorts](analysis-cohorts.md). These analyses can run concurrently once their inputs are ready. ISA results also feed configured overlays and focused analyses.

## Community composition and sample coverage

`optional.plot_upset` summarizes shared ASVs across groups. `optional.bubbleplotter` displays abundance alongside metadata, and `optional.collectors_curve` summarizes how observed feature counts accumulate with sampling.

## Diversity, clustering and outliers

`optional.diversity` reports within-sample diversity, between-sample distances and configured group comparisons. Check its full biological sample count before comparing it with the selected-cohort `optional.umap_clustering` and `optional.outlier_detection` outputs.

Outlier methods that cannot produce a valid classification are marked unavailable. Consensus records the number of available detectors and is unknown when there are fewer available detectors than the configured vote threshold. Inspect availability and diagnostics before interpreting a consensus call.

## Indicator Species Analysis

`INDICSPECIES` runs the primary analyses listed in `optional.indicspecies.group_cols` when enabled, preserving the standard outputs such as `Type_Group_indicator_species_summary.tsv` and `Case_indicator_species_summary.tsv`.

A grouping needs two eligible levels for an indicator test. For a brush-only cohort, ISA writes header-only specimen-type tables and records the reason in `isa_skipped_comparisons.tsv`. Other eligible comparisons, such as case versus control, run normally. The HTML report lists the skipped comparisons. Network figures omit overlays for those comparisons. Topology and abundance views remain available.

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


## Clustermaps and study contrasts

`optional.clustermaps` displays ASV profiles with metadata and available indicator annotations. `optional.taxonomy_patient_aware` tests taxonomic abundance, while `optional.lung_status_analysis` handles configured paired comparisons. Both require the corresponding study metadata.

## Patient-count power

With one specimen type, between-type PERMANOVA, paired Shannon and taxonomic power tables contain headers only. Eligible case–control analyses within that specimen type still run. The HTML report and `power_skipped_comparisons.tsv` identify power analyses with no eligible contrast.

Power analysis resamples patient profiles to estimate detection across patient-count grids. It evaluates the pilot study’s observed effects and configured simulation scenarios; it does not estimate the benefit of additional sequencing depth. Use the [power configuration guidance](CONFIGURATION.md#power-analysis-execution-and-precision) to distinguish simulation precision from biological uncertainty.

<span id="voc-correlation"></span>

## Measurement associations

For matched VOC measurements and participant-level inference, continue to [VOC analysis](VOC_STATISTICS.md). The general `optional.measurement_association` extension supports other measurement tables and ordination analyses. See the [process reference](PROCESS_REFERENCE.md) for inputs and outputs.
