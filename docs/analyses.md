# Community profiles, indicators and study contrasts

Start with the [prepared cohorts](analysis-cohorts.md). These analyses can run concurrently once their inputs are ready. ISA results also feed configured overlays and focused analyses.

## Community composition and sample coverage

`optional.plot_upset` summarizes shared ASVs across groups. `optional.bubbleplotter` displays abundance alongside metadata, and `optional.collectors_curve` summarizes how observed feature counts accumulate with sampling.

## Diversity, clustering and outliers

`optional.diversity` reports within-sample diversity, between-sample distances and configured group comparisons. Check its full biological sample count before comparing it with the selected-cohort `optional.umap_clustering` and `optional.outlier_detection` outputs.

Outlier methods that cannot produce a valid classification are marked unavailable. Consensus records the number of available detectors and is unknown when there are fewer available detectors than the configured vote threshold. Inspect availability and diagnostics before interpreting a consensus call.

## When the cohort contains one specimen type

Consider a cohort where every retained sample has `type_group = LungBrush`. The specimen-type column has one level. A second column such as `Case` can still have two. ASPIRE evaluates each requested comparison on the samples available to that analysis.

| Retained brush samples | What runs when enabled | What ASPIRE skips |
| --- | --- | --- |
| Cancer and non-cancer participants | Case–control ISA, participant-aware case comparisons and within-brush case–control power, when each test has enough eligible participants | Between-specimen-type ISA, PERMANOVA and power |
| Cancer participants only | Within-sample diversity, community distances, abundance heatmaps and network topology or abundance views, when their inputs are sufficient | Both specimen-type and case–control comparisons, including the corresponding ISA overlays |

Check the cohort for each module. Diversity uses the full biological cohort as its starting point and applies its own settings. If a study excludes other specimen types only through `optional.analysis_cohort.exclude_groups`, diversity can still have a between-type comparison while ISA has just one retained type. See [cohort selection](analysis-cohorts.md#select-the-analysis-cohorts).

## Indicator Species Analysis

`INDICSPECIES` runs the primary analyses listed in `optional.indicspecies.group_cols` when enabled, preserving the standard outputs such as `Type_Group_indicator_species_summary.tsv` and `Case_indicator_species_summary.tsv`.

ISA writes header-only tables for a skipped comparison and records its reason in the [report and audit table](outputs.md#find-skipped-comparisons). A completed test can also yield a header-only table when every ASV associates with the union of all groups. Check the audit to tell which occurred.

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

Stratified ISA averages samples within each participant in the stratum. Use a grouping such as `Case` that has one label per participant there. If a participant has both left and right brushes and the grouping is side, V1 logs a warning and assigns the first observed side label to the participant average. A paired left–right question needs a comparison that preserves both sides.


## Clustermaps and study contrasts

`optional.clustermaps` displays ASV profiles with metadata. When it selects ISA annotations automatically, it passes over skipped comparisons and uses the next eligible summary. If all comparisons were skipped, it still plots abundance. Network plots likewise omit skipped indicator overlays and can show an eligible case overlay alongside topology and abundance views.

`optional.taxonomy_patient_aware` tests taxonomic abundance, while `optional.lung_status_analysis` handles configured paired comparisons. Both require the corresponding study metadata.

## Patient-count power

With one specimen type, between-type PERMANOVA, paired Shannon and taxonomic power tables contain headers only. Eligible case–control analyses within that specimen type still run. The HTML report and `power_skipped_comparisons.tsv` identify power analyses with no eligible contrast.

Power analysis resamples patient profiles to estimate detection across patient-count grids. It evaluates the pilot study’s observed effects and configured simulation scenarios; it does not estimate the benefit of additional sequencing depth. Use the [power configuration guidance](CONFIGURATION.md#power-analysis-execution-and-precision) to distinguish simulation precision from biological uncertainty.

<span id="voc-correlation"></span>

## Measurement associations

For matched VOC measurements and participant-level inference, continue to [VOC analysis](VOC_STATISTICS.md). The general `optional.measurement_association` extension supports other measurement tables and ordination analyses. See the [process reference](PROCESS_REFERENCE.md) for inputs and outputs.
