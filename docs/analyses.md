# Choose and interpret analyses

Most optional branches use the selected downstream tables. `optional.analysis_cohort.exclude_groups` selects groups for these analyses after metadata plotting and full-cohort batch correction. Excluded biological groups remain in QC, decontamination, the Sankey, metadata plots and diversity. Grouping diagnostics apply the same group selection before batch correction. Cohort audits record the samples kept and excluded. Read [decontamination](decontamination.md) before enabling control-based filtering and [VOC statistics](VOC_STATISTICS.md) before interpreting repeated-participant associations. Use the [process reference](PROCESS_REFERENCE.md) to trace individual inputs and outputs.

## Indicator Species Analysis

`INDICSPECIES` runs the primary analyses listed in `optional.indicspecies.group_cols` when enabled, preserving the standard outputs such as `Type_Group_indicator_species_summary.tsv` and `Case_indicator_species_summary.tsv`.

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


## Count Filtering

`FILTER_ASVS` produces the ASV count tables used by downstream analyses. The important outputs are:

- `ASV_target.tsv`: final microbial ASV table after contaminant removal, mitochondrial removal, abundance/prevalence filtering, taxonomy-quality filtering, and explicit taxon exclusions.
- `ASV_target.micro.tsv`: intermediate microbial table before final abundance/taxonomy filtering; kept for audit and data-loss summaries.
- `ASV_target.decon.tsv`: intermediate decontaminated table.
- `ASV_target.mito.tsv`: mitochondrial table.

Downstream metadata and VOC analyses use `ASV_target.tsv`, not the intermediate `.micro.tsv`, so taxa excluded by final filtering should not re-enter later outputs.

Explicit taxon exclusions are configured with `standard.filter_counts.exclude_taxa`. Entries are exact, case-insensitive matches against parsed taxonomy ranks, and underscores in configured values are normalized to spaces. Supported forms include strings, maps, and mixed lists:

```yaml
standard:
  filter_counts:
    enabled: true
    exclude_taxa:
      - "Species:Homo sapiens"
      - "Class:Mammalia"
      - Order: Primates
```

ASVs with no assigned taxonomy rank are also removed; an unknown genus alone does not make an otherwise assigned ASV unassigned.

Use this for host or other known non-target ranks that should be removed even if they pass sequence and abundance filters.


## Control Decontamination

Enable `core.control_decontam.enabled` to run independent TECH and BIO prevalence
tests after full taxonomy, before reference screening, combined `FILTER_ASVS`
and `PLOT_METADATA`. Biological samples must pass the post-QC depth cutoff;
nonzero controls are exempt. Both tests use the original counts and the same
biological cohort. ASVs flagged by either arm are removed by union.

```yaml
core:
  control_decontam:
    enabled: true
    metadata: /path/to/sample_metadata.tsv
    metadata_sample_col: Sample
    class_col: Type_Group
    biological_labels: [BAL, Bronchial Brush, Oral Rinse]
    technical_labels: [Control]
    bio_control_labels: [Scope Flush]
    positive_labels: [Positive]
    min_biological_reads: 5000
    technical_enabled: true
    bio_control_enabled: true
    technical_score_threshold: 0.1
    bio_control_score_threshold: 0.1
```

Disable an arm explicitly when that class of controls is absent. Control presence
alone does not cause removal: decontam's prevalence score must be below the
arm's threshold. See [decontamination](decontamination.md) for sample-class rules,
QC outputs and migration. Full-workflow resume can rerun this core stage;
metadata-only workflows cannot reconstruct control-bearing raw counts.


## Metadata And ASV Outputs

`PLOT_METADATA` builds the run's metadata-linked ASV products. Typical outputs include:

- `modules/metadata_plots/tables/ASV_meta_micro.tsv`
- `modules/metadata_plots/tables/ASV_final.micro.tsv`
- `modules/metadata_plots/tables/metadata_updated_micro.tsv`
- `modules/metadata_plots/tables/master_table_micro.tsv`
- run metadata summaries and plots

When batch correction is enabled, corrected count and metadata tables are produced and downstream branches that support corrected inputs use them.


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


## Standard and Optional Branches

The standard final-table sections are `standard.mito`,
`standard.filter_counts`, `standard.general_stats`, and
`standard.metadata_plots`. They perform non-target screening, final count
filtering, run summaries, and metadata-linked final-table construction.

Selectable analyses live under `optional` and are controlled by their
`enabled` flags:

- `core.control_decontam`: independent TECH/BIO prevalence filtering before downstream analysis.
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


## SPARK Supplement Functionality

The mapping from analyses reported in the SPARK and ASPIRE
manuscripts to workflow switches, implementations, and outputs is documented in
[`docs/SPARK_FUNCTIONALITY.md`](SPARK_FUNCTIONALITY.md). The private
full-study run uses 1,000 degree-preserving null networks. The public mock
configuration uses 100 draws to demonstrate the same method in less time.

## Power and outlier review

Power analysis resamples patient profiles to estimate detection across patient-count grids. It evaluates the pilot study’s observed effects and configured simulation scenarios; it does not estimate the benefit of additional sequencing depth. Use the [power configuration guidance](CONFIGURATION.md#power-analysis-execution-and-precision) to distinguish simulation precision from biological uncertainty.

Outlier methods that cannot produce a valid classification are marked unavailable. Consensus records the number of available detectors and is unknown when there are fewer available detectors than the configured vote threshold. Inspect availability and diagnostics before interpreting a consensus call.


### Exploratory case prediction for repeated-participant studies

Set `case_prediction: true` under enabled `optional.grouping_diagnostics`. This analysis uses pre-batch-correction microbial counts and requires the metadata fields `sample_id`, `Participant_ID`, `sample_class`, `type_group`, `batch` and `Case`. Biological rows use the case labels cancer, non-cancer and unknown (case insensitive). The observed labels remain available for all primary analyses.

Within each participant and specimen type, the analysis averages library relative-abundance profiles. For every evaluable site it measures mean Bray–Curtis distance to the five nearest **other participants** in each known class at that site. Each evaluable site contributes equally to the participant's score. A second validation excludes reference participants sharing any of the query participant's batches. Sites with fewer than five eligible references in either class have no score.

In `modules/grouping_diagnostics/plots/case_prediction_space.svg`, each point represents one participant with a score. Gray diamonds denote unknown case status. Points below the diagonal are closer to cancer references and points above it are closer to non-cancer references. Near the diagonal, the two classes have similar distances. The axes measure community dissimilarity. The validation table reports recall for each known class in both validation schemes, counting unscored participants and ties as misses. A directional result in `case_prediction_unknowns.tsv` requires recall of at least 0.60 for each class in both schemes and agreement between the two scores for that participant. This exploratory reporting threshold is not clinical validation.

The companion figure `case_cluster_ordination.svg` displays a separate Bray–Curtis principal coordinates analysis (PCoA) for each specimen type. Both panels in a row use identical participant positions. The left panel shows average-linkage hierarchical clusters fitted to the full distance matrix. The right panel overlays observed case status. The analysis considers two to four clusters with at least three participants each and displays the partition with the highest mean silhouette if it reaches 0.25. This exploratory cutoff allows a site to have no supported split. Cluster numbers apply within one site. Batch and other covariates may contribute to separation. The coordinate table includes each participant's batch, site, observed case and cluster (zero denotes no supported split).

With `cluster_case_models: true` under enabled grouping diagnostics, ASPIRE compares three exploratory participant-level probability models using pre-correction biological counts. Each fold fits only on known training participants. It removes training-absent ASVs, applies CLR with a one-read pseudocount, then compares ridge logistic regression on (1) memberships from Euclidean HDBSCAN on a two-dimensional cosine UMAP, (2) memberships from PAM on full CLR cosine distances, and (3) CLR features directly. PAM chooses two to four medoids by training silhouette when feasible. Unknowns project into the fitted UMAP and are assigned to the frozen clusters. Library features are averaged first within specimen type and then across available types for each participant. The reported cancer probability assumes the class prevalence of the training cohort. Cluster membership strength has a different interpretation.

The cluster figure overlays the two cluster assignments and observed case on identical coordinates. Evaluation includes stratified participant-held-out folds and reference sets disjoint from every sequencing batch of the test participant. Tables report per-participant predictions, ROC AUC with a participant-bootstrap interval conditional on the out-of-fold predictions, Brier score versus a fold-specific prevalence baseline, and observed event fractions by predicted probability bin. The tables keep observed labels separate. Examine coverage, discrimination and calibration in both schemes before interpreting unknowns. The input feature table reflects upstream pipeline QC; prospective validation requires an independent cohort.

The specimen-type comparison fits the direct CLR model separately to each biological specimen type. In `case_prediction_site_comparison.tsv`, rows with an empty `site_b` use everyone available at that site. Rows with two sites refit both models using identical participants and folds for training and testing. Repeated libraries at a site are averaged within participant after CLR. The paired plot shows AUC at the first site minus AUC at the second. The table also reports Brier scores, differences, known case counts, and the number with usable held-out predictions. A batch split without both classes in training cannot produce a site prediction. Intervals resample paired held-out participants within case classes and are pointwise, conditional on the fitted folds. Inspect overlap, class counts, and coverage before ranking sites. These comparisons evaluate each site's standalone prediction, rather than the incremental value of adding a site to another.

The incremental case analysis compares two ridge logistic models for known sequencing batches. The baseline uses batch and indicators for available specimen types. The augmented model adds site-specific CLR microbial profiles, centering each site using training participants and assigning zero centered features for an absent site. Both models use identical five-fold participant splits balanced across batch and observed case where possible. Four-fold inner predictions select regularization and train a sigmoid calibrator. The analysis refits each model on all known participants before scoring unknowns. Shared upstream QC defines the input feature table.

In the grouping diagnostics tables, `incremental_case_performance.tsv` reports ROC AUC, Brier score and the mean reduction in Brier loss from adding microbial features. The paired interval resamples held-out participant losses within batch and case and is conditional on the fitted folds. Positive gain favors adding ASVs. Compare held-out observed and estimated rates by batch in `incremental_case_calibration.tsv`. The unknowns table reports both estimates and their percentage-point difference. The score plot displays known participants' held-out estimates and unknowns' final estimates within each batch.
