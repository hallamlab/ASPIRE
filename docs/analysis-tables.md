# Filter ASVs and prepare analysis tables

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


## Metadata And ASV Outputs

`PLOT_METADATA` builds the run's metadata-linked ASV products. Typical outputs include:

- `modules/metadata_plots/tables/ASV_meta_micro.tsv`
- `modules/metadata_plots/tables/ASV_final.micro.tsv`
- `modules/metadata_plots/tables/metadata_updated_micro.tsv`
- `modules/metadata_plots/tables/master_table_micro.tsv`
- run metadata summaries and plots

When batch correction is enabled, corrected count and metadata tables are produced and downstream branches that support corrected inputs use them.


## Select the analysis cohorts

Grouping diagnostics use pre-correction counts and can apply the study exclusions before testing groups. Validated label augmentation can feed batch preparation. Batch preparation works on the full biological cohort. Diversity retains that cohort, while the downstream selector synchronizes counts, metadata, long annotations and CLR rows for the other sample-based analyses.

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
