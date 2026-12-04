# VOC analysis: exploratory displays and patient-level inference

The optional `VOC_CORRELATION` process preserves existing matching, QC, taxonomy,
ISA membership and sample-level displays. Patient inference is enabled by default
when VOC analysis is enabled. It does not change upstream ASVs or any non-VOC
analysis. Output files are published under `modules/voc_correlation/`.

## Configuration and outputs

All options are under `optional.voc_correlation` in the complete template:
`patient_inference`, `patient_permutations`, `patient_seed`,
`patient_min_patients`, `patient_min_nonzero`, `clr_pseudocount`.
The mock template uses 999 permutations for demonstration; the full template and
SPARK-compatible local configuration use 9999. These settings never change SPARK
upstream analyses. `patient_inference: false` disables additional ASV inference,
but cancer–control tests still use the corrected permutation method.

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

- `asv_voc_clustermap*` shows ASV–VOC correlations. With `correlation_direction: both`, −1 is light, zero is mid-gray and +1 is dark. In positive-only and negative-only plots, zero is light and stronger correlations in the selected direction are darker.
- `sample_voc_clustermap*` shows per-sample VOC abundance z-scores. Light cells are below that VOC’s mean, mid-gray is at the mean and dark cells are above it.
- `patient_case_voc_barplots*` displays per-VOC patient z-scores so VOCs are visually comparable on one axis; statistical tests are still run on original patient-level VOC values.


## Non-distinct indicator memberships

Set `optional.voc_correlation.isa_exclude_nondistinct: true` to omit indicators whose membership contains every group in `isa_all_type_groups` from all ISA-specific VOC outputs. Additional group membership does not make such an indicator distinct. `isa_annotations_excluded_nondistinct.tsv` records these exclusions. This is broader than `isa_exclude_all_types_from_focus`, which controls focused displays. General ASV–VOC correlation outputs remain available.

## Patient inference

1. Use the already matched samples and the full supplied QC ASV count matrix.
   Exclude zero-depth samples from ASV inference. Missing patient IDs or conflicting
   patient case labels raise an error; unknown case labels are not controls.
2. **Primary:** divide each sample's ASV counts by its full retained ASV total.
   **Sensitivity:** add `clr_pseudocount` to all counts, log-transform, and subtract
   the sample mean log-count. Normalize before selecting candidate ASVs.
   CLR is sensitive to zeros, the pseudocount and the retained ASV universe; it
   is a sensitivity check, not a guarantee against compositional bias.
3. For each VOC, average normalized ASVs and VOC values within each patient using
   only cognate samples with a finite measurement for that VOC. This gives equal
   weight to patients, not reads or numbers of repeated samples. These are means
   on the input VOC scale; ASPIRE does not undo upstream log transformations.
4. Test the union of globally eligible ASVs and significant Type_Group ISA ASVs.
   Defaults require at least six patients, three with detected ASV counts, and
   variation in both variables. These gates do not guarantee adequate power.
   Untestable pairs remain in the long table with a reason and missing p/q values.
5. Compute two-sided Spearman statistics. Shuffle VOC patient ranks (not sample
   rows) using a fixed seed and `patient_permutations` draws. Use
   `(extreme + 1)/(draws + 1)` with an absolute-statistic comparison. This tests
   exchangeable patient-level independence, not causality or covariate-adjusted
   association. Missing VOC values are not replaced by zero; censored values
   require appropriate preparation and are not modeled as censoring here.
   Patient averages are rounded to 14 decimal places before ranking to stabilize
   floating-point ties; identical repeated values must not gain distinct ranks.
6. Apply BH correction over all tested union ASV–VOC pairs separately for primary
   and CLR analyses, before any plot selection. ISA/global/focus-group subsets
   inherit these q-values; they do not receive separate, smaller FDR families.
   CLR is a sensitivity analysis, not an additional route to claiming discovery.

Both signs are retained in patient tables/plots regardless of legacy display
direction. Focused plots use `isa_min_abs_rho` on rows AND columns. Full tested
and untested pairs remain in the long table. When a matrix has missing cells,
the table is saved but its clustered plot is skipped rather than inventing zero
correlations. Patient ASV matrix exports average all matched positive-depth
samples; with missing VOCs the pair-specific averages used in tests may differ.

## Cancer–control VOC comparison

Average repeated VOC measurements within each patient in **both** groups. Use
a two-sided Mann–Whitney rank-sum permutation test, retaining ties. Enumerate
all group allocations if their number is no greater than `patient_permutations`;
otherwise use seeded Monte Carlo allocations with the +1 correction. Require
at least three observed patients per group. BH correction covers all tested VOCs.
This compares distributions, not specifically medians unless distributional
shape assumptions hold. Median differences are descriptive effect summaries.
Bars show mean ± SD of patient-level z-scores; tests use unstandardized patient
means on the supplied VOC scale. Unknown cases are excluded from case comparisons.

## Interpretation

- Existing `asv_voc_*` and `isa_*asv_voc_*` outputs use sample-level raw-count
  Spearman correlations. Their historical p/q values ignore repeated patients;
  treat these outputs as exploratory, not evidence of independent associations.
- New `patient_*asv_voc_*` outputs test **between-patient** relationships. They
  do not estimate within-patient effects or adjust for cancer, batch, environment,
  detection limits or other confounders. ISA-based selection uses the same study
  and does not turn these analyses into independent validation.
- Neither normalization estimates absolute bacterial abundance. An effect-size
  display cutoff such as `isa_min_abs_rho: 0.35` is not a significance threshold.
  ISA significance and ASV–VOC significance are separate questions.

## Published files and figures

Output names describe the selected cohort and analysis scope. The ASV–VOC
correlation plots have **VOC rows and ASV columns**, with ASV annotation strips
above the columns and a landscape layout. Both axes use average-linkage
clustering with correlation distance; constant vectors use Euclidean distance.
An axis with a single member is displayed without clustering. Matrix TSVs retain
ASV rows and VOC columns, and the numerical correlation results are unchanged by
plot orientation.

- `selected_sample_metadata.tsv`: metadata for the configured sample types.
- `asv_voc_spearman{,_long}.tsv`, `asv_voc_clustermap.{pdf,png,svg}`: global
  sample-level associations.
- `isa_focus_group_asv_voc_*`, `isa_annotations_focus_group.tsv`: associations
  and annotations for `isa_focus_groups`; `isa_all_type_groups` and
  `isa_exclude_all_types_from_focus` define universal-group exclusion.
- `sample_voc_matrix.tsv`, `sample_voc_annotations.tsv`,
  `sample_voc_clustermap.{pdf,png,svg}`: sample-level VOC abundance and annotations.
- `patient_voc_matrix.tsv`, `patient_voc_matrix_zscore.tsv`,
  `patient_voc_case_status.tsv`, `patient_case_voc_barplots.{pdf,png,svg}`:
  patient-level abundance summaries and case-group comparisons.

Patient-level association outputs:


- `patient_asv_voc_permutation_long.tsv`: ASV, VOC, normalization, patient counts,
  rho, p, q, test status, permutations, family membership, taxonomy labels.
- `patient_asv_voc_normalization_comparison.tsv`: both normalizations side by
  side; agreement, insufficient observations and normalization-sensitive support.
- `patient_asv_relative_abundance.tsv`, `patient_asv_clr.tsv`: patient averages
  across the full ASV universe, before pair-specific missing-VOC exclusions.
- `patient_{all_asv,isa_all_sample_types,isa_focus_group}_asv_voc_spearman.tsv`
  and corresponding `*_clustermap.{pdf,png,svg}`: focused primary displays.
- `patient_inference_summary.json`: denominators, gates, settings and test counts.
- `patient_voc_case_tests.tsv`: updated case tests, including method and
  number of permutations. With no testable VOCs, no case-test table is produced;
  any case barplot is descriptive and has no inferential annotation.

See [the complete parameter catalogue](CONFIG_PARAMETERS.md) for defaults.
