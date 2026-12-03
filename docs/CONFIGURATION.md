# ASPIRE Configuration Reference

This guide describes the configuration shipped with this documentation version. The
authoritative complete template is
{download}`asv_pipeline_nextflow.yml <../asv_pipeline_nextflow.yml>`. Its exhaustive
[parameter catalogue](CONFIG_PARAMETERS.md) defines every key and template
value. Copy the template for a production run and retain the resolved copy with
the results. Private study YAMLs are intentionally excluded from the repository
because they contain machine-specific paths and study provenance.

## Template enable/disable defaults

The template starts the current paired-read, control-aware study workflow.
Replace all input/reference path placeholders and configure the assay and sample
classes before running. `core.control_decontam.metadata: null` reuses the
`standard.filter_counts.metadata` table.

| Component | Template default |
|---|---|
| Cutadapt primer trimming | Enabled; choose the primer family and matching SINA region for your assay. |
| fastp | Quality/adapter processing remains active; all four fixed clipping lengths are zero. |
| TECH/BIO decontamination | Enabled; both arms enabled. Disable the unused arm for TECH-only or BIO-only studies. |
| Biological depth inclusion | 5,000 post-QC counts; nonzero controls are exempt. |
| Final ASV filters | 0.1% RA in at least one biological sample AND 5% nonzero biological prevalence. |
| Taxonomy filtering | Excludes human, mammalian and vertebrate assignments; requires assigned taxonomy and a minimum consensus of 0.05. |
| Mitochondrial screening | Local screening and MITOMASTER enabled; API failures are audited and local screening continues. |
| Diversity, ISA, ordination, heatmaps and network inference | Enabled. |
| Network topology | Enabled, with 1,000 null draws. |
| Power analysis | Enabled, with 1,000 simulations and 999 permutations; requires the configured patient and group metadata. |
| VOC/other measurements and MAG linkage | Disabled until their additional input tables or references are supplied. |
| Batch correction, grouping diagnostics, patient-aware diversity/taxonomy and lung-status contrasts | Opt-in; configure the study design before enabling. |

Power analysis uses patient counts `4,6,8,10,15,20,30,40,50` for the cancer
comparison and sample counts `10,15,20,25,30,40,50` for sample-type comparisons,
with alpha `0.05`, seed `42`, and both estimation and plotting enabled. These
settings match SPARK and newly generated large-mock configurations; the
quickstart uses a shorter grid with 10 simulations and 49 permutations.

VOC analysis starts with exact sample-ID matching and legacy VOC subsets disabled
when you enable it and provide the measurement table.

Already primer-trimmed or single-end inputs require disabling paired primer
trimming and choosing assay-appropriate QC settings. Existing run YAMLs keep
their own explicit settings; copying the updated template starts a new configuration.

## Filtering parameter names and units

Names ending in `_pct` use a percentage from 0 to 100. Names ending in
`_fraction` use a fraction from 0 to 1. A decontam `_score_threshold` is a
classification-score cutoff, not an abundance or sample-prevalence percentage.

| Parameter | Current mock value | Exact meaning |
|---|---:|---|
| `core.control_decontam.min_biological_reads` | 5000 | Include biological samples with at least this many raw post-QC ASV counts. Nonzero controls are exempt. |
| `core.control_decontam.technical_score_threshold` | 0.1 | Flag ASVs with TECH decontam prevalence score strictly below 0.1. |
| `core.control_decontam.bio_control_score_threshold` | 0.1 | Flag ASVs with BIO decontam prevalence score strictly below 0.1. |
| `core.table_filter.min_sample_reads` | 5000 | Fallback sample-depth cutoff only when control decontamination is disabled. |
| `core.table_filter.min_relative_abundance_pct` | 0 | Initial abundance filter inside FILTER_ASVS; zero disables abundance exclusion. All-zero ASVs are still removed. |
| `standard.filter_counts.min_relative_abundance_pct` | 0.1 | Keep an ASV reaching 0.1% in at least one retained biological sample, using microbial totals after non-target removal. |
| `standard.filter_counts.min_prevalence_fraction` | 0.05 | Fraction of retained biological samples with nonzero counts; an ASV must pass this and the independent RA gate. |
| `optional.spieceasi.min_relative_abundance_fraction` | 0.001 | Network-specific abundance filter: at least 0.1% in one network-input sample. |
| `optional.spieceasi.min_prevalence_fraction` | 0.05 | Network-specific prevalence filter: nonzero count in at least 5% of network-input samples. |

The mock applies **5% nonzero prevalence across retained biological samples**
in `FILTER_ASVS`, before `PLOT_METADATA`. Its separate abundance gate requires
0.1% RA in at least one biological sample. Both gates must pass. Prevalence uses
all biological columns remaining after sample-group filtering, including any
whose counts became zero after feature removal. Controls do not enter this table.
The general template enables the same gates and `core.control_decontam.enabled`
to establish the biological cohort. Disabling decontamination requires setting
the final prevalence gate to zero.

Network gates operate on the selected network table, after optional batch
correction. Force-kept indicator ASVs bypass the network abundance and prevalence
gates, but still face zero-variance filtering. In a 50-sample network input, a
5% prevalence gate requires at least three nonzero samples. It does not require
0.1% abundance in each of those three samples: the two gates are independent.
Other analysis modules have their own explicitly documented prevalence fractions.
See [migration notes](decontamination.md#migration-and-historical-reproduction)
for prior names; defining both names for one setting is an error.

## How Configuration Is Applied

Run ASPIRE through the supported wrapper:

```bash
./run_asv_pipeline.sh my_run.yml
```

The wrapper supplies the same resolved YAML to the controller and Nextflow.
The complete template and generated mock configuration organize process
sections into three top-level namespaces:

- `core`: always-scheduled ASV construction and taxonomy settings.
- `standard`: canonical final-table preparation required by the usual
  downstream analysis graph.
- `optional`: independently selectable analytical and reporting branches.

`environments` remains top-level because it is an operational software mapping
shared by all tiers. A branch with `enabled: false` is not scheduled. An
optional branch may intentionally be `enabled: true` in the mock benchmark;
enabled-by-default does not mean mandatory. Enabling a branch does not create
missing biological inputs: its metadata columns, reference files, control
labels, VOC table, or genome inputs must also be supplied.

Legacy flat YAML configurations remain supported. A section must appear either
flat or inside one tier, never in both places.

## Module Dependency Guide

| Section | Required upstream data | Additional required input | Main published module |
|---|---|---|---|
| `standard.mito` | filtered ASVs and taxonomy | BLAST databases/FASTAs; MITOMASTER network access when enabled | `non_target_filtering` |
| `standard.filter_counts` | taxonomy and non-target evidence | metadata | `non_target_filtering` |
| `core.control_decontam` | raw count matrix and full taxonomy | explicit sample-class metadata | `contamination_filtering` |
| `standard.metadata_plots` | final microbial/mitochondrial tables | metadata | `metadata_plots` |
| `optional.batch_correction` | metadata-linked ASV tables | batch and biological-covariate columns | `batch_correction` |
| `optional.outlier_detection` | metadata-linked ASV table | configured grouping columns | `outlier_detection` |
| `optional.diversity` | downstream ASV counts | metadata/group columns | `diversity` |
| `optional.indicspecies` | downstream ASV counts | grouping columns; optional patient block | `indicator_analysis` |
| `optional.voc_correlation` | downstream ASV tables and optional ISA results | VOC table and sample/patient matching columns | `voc_correlation` |
| `optional.power_analysis` | downstream ASV tables and ISA completion | patient, case and type columns | `power_analysis` |
| `optional.taxonomy_patient_aware` | downstream ASV tables | patient/case/type metadata | `taxonomy` |
| `optional.lung_status_analysis` | downstream ASV tables | patient, cancer-site and lung-side metadata | `lung_status_analysis` |
| `optional.spieceasi` | downstream wide ASV table | none beyond configured filters | `network_analysis` |
| `optional.network_topology` | enabled SPIEC-EASI thresholded graph | none | `network_analysis` |
| `optional.asv_mag_link` | filtered ASV sequences | genome-QC, barrnap, and/or genome FASTA inputs | `asv_mag_link` |
| `optional.master_summary` | metadata-linked ASV tables | enabled branch outputs are incorporated when available | `summary` |

When control decontamination is enabled, its cleaned biological counts
enter feature filtering before metadata-stage tables and downstream analyses. When
batch correction is enabled, its corrected count table replaces those counts
for the downstream branches that support correction. These are analytical
choices, not merely extra plots.

## Core Input and Runtime

### `core.paths`

- `input_dir`: directory searched for FASTQs when no manifest is supplied.
- `output_dir`: public result directory. Use a new directory for an independent
  analysis.
- `manifest`: optional TSV mapping `sample_id`, R1 and optional R2 FASTQs.
- `runtime_dir`: persistent Nextflow work, Conda cache and staging root;
  defaults to `<output_dir>/.aspire`.
- `keep_runtime_dir`: retain runtime state after success. Keep `true` for
  resume and targeted reruns.
- `work_dir`, `conda_cache_dir`: optional granular runtime overrides.

### `core.resources`

- `threads`: CPU request used by per-sample read-processing tasks.
- `single_end`: set `true` only for single-end data; paired-end is the default.

### `core.filename_patterns`

`r1_tokens`, `r2_tokens`, `ext_patterns`, and `sample_strip_regex` control FASTQ
discovery and sample-ID normalization. Prefer an explicit manifest when names
do not follow a consistent convention. Confirm the normalized
`summary/tables/run_manifest.tsv` before interpreting results.

## Optional primer removal

Enable [Cutadapt primer trimming](primer-trimming.md) to detect and remove paired primers before fastp. Set all four fixed fastp clipping values to zero when enabling this module. The primer audit records retained and discarded pairs, and a cohort check requires a single amplicon family before ASV construction.

## Read Processing and ASV Generation

| Section | Important fields | Effect |
|---|---|---|
| `core.fastp` | `trim_front_r1`, `trim_tail_r1`, `trim_front_r2`, `trim_tail_r2` | Fixed end trimming before merging. Values are read-specific base counts. |
| `core.merge` | `max_diffs`, `min_overlap`, `trunc_quality`, `allow_stagger` | Paired-read merge requirements. |
| `core.filter` | `max_ee`, `min_len`, `max_len` | Expected-error and merged-length filters. |
| `core.concat` | `relabel`, `label_sep` | Preserves sample identity when filtered FASTAs are concatenated. |
| `core.unoise` | `min_size` | Minimum dereplicated abundance supplied to denoising. |
| `core.swarm` | `distance` | ASV clustering/mapping distance setting. |
| `core.table_filter` | `min_sample_reads`, `min_relative_abundance_pct` | Initial step inside `FILTER_ASVS`, after control decontamination. `min_sample_reads` is a read count, bypassed when biological depth QC already ran; `min_relative_abundance_pct` is a per-sample percentage. |

Read-processing changes can alter inferred ASVs. `core.table_filter` changes
apply later, inside `FILTER_ASVS`; rerun from that stage for those settings.

## Alignment and Taxonomy

### `core.sina`

Set either `reference` to a local SINA ARB reference or `reference_url` to a
downloadable archive. `regions` lists accepted variable-region annotations and
`trim_to` selects the desired region. `batch_size`, `threads`, `keep_gaps`, and
`verbose` control execution rather than biological filtering.

### `core.taxonomy`

`ref_taxonomy` and `ref_sequences` point to local QIIME2 artifacts; their URL
counterparts permit retrieval when local files are absent. Output names and
`download_subdir` control organization. Pin local reference artifacts when an
exact historical classification must be reproduced.

## Non-Target and Host Filtering

### `core.control_decontam`

This module now runs two independent cohort-level decontam prevalence tests,
TECH and BIO, after taxonomy and before biological feature filtering.
See the [migration notes](decontamination.md#migration-and-historical-reproduction)
for older configuration files.

- `metadata`, `metadata_sample_col`, `class_col`: source metadata and identifiers.
- `biological_labels`, `technical_labels`, `bio_control_labels`, `positive_labels`:
  explicit values in the class column, never sample IDs.
- `min_biological_reads`: biological-only post-QC inclusion cutoff (default 5000);
  low-depth controls are intentionally exempt.
- `technical_enabled`, `bio_control_enabled`: independent arm switches.
- `technical_score_threshold`, `bio_control_score_threshold`: independent prevalence thresholds.

The union of the two calls removes ASVs from QC-passing biological samples.
Retained counts pass unchanged into feature filtering, with biological depth inclusion already complete. Read [decontamination](decontamination.md) for migration,
class validation, pairing preservation, QC artifacts and score interpretation.

### `standard.mito`

- `enabled`: run mitochondrial/contaminant evidence generation.
- `run_mitomaster`: contact the external MITOMASTER service. Set `false` for an
  intentionally offline run; local taxonomy and BLAST evidence still run.
- `chunk_size`, `mitomaster_workers`, `mitomaster_retries`,
  `mitomaster_timeout`, `mitomaster_header_mode`: API chunking and retry policy.
- `min_pident`, `min_percov`: local BLAST identity and coverage cutoffs.
- `mito_db`, `biof_db`: existing nucleotide database prefixes.
- `mito_fasta`, `contaminant_fasta`: FASTA alternatives that take precedence
  and are rebuilt into run-specific databases.
- `steps`, `host_first_step`, `mitochondria_substring`: evidence labels and
  reporting order.

#### MITOMASTER API availability

`standard.mito.run_mitomaster: true` enables external queries. Requests use
`mitomaster_timeout` seconds and `mitomaster_retries` retries with exponential
backoff. With `mitomaster_failure_policy: continue`, exhausted connection/HTTP
failures or invalid responses are audited and local mitochondrial/contaminant
BLAST plus taxonomic screening continue. Successful API responses are retained.
`mitomaster_output.status.json` distinguishes complete, partial and unavailable
API evidence; `mitomaster_output.failures.tsv` lists failed chunks. With `fail`
(the template default), an incomplete API screen stops the process.

### `standard.filter_counts`

- `metadata`, `sample_id_col`, `group_col`: sample/group mapping.
- `min_group_size`: minimum group size considered by group-aware filtering.
- `min_relative_abundance_pct`: per-sample percentage; an ASV must meet it in at least
  one retained biological sample. The general and mock templates both use 0.1%.
  Controls are excluded upstream when control decontamination is enabled.
- `min_consensus`: minimum taxonomy consensus value.
- `exclude_taxa`: explicit exact rank/value exclusions such as
  `Species:Homo sapiens` or `Class:Mammalia`.
- `taxon_col`, `consensus_col`, `biofactorial_col`, `mito_cols`: input evidence
  column names.
- `save_intermediates`: retain `.decon`, `.micro`, and mitochondrial audit
  tables required by data-loss reporting.

Unassigned ASVs, blank taxonomy values and ASVs missing from the taxonomy table
are excluded from the final microbial table. An assigned higher rank (for example
Bacteria) is sufficient; an unresolved genus or species alone does not cause removal.
The feature QC audit records `taxonomy_assigned` alongside `retained_final`.

The final downstream microbial table is `ASV_target.tsv`. The `.micro.tsv` and
`.decon.tsv` files are audit intermediates, not authoritative replacements.

## Metadata, QC and Visualization

### `standard.metadata_plots`

`metadata` and `sample_col` establish sample matching. `type_col`, `color_col`,
`palette_file`, `group_order`, and `include_rank` control annotations.
Control decontamination supplies biological counts with retained values unchanged. `keep_types` restricts
retained biological types. `input_table` must be `filtered`; pre-filter tables are audit-only;
`min_pre_correction_sample_sum` is an additional sample read-count threshold.
`drop_zero_asvs` removes features that become all zero. `run_micro` and
`run_mito` select table families.

### Other descriptive branches

- `standard.general_stats`: enables run-level FASTQ and sequence summaries.
- `optional.sankey`: maps sample/group columns and ordering into data-loss diagrams.
- `optional.plot_upset`: configures domain, groups, Venn/UpSet behavior and formats.
- `optional.bubbleplotter`: controls count/group columns, output formats and sizing.
- `optional.umap_clustering`: controls normalization, UMAP and HDBSCAN settings.
- `optional.collectors_curve`: controls grouping, permutations, seed and presence rule.
- `optional.clustermaps`: selects ranks, top-N limits, ISA threshold columns, palettes,
  sizes, formats and mitochondrial-table behavior.

## Batch Correction and Outliers

`optional.batch_correction.enabled` activates ConQuR-based correction using `batch_col`
and `biological_covariates`. Its `conqur_*` fields configure the correction;
the UMAP/HDBSCAN fields configure diagnostics. Enabling it changes the count
table used by downstream analyses and should be justified in the study design.

`optional.outlier_detection` configures Isolation Forest, one-class SVM and HDBSCAN.
`group_cols` defines the strata, `vote_threshold` controls consensus, and the
`iso_*`, `svm_*`, and `hdbscan_*` fields tune individual detectors. Outlier
results are diagnostic unless a separately documented process removes samples.

## Retaining descriptive sample groups

Use `optional.analysis_cohort.exclude_groups` for biological study groups that
belong in QC, metadata plots and diversity but not the other downstream analyses:

```yaml
optional:
  analysis_cohort:
    sample_col: Sample
    group_col: Type_Group
    exclude_groups: [Skin Brush]
  voc_correlation:
    isa_all_type_groups: [Oral Rinse, BAL, Bronchial Brush]
    isa_exclude_nondistinct: true
```

The VOC rule excludes memberships spanning every listed airway group from all
ISA-specific outputs. ISA membership is read from explicit `s.<group>` columns;
configured palette colours follow those memberships. Cohort selection does not
alter the biological sample classification, depth QC or upstream feature-filter
denominators. Diversity retains the complete final biological cohort.

The report embeds the raw, all-library Sankey. Explicit TECH, BIO, positive-control
and depth-failure bands show where libraries leave the analysis cohort. Removed
bands occupy the lower lane; retained bands and the final type split keep their
order. HTML and SVG share the same geometry, with constrained vertical dragging
and a reset button in HTML.

## Ecological and Association Analyses

### `optional.diversity`

`sample_col`, `group1_col`, `group2_col`, `color_col`, `group_order`, and
`exclude_groups` define cohorts. `block_col` supplies the participant/block for
repeated measures. `permanova_perms` and `random_state` control inference;
`umap_neighbors` and `umap_min_dist` control visualization. The nested
`patient_aware` block configures patient/case/type columns, contralateral rules,
permutations, transformation and complete-type requirements.

### `optional.indicspecies`

V1 requires at least two grouping entries in `group_cols` when ISA is enabled.
For example, `group_cols: [type_group, Case]` requests two separate indicator
analyses. Both columns must exist in the metadata. Either column can have a
single observed value. ASPIRE tests each grouping that retains at least two
eligible levels after sample alignment and filtering. `min_n` sets the minimum
group size (default 2). `block_col` supplies participant IDs for groupings
that use blocked permutations. `perms`, `seed` and `q_threshold` control
permutations and significance.
`stratified.analyses` requests a `group_col` analysis separately within selected
levels of another column. Palette/order fields control display only.
`plot_enabled` and `aligned_plot_enabled` independently schedule the two plot
families; aligned plot thresholds are configured with `aligned_*` fields.

### `optional.voc_correlation`

- `voc_table`, `voc_sample_col`: VOC matrix and its identifier.
- `metadata_sample_col`, `patient_col`, `case_col`, `type_col`: matching and
  grouping fields.
- `sample_types`: eligible sample types.
- `sample_id_mode`, `use_legacy_voc_subset`: matching/subsetting behavior for
  established datasets.
- `correlation_direction`: reported direction for the baseline ASV-VOC output.
- `isa_correlation_direction`: direction for ISA-focused correlation outputs.
- `isa_focus_groups`, `isa_all_type_groups`,
  `isa_exclude_all_types_from_focus`: membership rules for focused ISA/VOC figures.
- `isa_exclude_nondistinct`: exclude indicators containing every configured
  `isa_all_type_groups` group from all ISA-specific VOC outputs; exclusions are audited.
- `isa_min_abs_rho`: minimum absolute Spearman magnitude for focused rows and
  columns.
- `sample_min_abs_z`: minimum absolute sample VOC z-score for focused displays.
- `voc_columns`: explicit VOC list; empty permits numeric discovery.

Patient-level inference is enabled by default within VOC analysis. Configure
`patient_inference`, `patient_permutations`, `patient_seed`,
`patient_min_patients`, `patient_min_nonzero`, and `clr_pseudocount`.
See [VOC statistics](VOC_STATISTICS.md) for normalization, permutation tests,
FDR families, outputs, and limitations of the legacy sample-level plots.

### Study-design modules

- `optional.power_analysis`: cancer/type-group sample-size grids, simulation and
  permutation counts, alpha, seed, transformation and contralateral handling.
- `optional.taxonomy_patient_aware`: taxonomic levels, prevalence, patient/case/type
  columns, contralateral handling, transformation, alpha and top-N display.
- `optional.lung_status_analysis`: patient, case, cancer-site, lung-side and derived
  tumour-side/contralateral/healthy label columns.

#### Power-analysis execution and precision

For a full study analysis, a useful starting configuration is:

```yaml
optional:
  power_analysis:
    enabled: true
    workers: 32
    sample_sizes_cancer: 4,6,8,10,15,20,30,40,50
    sample_sizes_stype: 10,15,20,25,30,40,50
    n_simulations: 1000
    n_perm: 999
    alpha: 0.05
```

Both grids count **patients**, rather than libraries or reads. The cancer grid
specifies cancer patients: the control count remains at the observed pilot count
until the requested cancer count exceeds it, then both groups use the requested
count. The sample-type grid resamples shared patient profiles for paired type
comparisons. Interpret observed-effect, null and artificial-effect simulations
according to their labels; extrapolation depends on the pilot cohort’s effects
and variability. These results guide patient recruitment, not sequencing depth.
`n_simulations` controls repeated simulations; `n_perm` controls the inner
permutation tests. The quickstart deliberately uses smaller values for execution
checks and should not determine a study’s sample size.

Power analysis distributes independent simulation replicates across worker processes.
This covers cancer/control and sample-type PERMANOVA, Shannon and taxonomic
power, plus **indicator-species power simulations** inside this module. The main
ISA analysis is unchanged. Effect-size bootstrap replicates also use workers;
input preparation and plotting remain serial. Analysis families run sequentially
and share the worker budget; permutations within a replicate remain serial.
BLAS/OpenMP libraries are limited to one thread per worker to avoid nested pools.

`workers: null` (the template default) inherits `core.resources.threads`, capped
at the CPUs visible to Nextflow. A positive integer sets a lower module-specific
limit, also capped at that budget. For a 32-thread run, use
`core.resources.threads: 32` and either `workers: null` or `workers: 32`.
`workers: 1` runs serially. Standalone execution supports
`run_power_analysis_pipeline.sh --workers N`. Parallel execution requires Linux
or another POSIX platform supporting fork, with enough memory for worker-local
bootstrap matrices. The robust simulation counts and patient grids are unchanged.

Replicate seeds and result aggregation order are independent of worker count.
PERMANOVA reuses the centered distance matrix within each permutation test.
Sample-type taxonomic power also precomputes patient/type means and uses its
validated exact signed-rank optimization, with a native SciPy fallback.
Existing sample-size stopping rules remain unchanged.

Checkpoints live under `power_analysis/effect_sizes/checkpoints/` and
`power_analysis/results/checkpoints/` in runtime publication staging. The existing
sample-type taxonomic checkpoints remain in
`power_analysis/results/.taxonomic_sample_type_checkpoints/`. Python saves every
25 completed replicates; indicator-species power saves batches of up to
`max(25, workers)` replicates. Keys include inputs, scientific settings, source
and library versions. Compatible checkpoints are reused across worker counts;
changed inputs/settings/code start new checkpoints. Keep the runtime directory
to retain these files. Progress messages report completed/cached replicates and
elapsed time.

To adopt this implementation during an existing run, first stop the old run and
wait for its tasks to exit, then restart with the same YAML and runtime directory:

```bash
./run_asv_pipeline.sh /path/to/study.yml --rerun-from GROUP_POWER_ANALYSIS
```

The controller reuses eligible upstream results and reruns power and subsequent
stages. Old serial work without checkpoints cannot recover its in-memory progress.
Do not launch concurrent runs writing the same results/runtime directory.

There is no universal required number of simulations. Keep `n_simulations: 1000`
for the full study and large-mock analysis; the quickstart uses a shorter execution check.
For an estimated power of 0.80, 1,000 simulations give Monte Carlo standard error
about 0.013 (approximately ±2.5 percentage points at 95%); 100 give about 0.040
(±7.8 points). This measures simulation precision, not uncertainty from the
original study or adequacy of its sample size. The inner `n_perm` setting is
separate. See [Morris et al. (2019)](https://doi.org/10.1002/sim.8086).

## Networks and MAG Linkage

### Additional optional modules

The complete template includes `optional.grouping_diagnostics`
(group separation and optional validated label augmentation), and
`optional.asv_mag_network` (taxonomy-filtered ASV–MAG network mapping). These are
disabled by default and do not replace the dedicated VOC or network processes.
ASV-associated chemical analyses in the publication workflow use Volatile Organic Compounds (VOCs) through `optional.voc_correlation`. The general `optional.measurement_association` extension is outside this publication workflow.

Their inputs and outputs are described in [Process Reference](PROCESS_REFERENCE.md)
and all declared parameters appear in [Parameter Catalogue](CONFIG_PARAMETERS.md).

For batch correction, `correction_policy` chooses `always` (corrected counts),
`never` (raw counts), or `auto` (quality-gated selection); check the emitted decision
table before interpreting downstream results. The opt-in `auto_biology` policy keeps
the sample-rank and batch-reduction checks and reports global Bray–Curtis rank
concordance as a diagnostic. Each fitted biological covariate must retain at
least `auto_min_bio_eta_ratio` of its original partial R² across CLR features,
adjusted for batch and the other fitted covariates. An unestimable covariate
rejects the correction. SPIEC-EASI's `pulsar_criterion`
chooses `stars` or `bstars` (bounded StARS). Set these explicitly when reproducing
an existing analysis rather than relying on defaults.

The generalized config aliases `group_power_analysis`, `taxonomy_group_association`,
and `paired_group_contrast` are accepted in place of `power_analysis`,
`taxonomy_patient_aware`, and `lung_status_analysis`, respectively. Use only one
name for each module. The corresponding terminal stages have generalized names
under the same `optional:` tier; old rerun names remain supported.

### `optional.spieceasi`

`min_relative_abundance_fraction`, `min_prevalence_fraction`, and `remove_zero_var` define the network ASV
cohort. `method`, `lambda_min_ratio`, `nlambda`, `rep_num`, `thresh`, `ncores`,
and `seed` configure inference. `edge_threshold` and `keep_negative` control the
reported graph. `force_keep_indicator_asvs` should be enabled only when the
study explicitly requires indicator taxa to bypass the standard cohort filter.

`network_enabled` schedules graph rendering. `modules_enabled`,
`module_methods`, `module_resolutions`, `module_reps`,
`module_consensus_threshold`, and `module_seed` control consensus module
detection. The remaining palette, sizing, layout, and ISA-overlay fields affect
figures rather than inference.

### `optional.network_topology`

`n_null` is the number of seeded degree-preserving configuration-model draws;
`seed` makes them reproducible. `skip_null: true` reports observed topology
without the null comparison. The input is the thresholded SPIEC-EASI graph, so
`optional.spieceasi.enabled` is required.

### `optional.asv_mag_link`

Supply one or more of `genome_qc_dir`, `genome_qc_dirs`, or `barrnap_dir`, plus
genome FASTAs where required. `min_pident` and `min_qcov` control ASV-to-SSU
matching; `threads`, `top_n`, and `plot_top_n` control execution and reporting.
Leave the module disabled when no genome/MAG data exist.

## Summary and Environments

`optional.master_summary` builds integrated ASV tables. Its directory fields identify
the enabled analysis products and `whitelist` specifies files eligible for
direct integration. `max_direct_cols` protects the output from unbounded wide
joins.

`environments` maps logical process groups to committed Conda YAMLs. Most users
should not change these paths. A change alters software provenance and should
be recorded with the run configuration and Git commit.

## Production Preflight Checklist

1. Copy `asv_pipeline_nextflow.yml` and use a new `core.paths.output_dir`.
2. Validate every absolute path and remove unused placeholder paths.
3. Confirm manifest sample IDs against metadata and all external tables.
4. Confirm primer trimming, read length and expected-error settings.
5. Pin taxonomy/SINA references when exact reproducibility matters.
6. Decide explicitly whether MITOMASTER, host filtering, control
   decontamination and batch correction apply.
7. Disable branches lacking required columns or inputs.
8. Record the Git commit and preserve the resolved YAML, manifest, report,
   checksums and logs.
