# Workflow, architecture and data flow

```{container} aspire-primary-workflow
[![Complete ASPIRE workflow](assets/workflow.svg)](assets/workflow.svg)
```

[Download SVG](assets/workflow.svg) · [Download PDF](assets/workflow.pdf) · [Brief overview](index.md)

The detailed figure expands the approved brief artwork: a shared processing
chain splits into ASV and optional ASV–VOC branches, then converges on reporting.
Compute diamonds, data circles and blue / gray / green colors follow the
[workflow style](WORKFLOW_STYLE.md), with the approved Trebuchet MS typography.
Software, filtering, statistical tests and outputs are placed beside their
corresponding stages. Genome linkage consumes filtered sequences independently
of network inference; linkage tables also support network overlays and module
anchors. Summary reporting includes read statistics, master summaries, Sankey,
HTML reports, module audits, logs and checksum inventories. The analysis spines summarize related operations rather than prescribe
a serial execution schedule.

The core path is optional primer removal → read QC and ASV construction → full taxonomy → optional
`CONTROL_DECONTAM` → reference screening → `FILTER_ASVS` → `PLOT_METADATA`.
Independent downstream analyses can overlap when dependencies and resources allow.
The [process reference](PROCESS_REFERENCE.md) lists task identifiers and outputs.

## Follow a full V1 run

Read down the table for prerequisites. Within a row, independent tasks can overlap. A configured run activates only the branches for which it has the required inputs.

| When inputs become available | V1 processes and handoffs |
| --- | --- |
| Paired FASTQs | Optional `PRIMER_TRIM` and `PRIMER_TRIM_CHECK`, then `FASTP_QC`, `MERGE_READS`, `FILTER_READS`, optional `RELABEL_FILTERED`, and `CONCAT_FASTAS`. |
| Pooled reads | `DEREPLICATE` → `DENOISE` → `CHIMERA_CHECK`. `CREATE_COUNT_MATRIX` maps pooled reads to the resulting ASVs. `GENERAL_STATS` uses read-stage inputs independently. |
| ASV sequences and counts | `SINA_TRIM` → `TAXONOMY`. Optional `CONTROL_DECONTAM` uses counts, taxonomy and control classes. `PREPARE_BLAST_DATABASES` supplies references for `MITOMASTER` and `MITO_DECONTAM` compiles non-target calls. |
| Filtered features | `FILTER_ASVS` produces the synchronized count table and FASTA. `PLOT_METADATA` builds metadata-linked tables. `ASV_MAG_LINK` can branch from the filtered sequences and genome references. `SANKEY` consumes read and filtering audits. |
| Metadata-linked counts | Optional `ANALYSIS_COHORT_DIAGNOSTICS` → `GROUPING_DIAGNOSTICS` → optional `GROUP_LABEL_AUGMENTATION`. `ASV_BATCH_CORRECTION` works on the full biological cohort and `ASV_META_FROM_CORRECTED` rebuilds long annotations when needed. `DIVERSITY_ANALYSIS` retains the full cohort. `ANALYSIS_COHORT` selects the downstream study subset when configured. |
| Community profiles | `PLOT_UPSET`, `BUBBLEPLOTTER`, `UMAP_CLUSTERING`, `OUTLIER_CHECKER` and `COLLECTORS_CURVE` summarize different aspects of the selected data. `INDICSPECIES` supplies `INDICSPECIES_PLOTS` and `INDICSPECIES_ALIGNED_PLOTS`. |
| Study contrasts and associations | `CLUSTERMAPS`, `GROUP_POWER_ANALYSIS`, `TAXONOMY_GROUP_ASSOCIATION` and `PAIRED_GROUP_CONTRAST` use their configured study inputs. `VOC_CORRELATION` combines measurements and ASV tables with available indicator results. `MEASUREMENT_ASSOCIATION` is the optional general-measurement extension. |
| Graphs and genome matches | `SPIECEASI` infers graphs and optionally retains specified indicators. `NETWORK_TOPOLOGY` uses the inferred thresholded graph. `NETWORK_MODULES` and `GRAPH_NETWORK` can also use configured external graphs. `ASV_MAG_NETWORK` integrates graph and genome hits. `MODULE_MAG_ANCHORS` combines module and genome-link evidence after graph analysis. |
| Publication | `MASTER_SUMMARY` integrates configured results. After Nextflow succeeds, the launcher organizes outputs and builds inventories and the HTML report. |

## Conceptual workflow

[![Workflow 1](assets/diagrams/workflow-1.svg)](assets/diagrams/workflow-1.svg)

[Mermaid source](diagrams/workflow-1.mmd)

Control prevalence filtering applies biological-only depth QC, runs separate
TECH/BIO tests, and removes their union before microbial feature filtering. Batch correction and proposed group
labels are separately configurable. Network edges and ASV–VOC correlations are
associations, rather than evidence of causal relationships.

## Software architecture

[![Workflow 2](assets/diagrams/workflow-2.svg)](assets/diagrams/workflow-2.svg)

[Zoom diagram](assets/diagrams/workflow-2.svg) · [Mermaid source](diagrams/workflow-2.mmd)

The supported entrypoint is the wrapper. It handles environment setup, resume,
logging and final publication. Independent tasks can overlap when resources
permit. Per-task threads are not a global concurrency limit. See
[expert execution guidance](EXPERT_GUIDE.md) before changing runtime locations
or passing native Nextflow options.

## Data flow and the selected analysis table

[![Workflow 3](assets/diagrams/workflow-3.svg)](assets/diagrams/workflow-3.svg)

[Mermaid source](diagrams/workflow-3.mmd)

The diagrams summarize the analytical table path. Individual descriptive
products can use their own declared metadata or intermediate inputs; consult
the process I/O reference before treating every report panel as the same cohort.
ASV-to-genome linkage uses the filtered ASV sequences and supplied genome
references; network overlays combine those links with the selected analytical
network. Exact file paths and checksums are recorded in the output inventories.

## Compact workflow overview

[![ASPIRE compact workflow overview](assets/diagrams/workflow-brief.svg)](assets/workflow-brief.svg)

[Brief SVG](assets/workflow-brief.svg) · [Brief PDF](assets/workflow-brief.pdf)


(brief-workflow-caption)=
**Figure caption.** ASPIRE connects read processing, filtered ASVs and metadata
to community analyses and ASV-VOC associations. Diversity retains the full
biological cohort; the other sample-based analyses use the selected cohort.
The analysis diamonds group related tasks rather than impose serial execution.

Within VOC analysis, data integration matches ASVs, VOC measurements and metadata.
Sample-type correlation uses the configured sample-type selection and reports
Spearman correlations with p-values and BH-adjusted q-values. Patient concordance
compares association results from relative-abundance (RA) and centered log-ratio
(CLR) normalization after aggregation within patients; patient-level permutation
tests and Benjamini-Hochberg false-discovery-rate correction (BH-FDR) support the
comparison. Case comparisons test patient-level VOC values between cancer and
control groups using Mann-Whitney permutation tests with BH-FDR; displayed
z-score summaries show mean ± SD. ISA membership supplies indicator overlays
and focused ASV-VOC clustermaps, with VOC rows, ASV columns and clustering on
both axes. Separate VOC-profile clustermaps and case-summary plots accompany
these association outputs. See [VOC statistics](VOC_STATISTICS.md) for test
families, repeated-sample handling and interpretation.

The brief workflow reproduces the approved Illustrator artwork exactly. Its
editable source export is `docs/diagrams/workflow-brief.source.svg`; rebuild it
with `python scripts/build_workflow_figures.py`. The exported lettering is
outlined Myriad Pro, so the brief figure does not depend on browser fonts.
The detailed workflow and supporting diagrams use Trebuchet MS, the approved
locally available substitute for Myriad Pro. PDF rendering requires that font
to be installed locally.

Biological depth QC precedes contamination removal; final microbial abundance
filtering precedes metadata construction. The mock's 0.1% relative-abundance
threshold applies within biological samples, alongside a 5% nonzero-prevalence
requirement across those samples. Control presence alone never
causes removal: the configured decontam prevalence-score threshold must be met.

## Optional primer removal

Enable [Cutadapt primer trimming](primer-trimming.md) to detect and remove paired primers before fastp. Set all four fixed fastp clipping values to zero when enabling this module. The primer audit records retained and discarded pairs, and a cohort check requires a single amplicon family before ASV construction.

Configured `optional.analysis_cohort.exclude_groups` values are retained in
metadata plots and diversity but removed from the other sample-based optional
analyses. The selector publishes an audit and synchronizes metadata, counts,
long tables and CLR rows. Grouping diagnostics use the selected raw cohort;
batch preparation retains the full biological cohort for consistent diversity
inputs, followed by downstream cohort selection.
