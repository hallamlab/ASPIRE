# Workflow, architecture and data flow

## Compact workflow overview

```{container} aspire-compact-workflow
[![ASPIRE workflow from reads through ASV and ASV–VOC analyses to reporting](assets/workflow-brief.svg)](assets/workflow-brief.svg)
```

(brief-workflow-caption)=
**Figure caption.** Paired reads yield amplicon sequence variants (ASVs). Metadata links their counts to samples and participants. Community analyses use these profiles directly. A second branch compares them with volatile organic compounds (VOCs) when measurements are available. Independent analyses can run in parallel.

[Overview SVG](assets/workflow-brief.svg) · [Overview PDF](assets/workflow-brief.pdf) · [Jump to the full workflow](#full-workflow)

## Follow a full V1 run

Read down for the order of the shared steps. After filtering, follow the inputs for the branch you want. The [process reference](PROCESS_REFERENCE.md) gives each task’s inputs and outputs.

| Starting material | Tasks and handoffs |
| --- | --- |
| Paired FASTQs | Optional `PRIMER_TRIM` and `PRIMER_TRIM_CHECK` precede `FASTP_QC`, `MERGE_READS` and `FILTER_READS`. Optional `RELABEL_FILTERED` precedes `CONCAT_FASTAS`. |
| Pooled reads | `DEREPLICATE` → `DENOISE` → `CHIMERA_CHECK`. `CREATE_COUNT_MATRIX` maps reads to ASVs. `GENERAL_STATS` independently summarizes read stages. |
| ASVs, counts and controls | `SINA_TRIM` → `TAXONOMY` for all ASVs. Optional `CONTROL_DECONTAM` uses counts, taxonomy and control classes. `PREPARE_BLAST_DATABASES` supplies references to `MITOMASTER`. `MITO_DECONTAM` compiles non-target calls. |
| Filtered features | `FILTER_ASVS` synchronizes counts and FASTA. `PLOT_METADATA` links counts to metadata. `ASV_MAG_LINK` can use the filtered FASTA immediately. `SANKEY` summarizes read and filtering audits. |
| Metadata-linked counts | `ANALYSIS_COHORT_DIAGNOSTICS` → `GROUPING_DIAGNOSTICS` → optional `GROUP_LABEL_AUGMENTATION`. Optional `ASV_BATCH_CORRECTION` prepares full-cohort counts. `ASV_META_FROM_CORRECTED` rebuilds long annotations when needed. `DIVERSITY_ANALYSIS` uses the full biological cohort. `ANALYSIS_COHORT` selects the downstream study subset. |
| Community profiles | `PLOT_UPSET`, `BUBBLEPLOTTER`, `UMAP_CLUSTERING`, `OUTLIER_CHECKER` and `COLLECTORS_CURVE` summarize the selected data. `INDICSPECIES` supplies `INDICSPECIES_PLOTS` and `INDICSPECIES_ALIGNED_PLOTS`. |
| Study contrasts and measurements | `CLUSTERMAPS`, `GROUP_POWER_ANALYSIS`, `TAXONOMY_GROUP_ASSOCIATION` and `PAIRED_GROUP_CONTRAST` use their configured study inputs. `VOC_CORRELATION` joins chemistry and ASV profiles with available indicator results. `MEASUREMENT_ASSOCIATION` supports other measurements. |
| Graphs and genome hits | `SPIECEASI` infers graphs and can retain specified indicators. `NETWORK_TOPOLOGY` uses the inferred thresholded graph. `NETWORK_MODULES` and `GRAPH_NETWORK` also accept external graphs. `ASV_MAG_NETWORK` overlays genome hits. `MODULE_MAG_ANCHORS` joins module and genome-link evidence. |
| Publication | `MASTER_SUMMARY` integrates results. After Nextflow succeeds, the launcher organizes module outputs, writes the HTML report, and publishes logs and checksum inventories. |

## Optional primer removal

With [Cutadapt primer trimming](primer-trimming.md) enabled, set all four fixed fastp clipping values to zero. The primer audit counts retained and discarded pairs. ASV construction proceeds once the cohort passes the single-amplicon-family check.

## Conceptual workflow

[![Dependencies from paired reads to filtered ASVs, community analyses and genome links](assets/diagrams/workflow-1.svg)](assets/diagrams/workflow-1.svg)

[Mermaid source](diagrams/workflow-1.mmd)

Depth QC applies to biological samples. Separate TECH and BIO prevalence tests flag features associated with each control class. ASPIRE removes the union of features passing the configured decontam thresholds, then screens non-targets and filters microbial features. In the vignette, an ASV must reach 0.1% relative abundance in at least one biological sample and occur in at least 5% of biological samples. [Decontamination](decontamination.md)

## Software architecture

[![Launcher, Nextflow task environments and published outputs](assets/diagrams/workflow-2.svg)](assets/diagrams/workflow-2.svg)

[Open SVG](assets/diagrams/workflow-2.svg) · [Mermaid source](diagrams/workflow-2.mmd)

The launcher manages environments, resume, logging and publication. Nextflow schedules ready tasks against available resources. Each task has its own thread allocation. [Execution guidance](EXPERT_GUIDE.md)

## Data flow and the selected analysis table

[![Control filtering and the split between full-cohort diversity and selected-cohort analyses](assets/diagrams/workflow-3.svg)](assets/diagrams/workflow-3.svg)

[Mermaid source](diagrams/workflow-3.mmd)

Grouping diagnostics use the selected raw cohort. Label augmentation and batch correction can be enabled separately. Batch preparation preserves the full biological cohort for diversity. Groups listed in `optional.analysis_cohort.exclude_groups` remain in metadata plots and diversity. The downstream selector synchronizes counts, metadata, long annotations and CLR rows, and records exclusions. Each descriptive output follows its declared inputs. [Analysis cohorts](analysis-cohorts.md)

## Full workflow

The diamonds group related analyses. The arrows show the shared processing order, the filtered FASTA used for genome linkage, and the indicator results used in VOC heatmaps.

- **Read processing and taxonomy.** After optional relabelling and pooling, VSEARCH dereplicates and denoises reads, removes chimeras and maps reads back to the inferred ASVs. Taxonomy outputs retain confidence and reference provenance. Feature filtering drops zero-count ASVs and records exclusions. [Reads to ASVs](reads-to-asvs.md)
- **Community profiles.** Shannon diversity, Bray–Curtis and Jaccard distances, ordination and PERMANOVA use the full cohort (scikit-bio and vegan). Collector curves use the study cohort. Indicator tests use permutations and FDR adjustment. Hierarchical clustermaps, paired contrasts and patient-count power simulations describe the study design. [Community analyses](analyses.md)
- **VOC associations.** Spearman tests report p-values and BH-adjusted q-values for configured sample types. ASPIRE aggregates measurements within each patient, tests associations by permutation and checks concordance between relative abundance and centered log-ratio (CLR) results. Case comparisons use Mann–Whitney permutation tests with BH adjustment. Z-score plots show mean ± SD. Heatmaps cluster VOC rows and ASV columns and can focus on indicator ASVs. Separate VOC-profile heatmaps summarize chemistry. These tests quantify associations. [VOC statistics](VOC_STATISTICS.md)
- **Networks and genomes.** SPIEC-EASI, igraph and NetworkX support graph inference, consensus modules, null topology and graph export. Genome matching uses BLAST+ and genome-derived 16S references. Identity, query coverage and taxonomy determine unique or ambiguous hits. Linkage tables carry genome QC metadata and can annotate networks and anchor modules. [Networks and genomes](networks-and-genomes.md)

[Full-size SVG](assets/workflow.svg) · [Download PDF](assets/workflow.pdf) · [Compact overview](#compact-workflow-overview)

```{container} aspire-primary-workflow
[![Full ASPIRE workflow with processing stages, methods, genome linkage, ASV and VOC analyses, and reporting](assets/workflow.svg)](assets/workflow.svg)
```
