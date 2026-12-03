# From paired reads to counts and taxonomy

After optional primer trimming, `FASTP_QC` processes each library. `MERGE_READS` joins overlapping mates and `FILTER_READS` applies the configured length and quality thresholds. When enabled, `RELABEL_FILTERED` adds sample labels before `CONCAT_FASTAS` pools the filtered sequences.

`DEREPLICATE` collapses identical sequences. `DENOISE` infers candidate ASVs and `CHIMERA_CHECK` removes chimeras. `CREATE_COUNT_MATRIX` maps the pooled reads back to the retained sequences to recover sample-level counts. `GENERAL_STATS` can summarize the read stages independently from taxonomy.

`SINA_TRIM` aligns the inferred sequences and trims the configured region. `TAXONOMY` assigns labels to the full ASV set, including control-only ASVs. The counts, sequences and taxonomy are now available for [control decontamination](decontamination.md) and [final filtering](analysis-tables.md).
