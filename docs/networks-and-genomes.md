# Networks, modules and genome links

## Link filtered ASVs to genomes

`optional.asv_mag_link` uses the filtered ASV FASTA and supplied genome or barrnap references. This branch can start as soon as the sequences are ready.

## Infer or load a network

`optional.spieceasi` estimates a microbial association graph from the selected wide count table. Configured indicator retention also uses ISA results. The graph workflow can use external graph and node-feature files when inference is disabled.

## Detect modules and evaluate topology

`NETWORK_MODULES` assigns graph communities. `optional.network_topology` evaluates the thresholded inferred graph against degree-preserving null graphs. `GRAPH_NETWORK` uses the graph, counts, metadata and configured overlays to render network views.

## Combine network and genome results

`optional.asv_mag_network` joins ASV–genome links to the selected graph. `MODULE_MAG_ANCHORS` integrates the links, module assignments and graph outputs for module-level summaries.

## SPARK Supplement Functionality

The mapping from analyses reported in the SPARK and ASPIRE
manuscripts to workflow switches, implementations, and outputs is documented in
[`docs/SPARK_FUNCTIONALITY.md`](SPARK_FUNCTIONALITY.md). The private
full-study run uses 1,000 degree-preserving null networks. The public mock
configuration uses 100 draws to demonstrate the same method in less time.
