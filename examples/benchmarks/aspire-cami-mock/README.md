# aspire-cami-mock: demonstration run record

The historical files below document the fixed-clipping run of the 50-patient, 179-library demonstration.
The dedicated demonstration section is `docs/cami-mock.md`.

- `validation.txt`: all 29 checks passed on 7 October 2026. Only the local output
  directory in the log is replaced with the public benchmark name.
- `parameters.yml`: the published run configuration, with local filesystem paths
  replaced by explicit placeholders. Generate a runnable configuration with
  `examples/configure_mock_run.sh`.
- `provenance.json`: dataset/table/configuration hashes, sample and ASV counts,
  task status counts and the recorded Nextflow version.

The result tables and FASTQs remain in the completed run and dataset directories.
The provenance hashes identify those exact inputs and outputs independently of
how a local directory is named. For the compact installation fixture, use
`examples/run_quickstart.sh`.

The [Cutadapt validation log](cutadapt-validation.txt) records the later run on the same dataset. It passed 31 checks and retained 185 ASVs. The current vignette uses the clean December 4 run of ASPIRE V1 at revision `163c5e3`. Its [figure index](vignette-figure-index.tsv) maps the figures and screenshots to the results archive. Its [validation log](clean-run-validation.txt) records the 31 checks with the local results path shortened to `results/`.
