# Changelog

All notable changes to ASPIS are documented in this file.

The project follows semantic versioning for tagged public releases.

## [1.0.0] - forthcoming

First public, citable ASPIS release.

### Added

- Assay-aware project intake and materialization for local FASTQ files and
  public sequencing accessions.
- RNA-seq and smallRNA/miRNA-seq analysis branches with quality control,
  preprocessing, alignment, quantification and differential analysis.
- RNA-seq gene/transcript differential expression, enrichment, DTU/splicing
  methods and isoform-switch reporting.
- miRNA differential expression, target analysis, residual-genome
  characterization and matched miRNA-mRNA integration.
- Integrated HTML dashboards, technical PDFs, machine-readable evidence
  tables, provenance bundles and report-inventory validation.
- Local and Slurm execution documentation, neutral configuration templates,
  deterministic synthetic fixtures and an independent public-data example.
- Reproducible benchmark collection, Slurm accounting, comparison figures and
  checksum-verified evidence-bundle tooling.

### Validation

- Contract and smoke tests cover representative workflow, reporting,
  integration, benchmark and environment behavior.
- Controlled synthetic and independent public-data executions were completed
  before release preparation.

### Known limitations

- Resource requirements depend strongly on sample number, read depth,
  reference resources and enabled optional methods.
- Biological databases and restricted resources are configured externally and
  are not distributed with ASPIS.
- Cluster profiles and resource defaults must be adapted to local scheduling
  policies.
