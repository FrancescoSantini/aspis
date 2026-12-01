# ASPIS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24715850.svg)](https://doi.org/10.5281/zenodo.24715850)

ASPIS (Assay-aware Sequencing Pipeline for Integrative Studies) is a 
Snakemake 9 workflow for reproducible RNA-seq, smallRNA/miRNA-seq,
and integrated multi-assay sequencing projects. It materializes sequencing
libraries into a canonical project manifest, routes libraries through
assay-specific branches, and produces both human-readable reports and
machine-readable result tables.

The workflow is designed for project-scale analyses where the same biological
samples may have RNA-seq and smallRNA-seq evidence. ASPIS keeps those layers
separate while also building matched cross-assay summaries for review.

## Main Capabilities

- Materialize local FASTQ files or public SRA/ENA run accessions into a
  reproducible run namespace.
- Plan assay-aware branches from one intake table, with support for `rnaseq`
  and `smallrna` libraries.
- Run FASTQ inspection, preprocessing, alignment, quantification, QC summaries,
  and design diagnostics.
- Analyze RNA-seq at gene and transcript level with DESeq2.
- Run optional RNA-seq feature-set enrichment when explicit GMT or table
  resources are configured.
- Run isoform-switch reports and differential transcript usage/splicing
  methods, including DRIMSeq, DEXSeq transcript-feature usage, DEXSeq exon-bin
  usage, SUPPA2, and rMATS when the required tools and inputs are available.
- Analyze smallRNA/miRNA differential expression and optional miRNA target
  enrichment.
- Integrate matched RNA-seq and smallRNA-seq contrasts through miRNA-target
  evidence tables.
- Render run dashboards, canonical project evidence-layer reports, contrast
  summaries, plot atlases, technical PDFs, status manifests, and audit tables.

## Repository Layout

```text
Snakefile                         Workflow rules
config/aspis.yaml                 Base configuration
config/templates/                 Neutral real-project templates
examples/synthetic_project/       Deterministic matched-assay technical fixture
examples/public_encode_demo/      Independent ENCODE matched-assay demonstration
config/local/                     User-created, Git-ignored project inputs
envs/aspis-snakemake.yaml         Conda/Mamba environment
workflow/scripts/                 Python and R helper scripts
profiles/slurm/                   Snakemake SLURM profile
docs/                             Detailed usage and resource documentation
tests/                            Smoke tests and contract tests
```

## Installation

ASPIS is distributed as a Snakemake workflow. The recommended environment is
defined in `envs/aspis-snakemake.yaml`.

```bash
git clone https://github.com/FrancescoSantini/aspis.git
cd aspis

mamba env create -f envs/aspis-snakemake.yaml
conda activate aspis-smk9

snakemake --version
```

If the environment already exists:

```bash
mamba env update -n aspis-smk9 -f envs/aspis-snakemake.yaml --prune
```

Some optional analyses require additional tools or reference resources. See
`docs/optional_tool_environments.md` for optional method-specific guidance.

## Quick Start

For a new project, start with the neutral templates. They are deliberately
free of site, cluster, study, and biological-resource assumptions.

```bash
git clone https://github.com/FrancescoSantini/aspis.git
cd aspis

mamba env create -f envs/aspis-snakemake.yaml
conda activate aspis-smk9

mkdir -p config/local
cp config/templates/aspis_project.template.yaml config/local/my_project.yaml
cp config/templates/intake_project.template.tsv config/local/my_project.tsv
```

Edit both copied files, replacing every `MY_PROJECT` and `/path/to/...`
placeholder. Begin with a dry run; it constructs the dependency graph without
submitting or executing analysis jobs.

```bash
snakemake results/MY_PROJECT/index.html \
  --configfile config/local/my_project.yaml \
  --cores 4 \
  --dry-run
```

See [the quick-start guide](docs/quickstart.md) for the complete local and
SLURM commands, and [the configuration reference](docs/configuration_reference.md)
for required settings and optional analyses.

For reproducible timing and resource measurements, see
[the benchmarking guide](docs/benchmarking.md). Local and HPC measurements are
recorded and interpreted separately.

The G100 protocol in that guide covers per-rule SLURM accounting, successful
versus failed attempt handling, multi-run comparison tables, vector benchmark
figures, and assembly of a checksum-verified evidence bundle. Controlled
multiplied fixtures are described as input-volume tests; the independent
ENCODE demonstration is kept separate as the real-world application case.

## Intake Table

Each row in the intake table represents one sequencing library. The neutral
template is `config/templates/intake_project.template.tsv`.

Required columns are intentionally minimal:

- `library_id`: stable unique library identifier.
- `input_1`: local FASTQ path or public run accession.

Recommended columns for real projects:

- `biospecimen_id`: biological sample identifier used to match assays.
- `project`: project or biological system name.
- `assay_hint`: `rnaseq` or `smallrna`.
- `input_2`: second FASTQ for paired-end libraries.
- `condition`: biological condition used in contrasts.
- `time_h`, `dose`, `dose_unit`, `replicate`, `batch`: design metadata used for
  stratification, reporting, and model formulas.

Local files may be single-end or paired-end FASTQs. Public run accessions are
materialized with `sra-tools`; layout is inspected during materialization.

## Project Configuration

Start from `config/templates/aspis_project.template.yaml`. It supports
RNA-seq-only, smallRNA-only, and matched RNA-seq/smallRNA projects: enable the
assay branches that apply to the project and leave unrelated branches disabled.

Then edit `config/local/my_project.yaml` to set:

- `intake`: path to the project intake table.
- `paths`: a unique run namespace under `work/`, `meta/`, and `results/`.
- `resources`: genome, annotation, aligner indexes, miRNA references,
  feature-set resources, and target resources.
- `design`: condition column, control label, formula, covariates, and blocking
  factors.
- assay sections such as `rnaseq_alignment`, `rnaseq_quantification`,
  `rnaseq_differential`, `rnaseq_dtu`, and `smallrna`.

Use a new `paths.*` namespace for each independent run. This prevents results
from different configurations from being mixed. Keep the copied configuration
and intake table with the delivered results; `config/local/` is ignored by Git
so that private paths and sample metadata are not committed accidentally.

## Reference Resources

ASPIS does not bundle biological databases or restricted resources. Configure
them explicitly in the project YAML.

Typical RNA-seq resources:

- genome FASTA.
- gene annotation GTF.
- STAR or HISAT2 index, or enough information to build one.
- optional feature-set GMT or table files for GO, Reactome, or other licensed
  resources.

Typical smallRNA resources:

- mature miRNA FASTA, for example from miRBase.
- contaminant FASTA for depletion.
- residual genome reference, when residual alignment is enabled.
- optional miRNA target tables and target feature-set tables.

Feature-set enrichment and miRNA target analysis run only when explicit
resources are configured. When resources are absent, reports mark the analysis
as `not_configured` instead of silently pretending it ran.

Resource licensing is the responsibility of the user. Open resources such as GO
and Reactome can be prepared for public workflows. Restricted resources such as
commercial databases, KEGG, or MSigDB collections should only be used when the
user has the appropriate rights.

See:

- `docs/resource_preparation.md`
- `docs/feature_set_resources.md`
- `docs/optional_tool_environments.md`

## Running Locally

Always start with a dry run:

```bash
snakemake results/MY_PROJECT/index.html \
  --configfile config/local/my_project.yaml \
  --cores 4 \
  --dry-run
```

Run the workflow:

```bash
snakemake results/MY_PROJECT/index.html \
  --configfile config/local/my_project.yaml \
  --cores 8 \
  --rerun-incomplete
```

To build a specific final dashboard, target the run index:

```bash
snakemake results/MY_PROJECT/index.html \
  --configfile config/local/my_project.yaml \
  --cores 8 \
  --rerun-incomplete
```

Replace `MY_PROJECT` with the namespace configured under `paths.run_dashboard`.

## Running On SLURM

ASPIS includes a Snakemake SLURM profile in `profiles/slurm`.

```bash
snakemake results/MY_PROJECT/index.html \
  --workflow-profile profiles/slurm \
  --configfile config/local/my_project.yaml \
  --rerun-incomplete
```

Cluster resource defaults should be adapted to the local site policy. Runtime,
memory, partition, account, and disk requests can be set through the profile,
the project configuration, or command-line `--set-resources` values.

## Outputs

ASPIS separates transient work, metadata, and final results:

```text
work/<run_id>/       Materialized inputs, scratch files, and temporary outputs
meta/<run_id>/       Manifests, analysis plan, environment report, audit data
results/<run_id>/    Reports, tables, plots, PDFs, and final branch outputs
```

Main report entry points:

- `results/<run_id>/index.html`: run-level dashboard.
- `results/<run_id>/projects/<project>/index.html`: integrated project report.
- `results/<run_id>/projects/<project>/layers/<layer>/index.html`: canonical
  detailed report for one evidence layer.
- `results/<run_id>/projects/<project>/layers/<layer>/technical_report.pdf`:
  portable PDF for one evidence layer.
- `results/<run_id>/projects/<project>/technical_report.pdf`: combined project
  PDF assembled from all canonical evidence-layer PDFs.

The project report is organized around:

- project overview and contrast evidence matrix.
- RNA-seq differential expression.
- RNA-seq feature-set enrichment.
- DTU and splicing methods.
- isoform-switch candidates and DTU support.
- smallRNA differential expression.
- miRNA targets and matched miRNA-mRNA evidence.
- QC, design, provenance, and source artifacts.

HTML reports are intended for navigation and review. TSV manifests and result
tables are the source of truth for downstream analysis. PDFs are rendered as
portable summaries for sharing, not as replacements for the tabular outputs.

## Testing

Run the local smoke tests after editing workflow logic:

```bash
bash tests/run_local_smokes.sh
```

For a compact end-to-end matched RNA-seq/smallRNA-seq example with known input
signals, see `examples/synthetic_project/README.md`.

Selected contract tests can also be run directly, for example:

```bash
python3 tests/validate_project_report_contract.py
python3 tests/validate_biological_integration_contract.py
python3 tests/validate_resource_mapping_qa_contract.py
```

The test suite focuses on workflow contracts, report inventory, resource
handling, and representative smoke runs. Large biological validation runs are
expected to be executed by users on their own data and compute environment.

## Documentation

Detailed documentation lives in `docs/`:

- `docs/resource_preparation.md`: preparing open reference resources.
- `docs/feature_set_resources.md`: feature-set table and GMT contracts.
- `docs/rnaseq_real_project.md`: RNA-seq project setup.
- `docs/smallrna_real_project.md`: smallRNA project setup.
- `docs/optional_tool_environments.md`: optional DTU/splicing tools.
- `docs/quickstart.md`: first real-project setup and execution.
- `docs/configuration_reference.md`: configuration and intake reference.
- `docs/benchmarking.md`: local and G100 benchmark execution, accounting,
  comparison figures, and evidence-bundle assembly.
- `docs/releasing.md`: metadata validation, tagging, GitHub release and Zenodo
  archival procedure.

Cluster execution should be adapted through the project config, environment,
Snakemake CLI defaults, or `profiles/slurm/`.

## License

ASPIS is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

See `LICENSE` for details.

## Versioning and releases

ASPIS uses semantic versioning for tagged public releases. The first stable
release is `v1.0.0`. Use a tagged release for reproducible analyses; the
`main` branch represents the current development state. Release changes are
summarized in `CHANGELOG.md`, and the corresponding release notes are kept
under `docs/releases/`.

## Citation

Citation metadata for ASPIS is provided in `CITATION.cff`. GitHub displays a
ready-to-copy software citation from that file, while `.zenodo.json` supplies
the corresponding metadata for archival of tagged releases through Zenodo.

The sole software creator for v1.0.0 is Francesco Santini
(ORCID: `0000-0003-3345-7106`). Cite the archived v1.0.0 release using
[doi:10.5281/zenodo.24715851](https://doi.org/10.5281/zenodo.24715851).
The concept DOI for all ASPIS versions is
[doi:10.5281/zenodo.24715850](https://doi.org/10.5281/zenodo.24715850).

The checksum-verified synthetic and public ENCODE benchmark evidence for
v1.0.0 is archived separately as a dataset at
[doi:10.5281/zenodo.24716352](https://doi.org/10.5281/zenodo.24716352). Its
concept DOI is
[doi:10.5281/zenodo.24716351](https://doi.org/10.5281/zenodo.24716351).

## Reproducibility Notes

- Keep raw sequencing data outside the Git repository.
- Use stable `library_id` and `biospecimen_id` values.
- Use one run namespace per project configuration.
- Record exact reference releases and checksums for public analyses.
- Configure licensed resources explicitly and document their provenance.
- Inspect `meta/<run_id>/environment_report.tsv` and
  `logs/execution/*.execution.tsv` when auditing a run.
- Preserve the project YAML, intake TSV, report inventory, and reference
  resource checksums with each delivered result set.

## Scope

ASPIS automates sequencing analysis and evidence organization. It does not make
automated biological claims. Reports summarize statistical outputs, QC state,
resource availability, and cross-assay links so that domain experts can review
the evidence.
