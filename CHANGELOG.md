# Changelog

All notable changes to ProteoVaultR are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.1] - 2026-12-15

### Added

- Read ProteoVault schema 1.2.0 and preserve separate OpenSWATH fractions in precursor matrices and exports (2026-12-15).

- Add a pkgdown site with ten executed-data guides, grouped function reference, and a README table of contents (2026-11-23).

- Add a pkgdown workflow with a checksum-verified HepG2 DIA cache, S3 fallback downloads, and publication from `docs/site/` (2026-11-23).

- Add `theme_boutroslab()` and native DDA peptide quantity-distribution plots (2026-11-23).

### Fixed

- Plot TMT QC channels separately in plex/reporter order and retain significance colors on labeled volcano points (2026-11-23).

## [0.2.0] - 2026-11-20

### Added

- Read native DDA peptide quantities and TMT precursor observations, including reporter channels, source feature IDs, retention times, and matched spectra.

- Fit limma differential-abundance contrasts on exported assays with validated designs and annotated results.

- Plot limma contrasts as BPG or ggplot volcano plots with transformed probability axes and selected protein annotations.

- Export protein-group, precursor, and aggregated peptide quantities with sample and feature annotations as a `SummarizedExperiment`.

- List the tables and views present in a vault with `list_vault_tables()`.

- Plot a selected protein group's abundance across samples with `plot_protein_abundance()`, optionally coloring bars by attached sample metadata.

### Changed

- Migrate the package license from GPL to BSD 3-Clause and update license documentation and package metadata.

- Resolve quantity methods from the source inventory, preserve TMT PSM plex names, and clarify protein sources and identifiers in peptide exports.

- Select consistent TMT precursor observations across reporter channels, with explicit aggregation choices and quantity-scale checks.

- Select exact protein-group or precursor quantification methods in quantity distribution plots.

- Plot protein-group and precursor quantity distributions without log transformation when requested.

- Draw visible black borders around bars in BPG and ggplot QC plots.

- Select and order QC boxplot group levels with `plot_qc_boxplot(levels = ...)`.

- Read DIA-NN report precursor quantities from core vaults without a `quant-details` layer.

- Attach sample metadata to vault objects in memory and use sample IDs in quantity plot labels.

- Read ProteoVault schema 1.1.0 and expose UniProt protein annotations through `tbl_protein_identifiers()`.

- Use source group labels as default protein matrix row names and allow selecting internal group IDs and duplicate handling.

## [0.1.0] - 2026-10-30

### Added

- Read-only access to ProteoVault schema 1.0.0 with lazy queries for PSMs, scores, protein groups, and quantification results.
- Protein-group and precursor abundance matrices, quantified-feature summaries, and source selection.
- QC metric access and plots for charge counts, metric distributions, precursor quantities, and protein-group quantities.
- Protein sequence coverage plots with validated peptide and PTM annotations.
- R help pages, vignettes, a synthetic DuckDB fixture, tests, and R CMD check CI.

[0.1.0]: https://github.com/TheBoutrosLab/package-ProteoVaultR/releases/tag/v0.1.0
[0.2.0]: https://github.com/TheBoutrosLab/package-ProteoVaultR/compare/v0.1.0...v0.2.0
[0.2.1]: https://github.com/TheBoutrosLab/package-ProteoVaultR/compare/v0.2.0...v0.2.1
[unreleased]: https://github.com/TheBoutrosLab/package-ProteoVaultR/compare/v0.2.1...HEAD
