# Coronary CD8 research: methods, code and audit

This private research-code archive documents an existing coronary/vascular single-cell CD8 analysis. It is **not a backup of the research workspace** and contains no expression objects, clinical linkage tables, credentials, server connection details or private conversations.

## Scientific scope

The current main line is the description of all 16,323 operational CD8 cells and their 11 working clusters. Historical 127 candidate and 473 supporting cells are disjoint rule-defined sets. The separate reference-mapping branch assigns 18 cells a `CD8.TPEX` working label; these do not overlap either historical set. Six of those 18 have presently traceable patient context. These are not a serial 473 → 127 → 18 → 6 selection funnel.

Neither labels nor algorithm support establish Tpex identity. Disease inference and human–mouse homology are not established. Mouse work remains paused. See `audit/audit_report_zh.md` for evidence and unresolved issues.

## What can be reproduced here

1. Run the included small synthetic/static tests with Python 3.12: `python -m unittest discover -s tests -v`.
2. Inspect the actual analysis source, version/parameter notes and node order in `docs/run_order.md` and `audit/workflow_ledger.csv`.
3. Scientific re-execution requires separately acquired, authorized source matrices/author objects and references. The relevant historical software environments and local path bindings must be prepared first. The archive does **not** claim a turnkey FASTQ-to-result pipeline or a verified full end-to-end rerun.

Do not run every historical script in filename order. Reviewed entry/partition tables and checkpoint recovery stages are explicit dependencies; some obsolete branches are retained solely to explain historical claims.

## Source versus packaging changes

`analysis/` contains 40 allowlisted historical code/configuration files, not a newly implemented core algorithm. Machine-specific roots are replaced with clearly named placeholders. `provenance/code_manifest.csv` records original source locators and hashes; `provenance/packaging.diff` records packaging-only changes with original private machine literals masked also in removed lines. The published diff is therefore a redacted change record, not a disclosure of private original paths. Original scientific workspace files were not edited. Placeholders must be bound to local authorized resources; there is no network launcher in this package.

Five source files containing literal patient relationships or connection behavior were excluded intact, with reasons in `provenance/excluded_sources.csv`. The clinical-linkage and six-cell source chain is not directly reproducible from this repository alone; the report preserves its audit conclusions without uploading patient-level tables. The configuration is a template, not an automatically tested fresh-machine scientific runner.

The audit documents important method ambiguities rather than silently correcting frozen results. In particular, a graph named `cd8_snn` must not be assumed to be an SNN graph, and the project-specific DoubletFinder rewrite needs source/behavior qualification.

## Data and third-party rights

See `docs/data_and_references.md`, `environment/verified_versions.csv` and `THIRD_PARTY_NOTICES.md`. Source version records are not a complete dependency lock. No license is invented for project code; private access does not confer redistribution permission. Third-party packages are referenced, not vendored. Respect each source dataset's actual access terms.

## Audit delivery

The audit report, workflow source/renderings, issue register, paper-method comparison and tests are together under `audit/` and `tests/`. Publication receipts state the actual branch/commit and remote checks. No future scientific follow-up is authorized by this repository.
