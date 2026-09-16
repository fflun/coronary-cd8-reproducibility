# Data/reference acquisition and non-bundled dependencies

No expression matrix, author RDS, clinical crosswalk, patient-level table or reference object is bundled.

| Resource | Actual role / acquisition boundary |
|---|---|
| GSE131778 | GEO author matrix; historical loader and library suffix parsing archived. |
| GSE198750 | GEO 10x-format archives; original coronary-subset loader archived. Non-diseased sampled arteries are not automatically healthy patients. |
| GSE184073 | GEO CD45-enriched pooled plaque matrices; the project doublet/lineage branch and later keep-rule correction are archived. |
| GSE314596 | Author-processed expression/ADT object is an input, not a project-generated FASTQ product. Clinical ID bridge remains unresolved. |
| GSE317680 | Author-processed input; actual independent-patient and paired-sample relations require the excluded governed sidecars. |
| GSE218166 | Historical auxiliary/mapping branch; not simply another cohort in the current16,323-cell CD8 denominator. |

Official GEO landing pages follow `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=ACCESSION`. Consult the audit workflow ledger for actual inclusion, source granularity and unresolved items; do not download or append datasets automatically.

Human reference: `CD8T_human_ref_v1.rds`,10,045 cells/seven reference classes, SHA256 `03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99`. The executed ProjecTILs pin is `1159e1778820180fd0233bbfc0d7f296e35bd25f` (3.7.0). Obtain author resources from the official ProjecTILs documentation: https://github.com/carmonalab/ProjecTILs . Exact construction-commit-to-published-RDS closure remains unverified; newer default references are not interchangeable.

Fixed Human query object SHA256: `52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634`. Only the identity checksum is shared. This checksum does not grant object access or assert biological identity.

BIOLOGY Hallmark definitions: fixed MSigDB2025.1.Hs resources under the project's scientific input records. Acquire under applicable MSigDB terms; resources are not bundled and a current-version download is not a substitute. Fixed candidate/matching/axis-definition input contracts must be provided separately. Six-cell clinical evidence and clinical linkage inputs are deliberately absent.
