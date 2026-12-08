# Frozen-candidate CI operations — 8 December 2026

**Preparation only; no final release qualification.** No changes to official main, numerical source, manuscript, license, publication date, tag, or release.

## Observed official baseline

QS-Cube/ED2 main: `1a26d85dca64c4a3897c34f03b2453a2ff44469c`, tree `bef3e2d8ec9dba5f55378c1c5d475530792d4847`. All eight workflow definitions returned active state from the connected GitHub API:

| Workflow | Workflow ID |
| --- | ---: |
| main-generic-csr.yml | 423396334 |
| main-csr-direct.yml | 423396332 |
| main-csr-release.yml | 423396333 |
| certified-lex-basis.yml | 445103607 |
| intel-oneapi-ifx-mkl.yml | 423950065 |
| ed2-docs-qa.yml | 423396331 |
| release-readiness.yml | 423599161 |
| ex9-reproduction.yml | 445103606 |

All seven historical reference commits enumerated in the release candidate plan are confirmed ancestors of this main (each compare reports zero behind and the reference itself as merge base). No new workflow dispatch was performed. The current archived source's own metadata checker rejects prospective v1.0.0 due to unset CFF date-released, as expected for an unpublished candidate.

## Operations helper

`ED2_FINAL_CI_OPERATIONS_20261208.zip`, 12527 bytes, SHA-256
`5a627f6d187b25865611a60dab046709e191fdcf292313cf13c5cd3e1148c02a`.
Includes final_ci.py, Japanese operating instructions, 18 passing unit tests and log, condensed live preflight observations, real candidate metadata negative test and member checksums. ZIP CRCs and member checksums verified.

The tool is the front end to the existing candidate_ci_receipt.py, not its replacement. Once approval and an actual publication date have been determined and the official main integrated, use a dedicated frozen branch at the same exact SHA, and a clean full-history checkout. Prepare checks local and remote identity, tag metadata, explicit date and simple license scalar, historical ancestry, active workflows and prior run IDs. Dispatch requires explicit --execute and a new journal; partial failures are not automatically retried. Discover selects exactly one new successful first manual-dispatch attempt per workflow, checks repository/branch/SHA/workflow identities, and rejects incomplete lists and ambiguous results. Run-ID mapping PASS is not receipt audit PASS. Next use the existing eight-workflow, 15-job, 15-artifact receipt audit, review scientific and authorization gates, then the separate publication readback after actual publication.

GitHub CLI is not installed in the current sandbox, and the connected GitHub API disallowed the workflow-specific run-list query. Live gh integration and real dispatch have not been tested; the REST filter contract is documented at https://docs.github.com/en/rest/actions/workflow-runs#list-workflow-runs-for-a-workflow . Tests use mocked API and CLI responses. The helper does not guarantee atomicity against concurrent remote edits, approve licensing or authorize publication.

Retain the audit-only branch separately. Do not merge solely to record the review.
