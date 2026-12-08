# Post-publication readback handoff — 8 December 2026

This is an operational audit record only. It does not modify the numerical source, manuscript, effective MIT grant, release date or official main. No tag, Release, RTD activation or workflow dispatch was performed.

## Observed state

- Official main: `1a26d85dca64c4a3897c34f03b2453a2ff44469c`, tree `bef3e2d8ec9dba5f55378c1c5d475530792d4847`.
- GitHub releases listing returned an empty array; the exact `refs/tags/v1.0.0` lookup returned HTTP 404.
- Original CI artifact 16143131822, ZIP SHA-256 `dd3e7a708997112f545384240129fbc930b1b50b3f09b7656764cc98477ec373`; checked tar SHA-256 `5fa0b6a1b29be8c41b8f49023a71b0a0fda75f407e59a1e6d1e9e8c873407ad7`. Its citation metadata is version 1.0.0, date_released=null, mode=release_candidate.
- Public RTD latest-version metadata returned the active main branch. The fresh build-list and tag-version lookups timed out. No updated deployment claim. Prior observed successful build 36475832 was at PR10 commit 055e4177ca88393e02d15d16a362016fae16110b.

## Standalone tool

`ED2_RELEASE_PUBLICATION_READBACK_20261208.zip`, 12425 bytes, SHA-256 `2633ee1ad40c48a4c57fc34064a7eda5d1f8084b80a1e2379496701750736c43`. Contains Python standard-library-only readback tool, 21 synthetic test methods, example plan with placeholders, instructions, test log, real-archive negative-test record, and member checksums. ZIP CRCs and member hashes verified.

The tool consumes a successful report from the existing full eight-workflow candidate receipt auditor and the exact source-distribution CI ZIP. After approval and actual publication it checks the full tag resolution and commit/tree; publication status and date in the explicitly chosen timezone; the uploaded named Autotools archive's declared digest, byte size and independently downloaded bytes; and the active public version-specific RTD tag build. It refuses to accept an older successful build in place of the latest build for that version. No mutations or credentials. API/HTTP failure is not success.

All 21 synthetic tests passed, including mocked network collection. The real current CI ZIP was rejected as expected by the missing final version/date gate, using a deliberately synthetic upstream receipt only for that negative test. No real final CI PASS was asserted. Live postpublication testing remains impossible before publication. The tool neither authenticates forged offline snapshots nor verifies license authority, DOI, signed tag authenticity, live HTML rendering or new numerical correctness.

Retain this record and the separate ZIP for release operations; do not merge audit-only material into production merely to record progress. After approval and freeze, run all eight workflows on the actual final candidate, inspect evidence, publish only as authorized, then run the independent readback. See also the installation and non-root ex9 audit records on this branch.
