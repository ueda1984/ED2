# Preparing the next release candidate

The scientific documentation, application recipes, reproducible figure
tools and final PRESTO scaleup results are qualified with distinct evidence.
Attach each review and native computation to its immutable source and inputs
when preparing a candidate.

This plan builds on [release qualification](release-qualification.md). It does
not change the approved version, release date, tag, published repository or
existing historical reference files. The
[Apache-2.0 transition](license-transition.md) applies to project software
in the reviewed candidate; preserve the legacy MIT and third-party notices
and verify their inclusion in the final distribution.

## Define the candidate by its files

The independently reviewed documentation baseline is the development-fork
merge [`e1decf7fe76f684e393173d1282add5916e312f7`](https://github.com/ueda1984/ED2/commit/e1decf7fe76f684e393173d1282add5916e312f7).
The upstream comparison baseline for this preparation is
[`2bf0ea851170b4ec25b445d73cce07828005b862`](https://github.com/QS-Cube/ED2/commit/2bf0ea851170b4ec25b445d73cce07828005b862).
These are historical immutable references, not assertions about either branch's
future head. The reviewed snapshot was integrated into official main as
[`055e4177ca88393e02d15d16a362016fae16110b`](https://github.com/QS-Cube/ED2/commit/055e4177ca88393e02d15d16a362016fae16110b)
on 8 December 2026. Use the actual official main as the parent of further
release preparation; see the [integration baseline](release-qualification.md#official-integration-baseline-8-december-2026). Record the actual candidate and reviewed upstream commits when
preparing integration:

```bash
python tests/docs_qa/candidate_inventory.py \
  --repo . --candidate-ref HEAD \
  --upstream-ref 2bf0ea851170b4ec25b445d73cce07828005b862 \
  --json-out /tmp/ed2-candidate-inventory.json
```

The inventory contains complete committed file hashes and the categorized
upstream diff. Its `working_tree_matches_candidate` field is false if local
edits or untracked files are present. Its `release_qualified` field remains
false even for a successfully collected inventory. This prevents a source
inventory from being mistaken for a successful build, a physics validation or
an actual release.

## Evidence that can be prepared now

| Deliverable | Concrete evidence to retain | What it establishes |
| --- | --- | --- |
| Native application recipes | Generated inputs, compiler/executable provenance, independent reference values, native outputs and comparison JSON | The documented small mixed-spin and source-response inputs execute and agree for the tested cases |
| Reproducible publication figures | Input JSON/CSV hashes, aggregation commands, vector figures and manifest | The figures are regenerated from the identified audited measurements with consistent units and captions |
| Built documentation | Strict MkDocs log and `check_site.py` JSON | Internal destinations, all 32 legacy theory anchors and required mathematical markup are present |
| Rendered documentation | `check_browser.py` JSON with Chromium/Playwright/MathJax versions | Actual formula rendering and mobile drawer navigation on the local built site |
| Source candidate | `candidate_inventory.py` JSON | Exact committed files and their difference from the reviewed upstream snapshot |

Run the documentation checks with the commands in
[`tests/docs_qa/README.md`](https://github.com/QS-Cube/ED2/tree/main/tests/docs_qa).
The pinned local MathJax mode gives repeatable browser evidence. It does not
establish live CDN availability or a successful versioned Read the Docs
deployment; those are separately observed publication checks.

## Preserve the distinction between completed evidence and pending results

The [recorded lex capacity results](../vp/lex-capacity-results.md) qualify
campaign `31700` for its stated basis/H-action scope. The final
[scaleup archive](../vp/lex-scaleup-results.md) separately establishes all
eight `31702` cases and the retained native residual, normalization and
Rayleigh checks for four eigensolves, including $L=52$. The completed archive
replaces the earlier progress-only information. The absence of saved large
eigenvectors, checkpoint/observable steps and independent performance repeats
remains explicit. A reported Ritz-energy change or a small residual alone
does not identify the lowest eigenvalue.

The historical 1000-site ex9 audit and the
[completed PRESTO job 31877](release-qualification.md#completed-presto-full-ex9-audit-8-december-2026)
qualify their recorded source snapshots, not a future tag. Job 31877 used
the exact fork commit `954e3e20cdf36a0737915d773a043842bf4d7e70`
with both correlation formats and independent dimension/observable checks.
A fresh final-candidate ex9 qualification needs both complete correlation
files. The dedicated
[`ex9-reproduction.yml`](https://github.com/QS-Cube/ED2/blob/main/.github/workflows/ex9-reproduction.yml)
workflow computes the full example with GNU 14, OpenMP 2 and BLAS 1 and
retains the immutable checkout, configured build, executable bytes, all
inputs, both correlation files and comparison receipt. Its final artifact
must be inspected before claiming success. It uses the existing wrapper,
which can also be run in a clean compute checkout:

```bash
sh tests/run_ex9_reproducibility.sh
```

Set the scheduler resources and OpenMP/BLAS settings as described in the
[full ex9 procedure](release-qualification.md#how-to-complete-the-1000-site-ex9-verification).
Do not run it inside a directory containing previous observable files.

## Freeze and check the distributable source

Once the source and metadata are final, qualify the exact commit and archive
using the existing checks. From a clean build checkout of that commit:

```bash
autoreconf -vfi
./configure FC=gfortran FCFLAGS='-O2 -fopenmp'
make -j2
make distcheck
make dist
python tests/check_release_metadata.py --release-tag v1.0.0
python tests/release_archive_preflight.py \
  --archive qs3-ed2-1.0.0.tar.gz \
  --expected-commit "$(git rev-parse HEAD)" \
  --release-tag v1.0.0 \
  --json-out /tmp/ed2-release-source-manifest.json
```

`make distcheck` tests an independently unpacked source distribution. The
preflight compares all declared authored files with the commit and separately
checks the generated Autotools files; it records the tested archive's SHA-256.
The metadata check verifies consistent values, not whether the planned date
is the actual publication date. Review that date before final qualification.
Retain and publish the byte-identical tested tarball rather than regenerating
an unverified copy after the final check.

The final candidate also needs its GNU 13/14, Intel ifx/LP64 oneMKL, independent
physics and documentation jobs recorded at that same commit. A green workflow
on an earlier commit or a successful documentation-only build cannot replace
those backend results. Changes made after qualification require the affected
checks on the new immutable candidate.

## Explicitly qualify the final frozen checkout

The regular pull-request and push workflows use path filters. A successful
metadata-only or documentation-only change can therefore leave some native
checks untriggered. In particular, the full ex9 workflow is not triggered
by a change to `CITATION.cff` alone. A green PR is not a complete final
qualification, and a PR merge checkout can have a different commit from
the final integration checkout.

After the license scope and publication date are resolved, freeze the
candidate in a dedicated branch without publishing a version tag. Record
the branch's full commit and tree IDs. Keep that branch unchanged while
the final checks are run. The workflows available on the candidate include:

| Workflow file under `.github/workflows/` | Evidence to review |
| --- | --- |
| `main-generic-csr.yml` | GNU 13/14 native physics, ABI and application regression |
| `main-csr-direct.yml` | Direct CSR exactness and capacity-related regression |
| `main-csr-release.yml` | Optional padded-cache release and coefficient-cache equivalence |
| `certified-lex-basis.yml` | Certified lex basis, capacity and native physical checks |
| `intel-oneapi-ifx-mkl.yml` | Intel ifx, LP64 oneMKL and native physics checks |
| `ed2-docs-qa.yml` | Strict site, browser and retained-data/figure checks |
| `release-readiness.yml` | Citation, archived ex9 fixture and standalone source archive |
| `ex9-reproduction.yml` | Fresh complete native ex9, both correlation formats and source/build receipt |

All eight support manual dispatch. Use the Actions interface (or the
equivalent GitHub CLI commands) to run any missing workflow against the
**frozen candidate branch**, not an unspecified default branch. For example,
after setting `candidate_ref` to the reviewed existing branch and `repo`
to the authorized repository:

```bash
git fetch origin "$candidate_ref"
candidate_sha=$(git rev-parse FETCH_HEAD)
candidate_tree=$(git rev-parse 'FETCH_HEAD^{tree}')
printf '%s %s\n' "$candidate_sha" "$candidate_tree"

gh workflow run ex9-reproduction.yml --repo "$repo" --ref "$candidate_ref"
```

Do not create `v1.0.0` merely to activate a tag-triggered workflow.
Run the explicit tag-version metadata and archive checks in the preceding
section before publication. The normal branch workflow may use the less
strict candidate metadata mode.

For each required workflow, retain the run ID, attempt, checkout SHA/tree,
job conclusions, relevant logs and artifact digests. Verify the actual
checkout against the recorded candidate, and reject missing, cancelled or
failed jobs. Inspect the complete ex9 artifact and its native receipt,
rather than relying on the workflow conclusion alone. Verify that the
source archive's recorded commit and file manifest match the candidate.
A workflow from an older SHA, an omitted workflow, or an unmatched archive
does not qualify the final candidate. If the candidate changes, re-evaluate
the evidence against the new immutable checkout before publication. If an
identical qualified tree later receives a different integration commit,
record that distinction and run the final commit-bound checks again.

The read-only candidate CI receipt collector and offline audit
checks the eight explicit workflow IDs, their 15 required jobs and 15
artifacts, first checkout SHAs and upload identities. It rehashes original
ZIPs and checks the source-distribution and ex9 internal receipts against
the locally available candidate Git tree. The tool requires a fresh
successful first manual-dispatch attempt for each workflow and never
declares a release qualified. Preserve and inspect the complete evidence;
rights and publication approval remain separate. See also the
[collector instructions in the source tree](https://github.com/QS-Cube/ED2/blob/main/tests/docs_qa/README.md#frozen-candidate-ci-receipt-collection-and-offline-readback).

This procedure adds no new performance measurement and does not require
publishing a provisional tag.

## Preserve historical reference ancestry during integration

Native cross-build validation uses immutable historical Git objects, not
merely the current file tree. At the development snapshot
`c9a3dc2d76cdd229ff6ab5b0b1e1ed8ddf7fa56e`, all seven reference commits
below were verified to be ancestors of that snapshot (the comparison merge
base was the reference itself and the number of commits behind was zero).

| Reference commit | Validation scope |
| --- | --- |
| `2e2fad6d45b8d8dc6be72981d9f7abb526192112` | Pre-hot-path CSR source |
| `3ab1e0cb9cc68cfeb91fcebcc6d10420c3236ab2` | Pre-row-refactor native source |
| `8a5ebf26f40658ea7e6656d57b26e450c2bed336` | Frozen basis V3 |
| `d5c8518d8d5347332e16c0d135902507dab6423f` | Frozen basis V4 |
| `924f181677146b1f533a86a2c45b64cd14e9eb10` | Frozen capacity main |
| `d5e4b5f55725987424dba0a311e8138bbb8ee523` | Frozen lex-capacity main |
| `c1ba7585b8479be6b0698cc1f55f3f8d7d473d11` | Frozen scaleup reproduction |

The Direct CSR workflow obtains its two reference worktrees from the
candidate's own full Git history, verifies the reference commit and tree
IDs and records a checkout receipt. It does not clone a development fork.
Preserve this ancestry through an authorized merge or fast-forward of the
reviewed history; a squash or rewritten-history integration can lose the
required commit objects even with identical final files. Do not substitute
an unreviewed reference to obtain a successful check. Recheck the actual
integration candidate and the other historical-worktree workflows before
qualifying the official repository. A standalone source archive supports
ordinary builds and the included native tests; it is not a Git history
archive and cannot by itself supply these historical cross-build objects.

## Integration and publication remain separate actions

The development fork can hold proposed changes and exact evidence, but the
canonical release source is `QS-Cube/ED2`. The reviewed snapshot has already
been integrated in PR #10; subsequent changes still require their own review.
Choosing the actual publication date, publishing a Git tag or
GitHub Release, and activating versioned documentation are separate actions
under the appropriate repository authority. Record their observed outcomes
after completion. Add an archival DOI only after it has actually been issued.
