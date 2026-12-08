# License transition review

**Candidate license: Apache-2.0 for ED2 project software.** The authorized
transition applies to the project software in this checkout. The
[Apache license](https://github.com/QS-Cube/ED2/blob/main/LICENSE),
[historical MIT license](https://github.com/QS-Cube/ED2/blob/main/LICENSE-MIT)
and [distribution notices](https://github.com/QS-Cube/ED2/blob/main/NOTICE)
state the scope and exceptions. Earlier lawful MIT copies retain their terms;
third-party and separately retained historical materials are not relicensed.
The release date, final qualification, and publication remain separate.

The sections below preserve the pre-transition historical review and its
then-pending decision gates for provenance. They describe the earlier MIT
baselines, not the current candidate license. The archived inventories and
measurement receipts have not been rewritten.

## Why consider Apache-2.0?

The proposal retains permissive redistribution and commercial use while
making the patent grant and its termination conditions explicit. Section 3
of the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0.html)
covers only patent claims that a contributor can license and that are
necessarily infringed by the relevant contribution alone or in combination
with the work to which it was submitted. It is not a freedom-to-operate
opinion or a blanket license to third-party patents. Section 4 governs
redistribution, preservation of notices and marking modified files. Section 5
addresses intentionally submitted contributions. It does not require
publication of all downstream modifications, academic citation or contributions
back to ED2. It does not establish restrictions on AI training.

## Scope and authority to review

The [MIT terms](https://opensource.org/license/mit) permit sublicensing and
redistribution while requiring the copyright and permission notices to be
retained. A new distribution of a derivative under Apache-2.0 with retained
MIT material is distinct from obtaining a direct Apache-2.0 grant for all
historical project contributions, including any applicable patent grant.
Do not infer the latter from the former. Existing lawful MIT copies remain
available on their existing terms. Do not alter historical tags, archived
source or benchmark receipts.

The current notice is `Copyright (c) 2023 QS-Cube`. Commit authorship, a
maintainer role and the names in `CITATION.cff` do not establish copyright
ownership or patent-licensing authority. Review the original code, later
contributions, institutional rights, relevant funding/collaboration terms,
and authorized patent grants. Record approvals against the specific scope
and revision. Where direct relicensing authority is not established, keep
that material under its valid existing terms, or obtain permission or
replace it following review. Do not claim a uniform Apache grant in that case.

## Inventory and distribution boundaries

Begin with the complete tracked tree and the exact checked Autotools
source distribution. Treat the following separately:

| Material | Review action |
| --- | --- |
| Original ED2 and later numerical contributions | Establish provenance and rights; preserve applicable MIT and other notices |
| Tests, examples, scripts and authored documentation | Confirm their owners and intended scope; do not assume identical rights across categories |
| Autoconf/Automake output and helper files | Preserve their embedded notices and applicable distribution exceptions; do not blanket-relabel them |
| Historical manuals, figures, data and reference outputs | Establish rights separately; retain immutable original evidence |
| External dependencies and optional linked libraries | Record the actual components and terms for each distributed build; do not relicense them as ED2 |

The checked distribution of fork main `7e7e2a7f2c96eedaf922b97eea775adc0bd7b577`
contains 405 declared source inputs and 20 generated build inputs (425 total).
The term "source inputs" in the archive manifest is a build classification,
not a legal ownership finding. The generated files include FSF notices,
GPL-2.0-or-later helper notices with a distribution exception, and the X
Consortium notice in `install-sh`. The source archive excludes some tracked
historical files, so a distribution scan alone cannot qualify the Git tree.
Use the generated-file notices themselves, not the project's top-level
license, to assess those terms.

## Pinned file and archive scope inventory (8 December 2026)

The [machine-readable review inventory](license-inventory-a5854d8.csv) records
the complete Git tree of fork commit
[`a5854d8c4daeb85d4b45e09cd1fc35f0532c4715`](https://github.com/ueda1984/ED2/commit/a5854d8c4daeb85d4b45e09cd1fc35f0532c4715)
(tree `ae827e6e4f8a77fbb697eb811b06b3b0cdba46b0`) and the regular-file manifest printed by the
successful [PR 79 distribution job](https://github.com/ueda1984/ED2/actions/runs/47977370599/job/147177975329).
The job used PR merge checkout `a1fa450a1eafe274b27b3a0cc871eca148cc9640`,
which has the identical Git tree, not the same commit. The logged source
archive SHA-256 is `b17ad5e7e6f13d302b3bb3cb6a86359cabedb796baef876dd44d48f8f42031f2`.
The inventory joins the complete, non-truncated Git tree response to the
CI manifest, checks the declared source membership against the preflight
selection rules, and records Git blob IDs and reported archive SHA-256
values. It is a scope inventory from the tree and the successful CI log;
the tarball bytes have not been independently downloaded/rehashed for
this review. It is not a rights clearance, SPDX assignment or new release.

| Scope | Regular files |
| --- | ---: |
| Tracked Git files | 499 |
| Declared source inputs in checked distribution | 406 |
| Generated build inputs in checked distribution | 20 |
| Total checked Autotools distribution | 426 |
| Generated archive paths also tracked (historical versions) | 10 |
| Generated archive paths not tracked | 10 |
| Tracked paths absent from checked distribution | 83 |
| Union of tracked and distributed paths | 509 |

Every row has a review class (a routing label, **not a license conclusion**).
For an archive path which is also a tracked generated file, its Git blob and
archive SHA-256 describe different byte sources: the committed historical
file and the toolchain-generated distribution file, respectively. Empty
Git fields identify generated archive-only paths; an empty archive hash
means the path was absent from the checked source distribution.

### Findings to resolve before approving a license change

- The tracked tree includes all ten numerical Fortran modules. A limited
  review of their first 40 lines found no copyright, license or SPDX notice;
  this is not a full-text notice search or evidence of ownership. Review
  their history and the applicable institutional and contributor rights.
- The tracked `compile`, `depcomp` and `missing` headers contain FSF GPL
  notices with a special distribution exception; `install-sh` has the
  X Consortium permission notice. The tracked `aclocal.m4`, `configure`
  and inspected `Makefile.in` headers have FSF permission notices.
  Preserve each applicable notice and check the regenerated versions
  separately. Do not assign the ED2 license to these files by default.
- The Git tree includes nine historical `script_*/a.out` executables,
  `script_cubic_sp_HB/functions.mod`, configured build outputs, a Mathematica
  notebook, the historical Japanese PDF manual and the `exercises/` data.
  Those paths are absent from the checked Autotools distribution. A GitHub
  generated source snapshot may include these tracked paths; it must not be
  described as the same checked distribution. Decide separately whether to
  retain or remove old tracked build artifacts in a reviewed future change;
  this inventory removes nothing.
- The checked distribution contains historical reference outputs, figures,
  benchmark tables, test fixtures and authored documentation. Review
  their origins and rights separately from the numerical code. Document
  dependency and build-specific redistribution terms if shipping binaries.
- The root MIT notice and CFF license remain unchanged. A maintainer,
  contributor name or file hash does not establish a direct Apache patent
  or copyright grant. Record the rights-holder decisions privately where
  needed; do not place personal or confidential approvals in the public
  inventory.

The counts describe only the pinned baseline, not the tree containing this
inventory or a future final candidate. Repeat the file and distribution
comparison after any approved license or packaging change.

## Independent source-archive and numerical provenance review (8 December 2026)

The earlier inventory remains immutable. The more recent reviewed MIT
baseline is fork main
[`3d853fc8b352cc4200783a1e8a8dda3bec335c57`](https://github.com/ueda1984/ED2/commit/3d853fc8b352cc4200783a1e8a8dda3bec335c57).
PR #85's distribution job
[47992501785 / 147227856447](https://github.com/ueda1984/ED2/actions/runs/47992501785/job/147227856447)
used checkout `670e0df2e22c1157556b8ec64ab0263a2eb36bb6`.
Both commit objects identify tree `6e7fd4ed04f7d7de17531399e3177ff739811280`.
The commits are distinct. Neither is a published release.

Artifact 16136803849 was downloaded. Its ZIP CRCs, embedded tarball,
and distribution manifest were checked offline using Python's standard
library. Every declared input and generated file was rehashed, the
regular-file path sets matched exactly, and all 25 executable paths
matched the recorded manifest. There were 428 regular members and 46
directory members, with no other member types.

| Receipt | SHA-256 |
| --- | --- |
| Original Actions ZIP (`ED2-pr85-source-distribution.zip`) | `d3c440bf234279d9baa70a424ce2c9ed74c47ea284f4e882292cb3f77c6467ac` |
| Embedded `qs3-ed2-1.0.0.tar.gz` | `c309c4f5e46e734bbcdbbc2e23a690deb7831d1a550aca49b5d94b2f2eb64939` |
| Embedded `gnu-release-source-manifest.json` | `f83294c6a76054dc6e0b6aedd04d527b1fc0ba6f9d79ccad21aee4e5ac312b2a` |
| Canonical declared-source path/mode/blob list | `d666b416d7d9009c41001057e77b9167952549061a3cd2e522904a601c7984d8` |

The first digest matches the GitHub API's artifact digest. The last
digest was computed independently from two sources: (1) the nontruncated
Git tree of the reviewed baseline, selecting the 406 declared inputs in
the earlier inventory plus the two newly distributed inputs (the
inventory itself and `tests/audit_pointgroup_spectra.py`); (2) the
actual archive bytes and executable bits of the 408 paths in the new
manifest. Each sorted ASCII row is path, TAB, Git mode (100644 or
100755), TAB, Git blob ID, LF. The archive's blob IDs were computed
using Git's SHA-1 object framing: ASCII "blob ", decimal byte length,
NUL, then the exact file bytes. The 408 rows (34,883 bytes) match by
SHA-256. The generated build files are intentionally excluded from
this Git blob comparison and were verified against the generated
SHA-256 manifest instead.

| Scope at the reviewed baseline | Regular files |
| --- | ---: |
| Tracked Git files | 501 |
| Declared source inputs | 408 |
| Generated build inputs | 20 |
| Checked distribution | 428 |
| Generated paths also tracked | 10 |
| Tracked files outside the distribution | 83 |
| Union of tracked and distributed paths | 511 |

The downloaded tarball and its manifest are evidence of the prior
development build, not a new native execution, a license grant, or the
eventual distribution. Preserve them without regenerating or relabeling
them. The root `LICENSE` and `CITATION.cff` Git blobs are still
`a9daf81583335f6285e69fd8bf59bdefcc0855ea` and
`03873e6b7ce480695e1ef56c98bbd87dd61f2f3e`; both were also rehashed
from the archive. The citation metadata has no release date.

### Upstream comparison and notice review

The official upstream main observed during this review was
`2bf0ea851170b4ec25b445d73cce07828005b862`. The fork was 95 commits
ahead and zero behind. Comparing the two complete Git trees by path
and blob ID gives:

| Comparison with pinned upstream | Files |
| --- | ---: |
| Upstream tracked files | 350 |
| Same path and blob | 296 |
| Same path, changed blob | 54 |
| Added paths | 151 |
| Removed paths | 0 |

Eight of the ten current numerical modules have an upstream path;
`ed2_kinds.f90` and `lex_symmetry.f90` are new paths relative to
this upstream snapshot. All eight existing numerical module blobs
have changed. This comparison is not a determination of which
individual lines are original, derived, or owned by any particular
party.

A full-text search of all ten archived numerical Fortran modules
(7,206 lines), whose Git blob IDs match the reviewed baseline, found
no copyright, license/licence, SPDX, "(c) 20xx", or "all rights
reserved" markers. A separate case-insensitive screening of all 407
UTF-8 declared inputs (one PNG excluded) for copyright, SPDX license
identifier, all rights reserved, licensed under, permission granted,
copied/adapted/derived from found six paths: the root license, the
transition review, the little-group audit's explicit adaptation from
historical PR #2, and three files mentioning derivation of data or
diagnostics. This is a keyword screen, not a comprehensive
third-party-origin or legal review; lack of a notice is not permission.

The generated helpers `compile`, `depcomp`, `missing`, and
`test-driver` contain FSF GPL-2-or-later terms with a specific
Autoconf-distribution exception in their actual archived headers.
`install-sh` contains the X Consortium permission notice.
`aclocal.m4`, `configure`, and all twelve `Makefile.in` files
carry FSF permission notices; `config.h.in` is generated and no
separate notice was found in the inspected header. Retain their
actual terms and exceptions. The 83 tracked-only paths, external
dependencies, images, historical materials, and optional binary
redistributions need separate scope review; this screening of the
Autotools distribution does not clear them.

### Numerical history: routes for authorization, not ownership findings

The exact-path GitHub commit-history queries at the reviewed fork
SHA returned fewer than 100 entries for every numerical module.
The table records the returned entries attributed to the public
linked accounts `QS-Cube` and `ueda1984`, and to the unlinked Git
author string `h_ueda`. The counts are path-specific and may count
the same commit in several rows. Git path history can simplify merges
or omit earlier renamed paths; these are not exhaustive contributor
or line-authorship counts. An account, author string, or apparent
association does not establish identity or legal authority.

| Numerical file in source/ | Upstream path | QS-Cube | ueda1984 | Unlinked author string | Total returned |
| --- | --- | ---: | ---: | ---: | ---: |
| blas_lapack_interfaces.f90 | Yes | 0 | 3 | 0 | 3 |
| ed2_kinds.f90 | No | 0 | 3 | 0 | 3 |
| eigen_solver.f90 | Yes | 1 | 5 | 0 | 6 |
| get_expectation_values.f90 | Yes | 1 | 2 | 2 | 5 |
| ham2vec.f90 | Yes | 1 | 12 | 4 | 17 |
| input_param.f90 | Yes | 2 | 8 | 4 | 14 |
| lanczos.f90 | Yes | 1 | 5 | 0 | 6 |
| lex_symmetry.f90 | No | 0 | 3 | 0 | 3 |
| main.f90 | Yes | 2 | 4 | 4 | 10 |
| state_lists.f90 | Yes | 2 | 7 | 3 | 12 |

The root license's exact-path history query returned the initial
commit `a40dfe1b38914db98e14952fdcb29fcf66238666` (26 July 2023,
linked account QS-Cube). This is evidence for retaining that notice,
not an identification of the legal owner or a finding that all
historical work is cleared. In particular, the upstream presence
of `blas_lapack_interfaces.f90` is not negated by the simplified
path-history result.

### Approval decision record (pending)

Resolve the following questions with authorized parties; keep private
permissions and institutional documents out of the public repository.
The review has received no new approval and imposes no new terms.

| Decision | Evidence to obtain before implementation |
| --- | --- |
| Original QS-Cube material | Authorized decision on legacy code and documentation scope; retention of the 2023 MIT notice |
| Subsequent numerical contributions | Confirm applicable rights and any authority to grant Apache-2.0 copyright and patent licenses; do not infer from Git attribution |
| Tests, scripts, documentation and data | Review authorship and any separate terms, including imported or adapted fixtures, reference outputs and figures |
| Institution / collaboration / funding | Confirm employer, joint-project, contractual or patent-licensing constraints with the responsible offices as applicable |
| Distribution boundary | Identify source, generated helpers, tracked-only historical material, dependency and optional binary terms; keep distinct notices |
| Final license representation | Choose direct Apache-2.0 licensing for cleared material, a clearly scoped derivative/mixed-license distribution with preserved MIT terms, or retain MIT pending resolution |

The text of the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0.html)
(sections 2–5) and the existing MIT grant govern the relevant terms.
The [ASF application guidance](https://www.apache.org/legal/apply-license)
is useful for layout and attribution practice; ASF-specific requirements
for ASF projects are not automatically ED2 requirements. Do not
describe a blanket Apache patent grant over unapproved historical
contributions. The implementation PR, if approved, must carry the
approved exact scope, unchanged applicable historical notices and
third-party terms, any required modified-file notices, consistent CFF
and documentation, and a tested source archive. If approval is
pending, continue development and prequalification under MIT.

## Proposed contribution practice

For new contributions, a proposed policy is to ask contributors to confirm
that they are authorized to submit their work under the applicable license,
identify material taken from other sources with its license and origin, and
preserve notices. Employer or institutional permission may be needed.
Consider the unmodified [Developer Certificate of Origin 1.1](https://developercertificate.org/)
and signed-off commits for future changes. A sign-off is not an assignment
of copyright, retrospective consent or proof of institutional patent rights.
Any adoption of DCO, contribution agreement or automated enforcement needs
separate review. No new contributor terms are imposed by this proposal.

## Transition gates

1. Freeze the reviewed MIT baseline and inventory source, generated files,
   documentation, historical material and dependencies. Retain old license
   texts and notices byte-for-byte where applicable.
2. Resolve the scope and approvals with the relevant rights holders and
   institutions. Choose a direct Apache-2.0 project-code grant or a clearly
   documented mixed-license derivative distribution, as authorized. If the
   scope is unresolved, retain MIT and do not publish a new license claim.
3. In a separate approved implementation PR, use the unmodified Apache 2.0
   text, preserve required legacy/third-party notices, add an accurate
   `NOTICE` if appropriate, and record SPDX expressions only after reviewing
   file-level applicability. Do not invent copyright holders or blindly
   insert SPDX headers. Confirm treatment of third-party build helpers.
4. Update `CITATION.cff`, README, site, release notes, contribution guidance,
   and distribution manifests consistently with the actual reviewed scope.
   Ensure source and binary packages carry the required license/notice files.
   Check the journal software archive and separate data/manuscript rights.
5. Verify the exact approved source with the
   [release qualification gates](release-qualification.md), including native
   tests, full ex9, documentation and unpacked source archive. Validate
   notice retention and license metadata in the actual archive. Record
   the final SHA and checksums; publish only after authorization.

This review is a technical plan, not a legal opinion, a rights clearance or
an affiliation with the Apache Software Foundation.
