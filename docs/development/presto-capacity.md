# Cubic PRESTO capacity preflight

The integer model permits large raw spaces without promoting the LP64 solver
arguments. The next question is whether the **reduced basis, Hamiltonian cache
and solver vectors** fit the intended run. The standalone
[`tests/large_capacity/preflight.py`](https://github.com/QS-Cube/ED2/blob/main/tests/large_capacity/preflight.py)
tool answers the counting and array-payload parts with exact Python integer
arithmetic. It does not run ED2 or measure PRESTO performance.

The model covered here is a periodic simple-cubic lattice of `L**3` spin-half
sites, isotropic nearest-neighbour Heisenberg exchange `J=1`, no transverse
field, and a fixed number `m` of spin flips. Both sectors are at Gamma with
trivial character: translations alone, or translations together with the full
48-element octahedral point group, including inversion. Other momenta,
irreducible representations, geometries and Hamiltonians require their own
counts and record bounds.

## Reproduce the preflight

From the repository root, with Python 3.8 or newer and no additional packages:

```bash
# Fast, explicit small-space correctness oracles only.
python3 tests/large_capacity/preflight.py --self-test --output self-test.json

# All five candidate cases below; four simultaneously resident vectors.
python3 tests/large_capacity/preflight.py --output capacity.json

# Select one candidate and account for more solver vectors.
python3 tests/large_capacity/preflight.py --case 12:4 --vectors 24 \
  --output capacity-12-4.json

# Explicit MNTE=24 is a proved row capacity for this four-flip model.
python3 tests/large_capacity/preflight.py --case 12:4 --mnte 24 \
  --output capacity-12-4-mnte24.json
```

`--case L:M` can be repeated. `--self-test --case L:M` combines the independent
small checks and selected case. `--out` is an alias for `--output`. Output
contains the exact Burnside sums and group orders, integer-capacity booleans,
retained-record bounds and byte counts. A positive capacity boolean does not
certify that ED2 has enough memory or that every counting-table/group/chunk
limit is satisfied. The reported checks distinguish:

- raw dimension within int64;
- the maximum coefficient required by the native fixed-sector counting table
  within int64;
- reduced vector indices within int32;
- the row-pointer array's `D+1` extent within int32 as an auxiliary diagnostic;
  the capacity-enabled native source computes this extent with int64, so
  a false flag alone does not reject an otherwise supported reduced dimension;
- terminal record offsets within int64;
- upper cache payload, and upper cache-plus-staging payload, within the
  int64 byte-accounting range.

For spin-half fixed sectors, the native counting table computes every
population column through `NODmax=m`, including columns below `NODmin=m`.
Its largest required coefficient is `C(N,min(m,floor(N/2)))`. The tool
reports this coefficient and its capacity flag. A raw dimension that fits
int64 can still require an overflowing table: `L=5, m=124` has only 125
raw states, but its native intermediate central binomial coefficient
exceeds int64. The mathematical oracle uses complement duality for speed;
this does not imply that the current native builder uses that optimization.

The default vector count is an explicit accounting parameter, **not a claim
that every solver uses four vectors**. Read the selected solver's allocations
and set the count accordingly. Thick-restart Lanczos can keep many more
vectors (`psi(dim,NOM+1)` and `Qk(dim,NOK)`, among other arrays), and dense
diagonalization requires a dense matrix outside this estimate.

## Exact dimensions

An executed independent calculation gives:

| L | Sites | Spin flips | Raw dimension | Translation Gamma | Full Oh, trivial Gamma |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 64 | 7 | 621,216,192 | 9,706,503 | 220,804 |
| 8 | 512 | 4 | 2,829,877,120 | 5,527,564 | 125,820 |
| 10 | 1,000 | 4 | 41,417,124,750 | 41,417,998 | 901,044 |
| 12 | 1,728 | 4 | 370,215,608,400 | 214,246,668 | 4,572,618 |
| 16 | 4,096 | 3 | 11,444,858,880 | 2,794,155 | 63,157 |

All these raw dimensions and required counting-table entries fit int64;
their reduced dimensions and `D+1` row-pointer extents fit int32. Their
int64 CSR offsets and cache byte-accounting upper bounds also fit.
The `L=16, m=3` full-Oh count also agrees with the existing native large-rank
basis fixture. Its value is much smaller than the `L=12, m=4` full-Oh case:
site count alone is not a useful measure of the workload.

### Counting method and independent checks

Each site operation has the affine form `g(x) = R*x + t (mod L)`, where `R`
is a signed coordinate permutation. A spin configuration fixed by `g` must
be constant on every site-permutation cycle. If `a_k(g)` is the number of
site cycles of length `k`, the number of fixed `m`-spin-flip configurations
is the coefficient of `z**m` in

\[
\prod_{k=1}^{m}(1+z^k)^{a_k(g)}.
\]

The trivial-sector dimension is the average of this coefficient over the
chosen group. Only site cycles with length at most `m` matter. The tool
finds their multiplicities using

\[
F_k(g)=\#\{x:g^k(x)=x\}=\sum_{d\mid k}d\,a_d(g).
\]

For a signed coordinate cycle, the fixed-point equation reduces to
`(1-sign_product)*x = linear_form(t) (mod L)`. The number of solutions is
`gcd(1-sign_product,L)` when that gcd divides the right-hand side, and zero
otherwise. This explicitly handles even `L`; it does not divide by two in
modular arithmetic. Processing `48*L**3` affine operations with small
integer congruences avoids enumerating the enormous many-body space.

The self-test compares these modular calculations against **explicit site
permutations for every affine operation at L=2 and L=3: 1,680 comparisons**.
It also finds complete many-body orbits by a separate generator-based
search for 24 small cases: `L=2, m=0..4`, `L=3, m=0..3`, and `L=4, m=0..2`,
with both symmetry choices. The small-orbit search uses actual subsets;
it does not reuse the Burnside counting result. The `L=2` permutation
checks are valid even though the signed point-group action is not faithful
there; the six-distinct-neighbour cache bounds below require `L >= 3`.

## Retained records and the reason for 64-bit offsets

ED2's optional CSR cache keeps the original row records in order. It
includes the diagonal record, explicit zeros and repeated target indices;
it does not combine records with the same target. Consequently these
counts refer to **retained records**, not the number of distinct nonzero
matrix elements after algebraic simplification.

For this particular spin-half `J=1` model, each unlike-spin nearest-neighbour
bond creates one retained hopping record. In the trivial Gamma sector the
destination is retained and has a nonzero normalization factor, including
when several hops map to the same reduced target. If `S` is the set of
flipped sites, the number of hopping records is its edge boundary,

\[
|\partial S|=6m-2e(S),
\]

where `e(S)` counts bonds entirely inside `S`. For even `L` the cubic graph
is bipartite, so `e(S) <= floor(m**2/4)`. For four flips this gives at least
16 and at most 24 hops per row, hence **17 to 25 retained records** after
including the diagonal. For other populations the tool also applies the
degree bound, and uses the smaller of the flipped set and its complement.
The odd-`L` fallback uses the general simple-graph bound instead of the
bipartite bound. These bounds can be non-sharp.

For `L=12, m=4`, translation-only reduction therefore requires between
**3,642,193,356 and 5,356,166,700 records**. The lower bound already exceeds
the old signed-int32 terminal row-pointer capacity. The vector dimension
214,246,668 itself remains within int32. This is the case for separate
int64 CSR offsets while retaining int32 target columns and ordinary LP64
BLAS/LAPACK calls.

For the same physical system with full Oh reduction, the bound is
77,734,506 to 114,315,450 records. This is a substantially smaller memory
problem. Neither bound is an actual cache build or a timing result.

## Array payload estimates

With int64 CSR row pointers, int32 targets and complex128 coefficients,
the cache payload is

\[
8(D+1)+20E\quad\text{bytes},
\]

where `D` is the reduced dimension and `E` the retained-record count.
Representative ranks plus norms add `16D` bytes. Each simultaneously
resident complex128 vector adds another `16D` bytes.

The table below includes the cache upper bound, rank/norm arrays, **four
complex vectors** and the direct builder's maximum staging batch. All
values use GiB = 2^30 bytes. This subtotal excludes other live arrays,
runtime and allocator overhead, thread stacks, BLAS buffers, counting and
group preparation, and file buffers. It is **not whole-process RSS**.

| L, flips | Sector | CSR payload range, GiB | Accounted subtotal upper bound, GiB |
| --- | --- | ---: | ---: |
| 4, 7 | Translation | 3.51–7.85 | 8.57 |
| 4, 7 | Full Oh | 0.080–0.178 | 0.195 |
| 8, 4 | Translation | 1.79–2.62 | 3.03 |
| 8, 4 | Full Oh | 0.041–0.060 | 0.073 |
| 10, 4 | Translation | 13.42–19.60 | 22.69 |
| 10, 4 | Full Oh | 0.292–0.426 | 0.501 |
| 12, 4 | Translation | 69.44–101.36 | 117.34 |
| 12, 4 | Full Oh | 1.48–2.16 | 2.52 |
| 16, 3 | Translation | 0.80–1.01 | 1.25 |
| 16, 3 | Full Oh | 0.018–0.023 | 0.057 |

The default estimates correspond to direct construction with
`ED2_CSR_COMPLEX_CACHE=1`, `ED2_CSR_RELEASE_PADDED_CACHE=1`,
`ED2_CSR_DIRECT_BUILD=1`, `ED2_CACHE_COEFF_BOUND=1`, full caching, and no
explicit `MNTE`. The coefficient-only width is `6N+1` for this model:
it counts two possible flip-flop terms for every one of the `3N` bonds,
even though at most `6m` hops can be active in a fixed-population row.
The default staging bound is therefore `20*(6N+1)*min(64,D)` bytes.
The preflight tool reports the 64-row default; when direct mode explicitly
sets `ED2_CSR_DIRECT_BATCH_ROWS=B`, replace `min(64,D)` with `min(B,D)`
in the staging estimate and adjust the subtotal accordingly. A safe explicit
`MNTE=6m` (or `6*min(m,N-m)`) reduces that staging width for this model;
the CLI refuses a smaller value. That setting is model-specific and must
not be reused for arbitrary spin magnitudes or interactions.

The historical full padded cache would reserve `20*(6N+1)*D` bytes before
CSR packing when coefficient bounding is enabled. For large candidates,
use the direct path if full CSR caching is intended. Enabling release
after packing alone does not avoid simultaneous padded and CSR storage
during construction.

## Measurement progression on PRESTO

For a first run, the `L=8, m=4` pair provides an integer64 raw-rank case
with moderate cache payloads. `L=10, m=4` translation-only is a larger
candidate after the setup and memory traces are verified. `L=12, m=4`
full Oh increases the reduced workload to 4.57 million while keeping the
accounted array subtotal moderate. The translation-only counterpart
should follow only after checking available memory and the actual solver
vector count; its 117.34 GiB subtotal with four vectors leaves out
substantial possible allocations.

Measure basis preparation, cache construction and repeated H*x separately.
Record actual OpenMP team size, binding, BLAS thread count, node topology,
compiler flags, maximum RSS, iteration counts and residuals. Increase the
number of repeated H*x operations if individual timings are too short.
Do not infer useful 96-thread scaling from a site count or this payload
table. No PRESTO runtime, peak RSS or thread-scaling result is established
by this preflight.
