# Upstream source study: HypExp 2 and HPL 2

## Acquired references, not runtime dependencies

On 12 November 2026, the official University of Zurich distribution archives were
downloaded into local `reference/upstream/` and extracted with path/link checks.
The acquisition step did not run an installer or execute the source. Subsequent
opt-in regression tests execute the pinned packages in a licensed Wolfram
kernel. Extracted files are read-only and excluded from Git and the Python distribution.
The exact URLs, byte counts and SHA-256 hashes of every downloaded source file
are in [the source manifest](upstream-source-manifest.json).

| Reference | Version marker in archive | Archive SHA-256 |
|---|---|---|
| [HypExp 2.0](https://www.physik.uzh.ch/data/HypExp/HypExp-2.0.tar.gz) | 19-APR-2011 | `d6275525a37d393c7706210d875364d06962f84e1715b570f07c56ed3cf9a60f` |
| [HPL 2.0](https://www.physik.uzh.ch/data/HPL/HPL-2.0.tar.gz) | 03-NOV-2011 | `ca965edb320c735f31433daf11b099ef11d2fbd1a8108b11293d18a6674136ee` |

The HypExp archive bundles an older HPL revision dated 28-SEP-2010. It is **not**
byte-identical to the separately downloaded HPL revision. Keep this distinction
in any future reference comparison.

## Licence and attribution

The [HypExp repository record](https://elsevier.digitalcommonsdata.com/datasets/cphpktd5cn/1)
and [HPL 2 repository record](https://elsevier.digitalcommonsdata.com/datasets/hntx3r95cx/1)
identify the CPC licence. The [official licence](https://www.elsevier.com/about/policies-and-standards/open-access-licenses/elsevier-user/cpc)
permits academic/non-profit use within the specified research-group scope,
requires the relevant CPC publication to be cited, and requires author permission
for third-party redistribution of original or modified program code. It is not
an MIT/BSD-style permission to redistribute a port. A file called `HPLnolicense`
in the archives is an installation placeholder, **not** a public-domain grant.

Accordingly, this project keeps the acquired source local for study, does not
copy upstream tables into the wheel, and uses independently written Python
implementations of documented mathematical identities. Before distributing a
literal translation or derivative of upstream code, obtain the authors' written
permission and settle the applicable licence. Academic purpose alone does not
remove the redistribution restriction. This is a provenance safeguard, not a
legal opinion.

## Concrete source map for translation work

The following line numbers refer to the pinned archives in the manifest; they
are an inspection map, not a claim that these routines have already been ported.

| Component | Source location | Python translation target |
|---|---|---|
| Parameter classification | `HypExp.m`, lines 1879–1942 | Exact affine parameter parsing, integer/half-integer classification, reject unsupported classes explicitly. |
| Gamma/Pochhammer expansion | `HypExp.m`, `GammaExpand` near line 300 | Rational truncated coefficient algebra, exact gamma prefactors, and pole-aware order planning. |
| Integer-parameter nested-sum engine | `HypExp.m`, `ZPart` near 1708 and `MyHypExpansion2` 1721–1806 | Expand coefficient ratios into finite nested sums; reduce shifted denominators; map sums to HPLs with exact coefficients. |
| Half-integer reduction | `HypExp.m`, `HaHypExpAlg` 1567–1588 and `HaHypExp` 1626 onward | Reduce parameter offsets using derivative/integral operators and explicitly supported base families; track transformed arguments/branches. |
| Half-integer family dispatch | `HypExp.m`, `JrsKnown` line 1623 | Explicit supported-family registry rather than an unrestricted claim about every half-integer pFq. |
| Unit-argument path | `HypExp.m`, 2004–2023 and `HypExpAtOne` near 2418 | Separate endpoint treatment; do not substitute z=1 into a generic expansion without convergence checks. |
| HPL index notation | `HPL.m`, 163–250 | Lossless compressed/expanded index conversion with explicit `0, 1, -1` alphabet and trailing-zero handling. |
| HPL product algebra | `HPL.m`, 394–432 | Shuffle recursion with multiplicities; avoid factorial permutation enumeration where dynamic programming suffices. |
| HPL argument transformations | `HPL.m`, 1452 onward | Branch-aware transformations and boundary constants; keep unsupported continuation explicit. |

### Historical implementation sequence

The initial sequence below has largely been implemented; it is retained as
design provenance, not a current list of unimplemented tasks. The
[parity map](parity-map.md) is the current capability audit.

1. Implement a narrow integer-parameter family using its differential equation
   and exact iterated-integral recursion. Validate coefficients independently
   against the defining power series, not against hard-coded acceptance outputs.
2. Add the HPL shuffle/derivative primitives needed by that recursion, retaining
   symbolic HPLs whenever a reduction is not proved.
3. Extend contiguous shifts and generic nested-sum denominators incrementally.
4. Add a documented half-integer base family and its branch map before broader
   half-integer dispatch. Do not equate a cancelled elementary half-integer case
   with general HypExp 2 parity.
5. Treat z=1 limits, endpoint integration, MZV reduction and numerical continuation
   as distinct features requiring their own convergence and branch tests.

## HypExp 2.0 library audit

`HypExp.m` declares the expansion, beta-log integral, mixed-log integral,
library registration and library query operations. Its library code around
lines 1811–1876 indexes expansions by separately sorted upper and lower
bases and the highest known inclusive order. Registration computes a symbolic
integer-base expansion with independent slopes and saves it in an
order-specific file. The integer expansion dispatch around lines 1963–2052
loads and specializes these templates. The half-integer and unit endpoint
dispatches have their own kernels.

The pinned archive contains the library installer and `PZRule2.m` through
`PZRule10.m`, which are internal recurrence rules with rank-dependent
order cutoffs in `PZReplacementRules`. The half-integer dispatcher checks
the explicit `JrsKnown` family list. For example, the mixed `3F2` family
with two half-integer upper bases and one half-integer lower base is absent
from that list. The extracted archive used
here has no prepopulated family library. Hypra generates its own entries and
stores them in SQLite. It normalizes base order on both registration and
lookup. Upstream sorts on lookup but uses the supplied order when saving the
key and filename.

## HPL 2.0 functionality audit

This audit uses the **standalone 03-Nov-2011 HPL.m**, the manifest-pinned
archive, and the public abstract of
[Extension of HPL to complex arguments](https://arxiv.org/abs/hep-ph/0703052).
The bundled `HPL_README` ends with a September 2005 date, so it is not by
itself a reliable description of the 2.0 additions. The source audit and live
comparisons are distinct checks; no table entries are copied into Hypra.

| Evidence in pinned HPL.m | What it establishes | Native status / distinction |
|---|---|---|
| Public declarations, lines 31–101 | Product/log extraction, known-function/minimal-set reduction, argument changes, integration, index conversions, complex continuation, plus/minus notation, and HPLI | Existing Python APIs cover these operation categories with narrower explicit contracts; a shared category is not full parity |
| Continuation region and side declarations, lines 61–69 | Real exterior/negative intervals and a controlled approach side; upstream also has a default side | Native symbolic region maps and numerical boundary values require an explicit side; arbitrary winding paths remain unsupported |
| Integration declaration, lines 73–77 | Rational kernels with poles at 0 and ±1 multiplying HPLs | Native rational-HPL primitives and origin-normalized integration check unsupported poles and divergent lower limits |
| Argument-transform declaration, lines 79–86 | Negation, reflection, square-root, fractional, Möbius and inversion transformations, with branch-side data | Native maps are separately proved and resource-bounded; no generic complex automatic rewrite is implied |
| Plus/minus and HPLI declarations, lines 89–101 | Extended kernel notation and values at the imaginary unit | Native multilinear notation conversion; exact at-i reductions through weight six |
| Minimal-set loaders, lines 685–697 | The archive ships ordinary and plus/minus minimal-set rules for weights two through six | Native shuffle elimination reproduces both shipped bases through weight six |
| MZV/at-i table loaders, around 1804 and 1828–1833 | The archive ships `HPLatI1.m` through `HPLatI6.m`, numerical at-i tables for weights four through six, and the `nmzv.m` and `h6table.mat` constant data | Native exact reductions cover ordinary and plus/minus words through weight six in the shipped named-constant/primitive basis, with independently generated coefficients |

The continuation interface specifies three real regions and a cut side.
Arbitrary winding paths fall outside that shipped interface. The standalone
archive ships `h6table.mat` as its general signed-MZV table ceiling.
`nmzv.m` assigns numerical values to seven named constants; it is not a
higher-weight symbolic reduction table. General families defined in `HPL.m`
are audited separately from those finite tables.

The at-i work derives all weight-two ternary values from iterated integrals
and shuffle identities, retaining classical dilogarithms when appropriate.
Numerical real-cut evaluation composes existing exact region maps with interior
numerics, rather than approximating the cut by an arbitrary imaginary offset.
These are native mathematical implementations, not execution of HPL 2.0.

All ternary weight-three classical reductions are now implemented on the
real interval. The [current parity map](parity-map.md) lists the remaining
constant-reduction and continuation gaps.

### Distribution boundary remains unchanged

The original HPL 2 archive, Mathematica routines, minimal-set files, at-i tables
and numerical constant tables remain local ignored reference material. The CPC
licence record cited above does not become permissive merely because the goal
is an academic Python package. Independently derived algorithms need their own
implementation and attribution; any direct source/table translation or
redistribution requires a separate permissions review. No claim of legal
clearance for an arbitrary literal port follows from this technical audit.

## External comparison contract

The inspected public HypExp routines call `Normal[Series[...]]` in several paths
(e.g. lines 1945, 1985, 2047 and 2056), discarding Mathematica's explicit O-term.
The optional bridge accepts this documented inclusive-order output and checks
the depth whenever `SeriesData` is present. Live integration tests exercise
the real packages, including the parameter-class matrix, HPL minimal sets,
at-i values and real-cut boundaries. Mock protocol tests remain separate.

## Citations

- T. Huber and D. Maître, *HypExp, a Mathematica package for expanding
  hypergeometric functions around integer-valued parameters*, Comput. Phys.
  Commun. 175 (2006) 122–144, [hep-ph/0507094](https://arxiv.org/abs/hep-ph/0507094),
  [DOI 10.1016/j.cpc.2006.01.007](https://doi.org/10.1016/j.cpc.2006.01.007).
- T. Huber and D. Maître, *HypExp 2, Expanding Hypergeometric Functions about
  Half-Integer Parameters*, Comput. Phys. Commun. 178 (2008) 755–776,
  [arXiv:0708.2443](https://arxiv.org/abs/0708.2443),
  [DOI 10.1016/j.cpc.2007.12.008](https://doi.org/10.1016/j.cpc.2007.12.008).
- D. Maître, *HPL, a Mathematica implementation of the harmonic polylogarithms*,
  Comput. Phys. Commun. 174 (2006) 222–240,
  [hep-ph/0507152](https://arxiv.org/abs/hep-ph/0507152),
  [DOI 10.1016/j.cpc.2005.10.008](https://doi.org/10.1016/j.cpc.2005.10.008).
- D. Maître, *Extension of HPL to complex arguments*, Comput. Phys. Commun. 183
  (2012) 846–853, [hep-ph/0703052](https://arxiv.org/abs/hep-ph/0703052),
  [DOI 10.1016/j.cpc.2011.11.015](https://doi.org/10.1016/j.cpc.2011.11.015).

## Multiloop benchmarks

The [double-box report](double-box.pdf) derives the algorithm. The package
contains independent Python implementations and no downloaded scripts.
Reference calculations stay outside the runtime modules.

- P. Bargieła, [arXiv:2612.37797v1](https://arxiv.org/abs/2612.37797v1),
  Eqs. (1)–(18). We inspected `anc/anc.wl` as text, SHA-256
  `97032b17090187fe80426fe597629c1c5aa2eccaf18bfbfae0dece1cac6a4290`.
  The parameter tuples in `double_box_numeric.py` reconstruct the printed
  Euclidean representation. They omit a cancellable inner unit pair and
  use the first K instead of the ancillary transformed univariate function.
  Henn's [canonical equations](https://arxiv.org/abs/1304.1806v2) supply
  the two residue matrices. The two leading-power limits use Smirnov
  [Eqs. (23) and (28)](https://arxiv.org/abs/hep-ph/9905323).
- The optional AMFlow comparison reads the decimal data in P. Bargieła's
  [ClosedLoop companion](https://github.com/Piotr-Bargiela/ClosedLoop/blob/main/doubleBox.wl)
  (MIT, blob `1b1395cff63797f4fcee27c4a843048f30d8edf4`, SHA-256
  `309f7e57efdf1c4c669e20eed0c210897365fbbb4887d17463e4bfab8ba09165`).
  The checker compares the 33 supported points of the 121-point grid.
  The AMFlow data use positive propagator squares and omit the exponential
  of Euler's constant. The conversion is explicit in `scripts/check_amflow.py`.
- G. Salvatori, [arXiv:2612.47112v1](https://arxiv.org/abs/2612.47112v1),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  `PlanarN4SYM.zip` has SHA-256
  `ce116e2c170e6c271ee3f67ebb7360f4fc6faf0728ff20788fd591089f9b4d4f`.
  The adapted data in `tests/fixtures/salvatori.json` give constant
  projections in a zeta basis from `amplitudes/M1.m` through `M5.m`.
  `tests/unit/test_salvatori.py` selects scale, HPL and MZV terms from
  `four_loop/a.m` and `five_loop/I1.m` and compares with `gammaK5.m`.
  `tests/unit/test_double_box_reference.py` regroups selected `lower_loop/B2.m`
  coefficients at unit scale. The whole-file checker pins that member's
  length and SHA-256 before reading it with a restricted arithmetic grammar.

Run the optional checks from the repository root with local copies of the
referenced files. Both reject changed inputs. Neither runs upstream programs.

```sh
uv run python scripts/check_double_box.py /path/to/PlanarN4SYM.zip
uv run python scripts/check_amflow.py /path/to/doubleBox.wl
```

Xu's [local cancellation analysis](https://arxiv.org/abs/2612.45428)
motivates the evanescent-term regression. The massive families studied by
[Bree, Melnichenko and Weinzierl](https://arxiv.org/abs/2612.37484) require
additional geometry and are outside this implementation.
