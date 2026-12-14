# Patch changelog — audit fixes on `fix/audit-2026-12`

One entry per commit, newest last. Each entry states the problem and its root cause
(`file:line` on the parent commit), the effect on physics or data, the fix and why it is
correct, and the exact check that was run.

Base: `origin/master` at `ccb1f3e3` (2026-12-13).

Standalone checks live in `tests/audit/` and need only ROOT:

    tests/audit/run.sh            # builds with -Wall -Wextra, ASan + UBSan, and runs every test

"Output change" below means a change in the reduced ntuple for valid input. Fixes that only
replace undefined behaviour say so explicitly.

---

## 1. `Particle`: initialise nine members the constructor left unset (audit A3, A4)

**Problem and root cause.** `Particle::Particle()` (`src/Particle.cc:4-37`) assigned most
members but not `m_Index`, `m_GenIndex`, `m_GenMomIndex`, `m_TightCharge`, `m_ProbB`,
`m_ProbC`, `m_jetID`, `m_ChEmEF`, `m_NeEmEF` (`include/Particle.hh:133-135, 144, 171-176`).
Reading any of them before a setter ran was undefined behaviour and returned whatever was in
memory.

**Physics / data impact.**
- `genMomIndex_lep` (`src/ReducedNtuple.cc:2641`) is filled from `GenMomIndex()`. The gen-lepton
  getters call `SetGenMomIndex` only inside their mother-walk branches, so a gen lepton that
  never enters one was written with a garbage index.
- `L_Cand.hh:85` and `H_Cand.cc:198` compare `GenMomIndex()` of two candidates; two unset
  values could compare equal or `>= 0` by accident.
- `PassesJVM` (`src/AnalysisBase.cc:482`) reads `jetID()`, `ChEmEF()`, `NeEmEF()`. On current
  master every jet reaching it has these set (`GetJetsMET(..., forJVM=true)`), so no output
  change is expected there; the initialisation removes the dependence on that call order.
- `TightCharge()` is set for every lepton today; no change expected.

**Fix.** Initialise all nine in the constructor: the three indices to `-1` (the value the
existing `>= 0` tests already treat as "none"), the rest to `0`. No other code changed.

**Output change.** Only where the old value was undefined: `genMomIndex_lep` entries that were
garbage become `-1`.

**Verification.** `tests/audit/test_particle_init.cc` constructs a `Particle` in storage
pre-filled with `0x00`, `0xA5` and `0xFF` and checks each of the nine getters.
- Parent commit: `test_particle_init: 18 FAILURES` (e.g. `jetID() = -1.5e9`, `ProbB() = nan`).
- This commit: `test_particle_init: PASS`, ASan + UBSan clean (ROOT 6.38.04, Apple clang 17,
  `-Wall -Wextra`).
- Not yet done: full `MakeReducedNtuple_NANO.x` build and bounded-chunk comparison (needs the
  Connect build environment).

## 2. `sortbypt`: use a strict comparison so `std::sort` is well defined (audit A6)

**Problem and root cause.** `sortbypt` (`src/Particle.cc:397-399`) returned
`p1.Pt() >= p2.Pt()`. `std::sort` requires a strict weak ordering, i.e. `comp(a, a)` must be
false. With `>=`, two elements of equal pT each compare "before" the other, and the sort may
read past the ends of the range. It is the comparator of `ParticleList::SortByPt()`
(`src/ParticleList.cc:94`), called in six places.

**Physics / data impact.** None when all pT values in a list differ. When two or more are
exactly equal the behaviour was undefined: on the test below the parent commit reads outside
the vector. In production this would show up as a rare crash or a corrupted object list, not
as a systematic shift.

**Fix.** `>` instead of `>=`. Descending-pT order is unchanged.

**Output change.** None for distinct pT. The relative order of exactly-equal-pT objects was
never defined and still is not (`std::sort` is not stable).

**Verification.** `tests/audit/test_sortbypt.cc` checks irreflexivity and asymmetry of the
comparator and sorts 200 particles that share two pT values.
- Parent commit: `FAIL irreflexivity`, then
  `ERROR: AddressSanitizer: container-overflow` inside `SortByPt()` (exit 134).
- This commit: `test_sortbypt: PASS`, ASan + UBSan clean.

## 3. `block::SetRight`: delete the child being replaced, not the left child (audit A14, F1)

**Problem and root cause.** `block::SetRight` (`src/JSONTool.cc:33-41`) ran `delete m_left`
when a right child already existed. The left subtree was freed while still linked, and the old
right subtree was leaked. Copy-paste from `SetLeft`.

**Physics / data impact.** None today: `LumiBST` (`src/JSONTool.cc:76-87`) calls `SetRight`
exactly once per node, on a node whose right child is still null, so the faulty branch is never
taken when the golden-JSON tree is built. Any later caller that replaces a right child would
get a use-after-free in `IsGood` (wrong certified-lumi decisions or a crash).

**Fix.** `delete m_right`.

**Output change.** None.

**Verification.** `tests/audit/test_jsontool_block.cc` sets a left child, sets and then
replaces a right child, and queries all three lumi ranges.
- Parent commit: `ERROR: AddressSanitizer: heap-use-after-free` in `block::IsGood` (exit 134).
- This commit: `test_jsontool_block: PASS`, ASan + UBSan clean, no leak report.

## 4. `NtupleBase::GetChunks`: defined range for an empty input (audit A14)

**Problem and root cause.** `GetChunks` (`src/NtupleBase.cc:29-41`) returned immediately when
the chain had zero entries, without assigning its output arguments. The caller declared
`Long64_t N1, N0;` with no initial value (`src/NtupleBase.cc:63`) and then used both in
`SetCacheEntryRange(N0, N1)`, in the LLP `df.Range`-style call and in the event loop
`for(i = N0; i < N1 && i < NTOT; i++)`.

**Physics / data impact.** Only for a job whose input chain is empty (missing or zero-event
file). The loop bound `i < NTOT` protects the common case, but with a negative garbage `N0`
the loop condition `i < 0` is true and `GetEntry` is called with negative entry numbers; the
cache range is garbage in every case.

**Fix.** `GetChunks` sets `N0 = N1 = 0` before the early return, and the caller initialises
both to 0. An empty input now gives the empty range `[0, 0)`.

**Output change.** None for non-empty input (the assignments below the early return are
unchanged and always overwrite both values).

**Verification.** Compile-only: `tests/audit/syntax_check.sh src/NtupleBase.cc` → 0 errors,
warning count unchanged (15 before and after, all pre-existing). `tests/audit/syntax_check.sh`
is added by this commit for files that cannot be linked without RestFrames/LHAPDF. No runtime
test: the function is a member of a class template that cannot be linked standalone. To be
exercised in the first full build with a zero-entry input file.

## 5. `ReducedNtuple`: defined `m_cascades_*` values for non-Cascades MC (audit A9)

**Problem and root cause.** The six Cascades truth members (`m_cascades_tree`,
`m_cascades_prod`, `m_cascades_SlepSneu_{1st,2nd}Decay`, `m_cascades_N2_{1st,2nd}Decay`) were
assigned only in the Data block (`src/ReducedNtuple.cc:2428-2433`) and inside
`if(IsCascades())` (`:2697-2706`). They are not reset in `ClearVariables()` or the
constructor. For any SMS sample that is not a Cascades sample, `m_cascades_prod` was therefore
never written, yet `:2709` reads it:
`if(m_cascades_prod > 0 && m_cascades_prod < 5)` chooses whether `MSlepL`/`MSneu` are taken
from the selectron/e-sneutrino (1000011/1000012) or the smuon/mu-sneutrino (1000013/1000014).

**Physics / data impact.** `MSlepL` and `MSneu` in non-Cascades SMS trees depended on
uninitialised memory. The `cascades_*` branches themselves are booked only for Cascades
samples (`:877-883`), so they are not affected.

**Fix.** Before the `IsCascades()` block, set the six members for all MC to the same defaults
the Data block uses (`tree = 0`, the rest `-1`). Cascades samples overwrite them immediately
afterwards, as before.

**Output change.** Non-Cascades SMS: `MSlepL`/`MSneu` now always come from 1000013/1000014
(the `else` branch). That is also what the old code did whenever the unset member happened to
hold 0 or any value outside 1–4; jobs where it held 1–4 would have used 1000011/1000012.
No change for Cascades, background or Data.

**Verification.** Compile-only: `tests/audit/syntax_check.sh src/ReducedNtuple.cc` → 0 errors,
15 warnings before and after. Runtime check pending the full build: compare `MSlepL`/`MSneu`
on a TSlepSlep chunk before and after.

**Not addressed here.** Whether selecting the flavour from `cascades_prod` is right at all
(the decode of `cascades_tree` has its own problem, audit D10) is a separate change.
