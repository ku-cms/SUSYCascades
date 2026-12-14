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
