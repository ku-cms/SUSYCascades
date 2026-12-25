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

## Build and real-event validation

Every commit from entry 8 on, and the state after entry 7, was built in full with the
production toolchain on CMS Connect (`CMSSW_13_3_1`, RestFrames, LHAPDF, correctionlib;
`make cmssw`; 0 errors and 0 warnings in each build log) and run on the same 20 bounded
slices of real NanoAOD, with the production job configuration read in place. A slice is one
file's first 2k–8k events, run with the production flags for its sample type (`--sys`,
`--sms`, `--fastsim`, `--slim`, `--data`, … as the production job uses them):

| slices | sample |
|---|---|
| UL16APV, UL18, 2023BPix, 2024 (NanoAODv15), 2025 | background MC |
| UL18, 2023BPix | data |
| UL17 TChiWZ ×3, 2022EE TChiWW ×3, 2024 TChiWZ ×3, 2024 TSlepSlep ×3 | FastSim signal, different files and mass points |
| 2023BPix | Cascades signal |

Each build's 20 outputs were compared with the previous build's, tree by tree and branch by
branch, exactly (no tolerance). Not covered by these slices: 2016 (non-APV), 2017 and 2022
background, 2023 (pre-BPix), 2026, FullSim signal, private samples, and anything beyond the
first few thousand events of a file.

| step | slices identical | what differs |
|---|---|---|
| unpatched master, run twice | 20 of 20 | nothing: the comparison is reproducible |
| master → entries 1–7 | 7 of 20 | only `Btag{HF,LF}SFweight{,_up,_down}` (entry 7) |
| → entry 8 (array capacity) | 19 of 20 | one 2024 TSlepSlep event regained |
| → entry 9 (NanoAODv15 types) | 13 of 20 | 2024/2025 only: jets, 11 events gained, 3 lost |
| → entry 10 (UParT score) | 12 of 20 | 2024/2025 only: `Nbjet*`, `Btag*SFweight*` |
| → entry 11 (cross sections) | 14 of 20 | 2024 signal only: `XSec`, `weight`, `weight2` |

All runs exited 0. CPU time and peak memory did not change (for example UL18 background
18–20 s and about 790 MB in every build).

The standalone tests (`tests/audit/run.sh`, AddressSanitizer + UndefinedBehaviorSanitizer)
pass on the last commit: `test_jsontool_block`, `test_nano_array_guard`,
`test_particle_init`, `test_sortbypt`, `test_xsec_tables`.

### Needs a decision or a follow-up from Zach / Derek

1. **2024/2025 b-tag efficiency maps must be remade** after entry 10. Maps made with
   `3bcd0bc9`/`ccb1f3e3` have empty numerators; older ones were made with the DeepJet score
   against UParT working points. Until then the 2024+ b-tag SF weights use an efficiency
   that does not belong to the tagger.
2. **Entry 11**, `Cascade_SnuSnu_right_minus_Run3`: confirm which of the two near-identical
   entries was the extra one.
3. **Entry 10**: confirm `Jet_btagUParTAK4B` with the `UParTAK4` working points for 2024+.
4. **Any Run 3 signal ntuple made with current master** has wrong `XSec`/`weight` for
   TChiWZ (0 or undefined) and for sleptons from 300 GeV up; 2024/2025 ntuples also have
   `Nbjet = 0` and the jet-ID fault of entry 9.

5. **Overlap with the unmerged remote branch `fix/xsectool-audit`** (`daa943d7`, `6c580d4b`,
   2026-12-11, based on `540e1c6d`). It makes the same table repairs as entry 11, with the
   same values, and additionally changes how datasets are routed to tables and some
   background cross sections. It conflicts with entry 11 in `src/XsecTool.cc`. Take one of
   the two: entry 11 is the smaller change (bounds and table entries only) and is a single
   commit that can be left out if the other branch is preferred.

### Found, not fixed here

- NanoAODv15 files have no `MET_pt`/`MET_phi`: `altMET` and `altMET_phi`
  (`AnalysisBase<NANORun3>::GetAltMET`) are filled from members that are never read.
- NanoAODv15 files have no `Tau_idDeepTau2017v2p1VS{e,mu,jet}`: `GetTaus` stores unfilled
  values for the 2p1 IDs in 2024+.
- A branch that a file lacks leaves its member unfilled without any message (149 declared
  branches are absent from a 2023BPix file, 307 from a 2024 file, most of them triggers of
  other years). `tests/audit/check_header_vs_file.py -v` lists them for a file.
- Each job asks DAS three times at start (`dasgoclient`, `NeventTool.cc:423-470`) and exits
  1 if the query fails.


Re-checked on this branch (line numbers of `src/AnalysisBase.cc` here), not changed:

- **Trigger flags built from a path that is prescaled in data and not in MC.**
  `DoubleMuontrigger` returns `HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL` alone (`:2982`, `:4092`,
  `:4861`). Per 100000 MET/JetMET events it fires 2-26 times against 26-345 for
  `..._DZ` (Run2016H) or `..._DZ_Mass3p8` / `..._DZ_Mass8` (2017C to 2026D).
  `DoubleElectrontrigger` returns `HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL` alone (`:2972`,
  `:4086`, `:4855`): prescaled in 2016 from Run2016C on (7-41 against 16-137 for `_DZ`).
  The 2016 e-mu flags use the `_DZ` paths only, which Run2016B-F data does not have, and
  the 2016 `TripleMuonLowPTtrigger` uses `HLT_TripleMu_5_3_3_DZ_Mass3p8`, which is in
  Run2016H data and in no 2016 MC. Measured on one real file per run period.
- `if(m_year >= 2018) return 1.;` (`:4176`): no prefiring weight for 2018, which drops the
  2018 muon prefiring correction.
- Jet flavour for the b-tag SF comes from `Jet_partonFlavour` (`:4474`, `:5279`), not from
  the hadron flavour.
- The FastSim event veto cuts on the charged electromagnetic fraction, `Jet_chEmEF > 0.1`
  (`:1525`), not on the charged hadron fraction.
- `MakeEventCount_NANO.C:206` reads `GetEntry(0)` of the chain only.

From the independent review of master `540e1c6d` (58 findings); not re-read on this branch,
and 34 of them were never re-read on master at all: JES/JER and MET systematic treatment
(unclustered-MET shift added to the full MET vector, JER variation as `sf*(1 +- unc)`),
the UL jet-ID argument that is ignored, the electron barrel edge `1.442`, the b-tag
efficiency histograms (uncorrected `Jet_pt`, parton flavour, unweighted fills), the missing
`"2026"` entry in `JecConfigAK4.json`, and the raw `GenPart_mass` passed to `GetXsec_SMS`.
The audit numbering used in the entries below (A1, D1, ...) refers to that review.

### Measured, nothing changed: where the time goes

Final build of this branch on the 20 slices: CPU time is about 4 s at start, about 1.5 ms per
event read and about 107 ms per row written (one row per selected event and systematic
tree). The per-row cost dominates signal jobs (128 s and 191 s for 2000 TSlepSlep events,
12-30 s for the other signal slices). Its cause is not identified: no profiler works on the
Connect login node. Candidates to look at, in this order: the fill path per row; reading
only the branches the code uses (about 1700 are bound and read per event, peak memory about
790 MB for background); passing the DAS event count in at submit time instead of querying
DAS in every job.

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
- Full build and 20-slice before/after comparison: see "Build and real-event validation".
  No output branch changes on those slices.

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
15 warnings before and after. Full build and 20-slice comparison (see "Build and real-event
validation"): no branch changes, including on the three TSlepSlep slices.

**Not addressed here.** Whether selecting the flavour from `cascades_prod` is right at all
(the decode of `cascades_tree` has its own problem, audit D10) is a separate change.

## 6. Run 3 nominal JES: read `Rho_fixedGridRhoFastjetAll`, not the absent UL branch (audit A11)

**Problem and root cause.** `AnalysisBase<NANORun3>::GetJetsMET` passed
`fixedGridRhoFastjetAll` to the nominal `GetJESFactorCLIB` call (`src/AnalysisBase.cc:5197`).
That member is bound to a branch of the same name (`include/NANORun3.hh:512, 4012`), which
exists in UL NanoAODv9 but not in Run 3 NanoAOD (v12/v15 call it
`Rho_fixedGridRhoFastjetAll`). `SetBranchAddress` on a missing branch leaves the member
untouched, so the value was never filled. The other three rho uses in the same function
(`:5206`, `:5268`, `:5284`: JES systematic, JER, Type-1 MET) already use the Run 3 branch.

**Physics / data impact.** Measured as zero for 2023BPix: with the
`Summer23BPixPrompt23_V4` payload, `L1FastJet_AK4PFPuppi` is identically 1 and the
`L1L2L3Res` compound correction returns bit-identical values for rho = 0 and rho = 35 on
20,000 random jets (15 < pT < 500, |eta| < 5), for both Data and MC keys. PUPPI jets carry no
rho-dependent L1 correction. Other Run 3 eras were not evaluated; they are expected to behave
the same for the same reason. The risk removed is a non-finite or out-of-range garbage value
reaching the correction evaluator.

**Fix.** Pass `Rho_fixedGridRhoFastjetAll`, as the neighbouring calls do.

**Output change.** None expected (see measurement). Confirmed on the 2022EE, 2023BPix, 2024
and 2025 slices of the 20-slice comparison: no branch changes.

**Verification.** Compile-only: `tests/audit/syntax_check.sh src/AnalysisBase.cc` → 0 errors,
78 warnings before and after. Rho-independence measured with `correctionlib` in Python on the
payload named above.

**Left as is.** The stale `fixedGridRhoFastjetAll` declaration in `NANORun3.hh` stays, because
shared template code refers to it; with this change nothing on the Run 3 path reads it.

## 7. B-tag SF weights: reset the jet flavour for every jet (audit D1) — **changes output**

**Problem and root cause.** In `AnalysisBase<NANOULBase>::GetBtagSFWeight`
(`src/AnalysisBase.cc:4175-4233`) and `AnalysisBase<NANORun3>::GetBtagSFWeight`
(`:4912-4980`), `int iflavor = 0; int flavor = 2;` were declared once, before the jet loop.
Inside the loop they are set for b jets (`5`, `0`) and c jets (`4`, `1`) but never set back
for light jets. Every light jet that comes after a b or c jet in the list therefore kept the
previous heavy flavour.

**Physics / data impact.** For any MC event with a heavy-flavour jet followed by light jets
(jets are pT ordered, so this is most events containing a b or c jet):
- `BtagHFSFweight` (and up/down): the later light jets were included in the heavy-flavour
  product, with the b/c efficiency and the `deepJet_comb` / `UParTAK4_comb` scale factor.
- `BtagLFSFweight` (and up/down): the same jets were skipped, so the light-flavour weight
  covered only the light jets ahead of the first heavy-flavour jet.
- Size, from the independent Python re-implementation (ku-skimmer `PHYSICS_DIFFS.md`,
  flag `v11_btag_flavor_carry`), which reproduces the C++ exactly with the carry-over on:
  on a 2023BPix background file 368 of 567 selected events change, `BtagHFSFweight` by up to
  31.6% and `BtagLFSFweight` by up to 49.3%.
- Data is unaffected (the function returns 1).

**Fix.** Declare both variables inside the loop so each jet starts as light. Nothing else in
the two functions changed. The pre-UL `SUSYNANOBase` version already assigns `iflavor` for
every jet and is untouched.

**Output change.** Yes: the six `Btag{HF,LF}SFweight{,_up,_down}` branches for UL and Run 3
MC, and `weight` wherever it includes them downstream. No selection, object or RJR change.

**Verification.** Compile-only: `tests/audit/syntax_check.sh src/AnalysisBase.cc` → 0 errors,
78 warnings before and after. Run on the 20 slices against unpatched master (see "Build and
real-event validation"): only these six branches differ, in 706 rows; data and the slices
without an affected event are bit-identical. The new values were reproduced exactly (relative
difference 0) by the independent Python implementation, event by event, on the UL16APV, UL18
and 2023BPix background slices (7, 5 and 12 of 16, 14 and 17 matched events change, by up to
25% in the heavy-flavour and 48% in the light-flavour weight), and on the 2024 slice once
entry 10 is included (14 of 14 matched events).

## 8. NanoAOD arrays: one capacity for every array, and a per-file check (audit A1) — **can change output**

**Problem and root cause.** `include/NANORun3.hh` and `include/NANOULBase.hh` were generated
with `TTree::MakeClass`, which sizes each array to the largest count in the one file it was
run on: `Jet_*[17]`, `Electron_*[6]`, `Muon_*[7]`, `LHEPart_*[11]`, `TrigObj_*[66]`,
`GenJet_*[19]`, … (497 arrays in the Run 3 header, 464 in the UL header). `TTree::GetEntry`
copies as many elements as the event has. An event with more objects than the array holds
writes past its end into the members declared after it. Nothing checked for this.
`src/MakeEventCount_NANO.C:144-145` had the same pattern with `GenPart_*[400]` and only
printed a line when `nGenPart > 400`.

**Physics / data impact.** Measured on the 20 bounded test slices (real files, 2k–8k events
each), counting events in which at least one counter exceeds its array:

| slice | events over | counters (events over, largest value, array size) |
|---|---|---|
| 2023BPix background | 1881 of 4367 | `nLHEPart` 1877 (13 vs 11), `nMuon` 3 (8 vs 7), `nSV` 2, `nElectron` 1 (7 vs 6) |
| 2024 NanoAODv15 background | 599 of 4447 | `nLHEPart` 346 (13 vs 11), `nTrigObj` 332 (132 vs 66), `nJet` 2 (20 vs 17) |
| 2025 background | 599 of 4447 | same file family as 2024 |
| 2023BPix data | 10 of 7985 | `nMuon` 8 (12 vs 7), `nElectron` 1, `nTrigObj` 1 |
| UL18 background / data | 5 of 4510 / 3 of 8012 | `nJet` (20 vs 17); data also `nMuon` 16 vs 11 |
| UL16APV background | 4 of 4893 | `nJet` (19 vs 17) |
| UL17 FastSim SMS | 2 of 6343 | `nJet` (24 vs 17) |

Over whole files the counters go higher (`nJet` 24, `nTrigObj` 141, `nElectron` 9).
What an overflow destroys depends on which members follow the array and on the order in which
the file's branches are read, so the effect is not the same from one NanoAOD version to the
next. One case is fully traced, see "Output change".

**Fix.**
- New `include/NanoArrayGuard.hh`: `kNanoArrayCapacity = 4096` and
  `CheckNanoArrayCapacity(TTree*)`.
- Every array in the two headers is now `[kNanoArrayCapacity]` (a mechanical replacement of
  the 961 literal sizes; no member added, removed, retyped or reordered).
- `AnalysisBase<Base>::LoadEntry` calls `CheckNanoArrayCapacity` once per input file, before
  that file's first event is read. The check walks the tree's count leaves (`nJet`, …) and
  compares the largest value the file records for each (`TLeaf::GetMaximum`) with the
  capacity. If one is larger, the job prints the counter and stops with an exception. It
  reads no events. The recorded maximum was compared with the true maximum for every counter
  of three full files (UL18, 2023BPix, 2024): equal in all cases.
- `MakeEventCount_NANO.C`: `GenPart_*` arrays use the same capacity and the same check.
- The pre-UL `SUSYNANOBase` header is unchanged and not checked (`kMaxNanoObjects = 0`).

Memory: the reader object grows by about 8 MB. Measured peak RSS and CPU time are unchanged
within run-to-run spread (e.g. UL18 background 803 → 807 MB, 20.3 → 20.4 s).

**Output change.** Only where an overflow used to corrupt a value that was then used.
Before/after on the 20 slices: 19 are bit-identical in every tree and branch. One differs,
`24_tslepslep_fastsim_f0`: tree `SMS_32500_31000` (and its JER up/down trees) gains one
event, event number 32627430. Cause, verified on the input file: the event has 4 electrons.
In NanoAODv15 `Electron_seediEtaOriX` is stored as 16-bit, while the header declares
`Char_t[6]` (entry 9), so the four values took 8 bytes in a 6-byte array and the last two
bytes landed in `Electron_convVeto[0..1]`. That branch is read earlier in the file, so the
overwrite stayed: the second electron (14 GeV) lost its conversion-veto flag, was dropped,
and the event failed the selection. With the larger array it is kept, with `Nlep = 2`.
9 of the 1999 events of that slice have 4 or more electrons.

**Verification.**
- `tests/audit/run.sh test_nano_array_guard`: a file with `nJet` up to 24 passes at the
  default capacity and is refused at capacity 17 with a message naming the counter; a file
  with `nJet = 5000` is refused; a two-file chain is checked once per file.
- Full build with the production toolchain on CMS Connect: 0 errors, 0 warnings in the log.
- All 20 slices run to completion (exit 0) and were compared with the build of the previous
  commit, branch by branch, with the result above.

**Left as is / to know.** Regenerating a header with `MakeClass` brings the per-file sizes
back; the replacement is `sed -E 's/\[[0-9]+\];   \/\/\[n/[kNanoArrayCapacity];   \/\/[n/'`.

## 9. Run 3 header: branch types that differ in NanoAODv15 (audit A2) — **changes 2024/2025 output**

**Problem and root cause.** `include/NANORun3.hh` was generated from a NanoAODv12 file and is
also used for NanoAODv15 (2024, 2025, 2026). Eight branches have another type in v15. The
header binds arrays as `SetBranchAddress("X", &X, …)`; for an array member ROOT cannot check
the type, so the branch is copied byte by byte into the member without any message.

| branch | header (v12) | NanoAODv15 file | used by the skimmer |
|---|---|---|---|
| `Jet_chMultiplicity`, `Jet_neMultiplicity` | `Short_t` | `UChar_t` | yes, v15 jet ID (`src/AnalysisBase.cc:5246-5253`) |
| `Electron_seediEtaOriX`, `Photon_seediEtaOriX` | `Char_t` | 16-bit | no |
| `Electron_seediPhiOriY`, `Photon_seediPhiOriY` | `Int_t` | 16-bit | no |
| `BeamSpot_type` | `Char_t` | 16-bit | no |
| `TrigObj_filterBits` | `Int_t` | 64-bit | no |

Found by comparing every declared member with the leaf type in one real file per slice:
0 mismatches in UL16APV, UL17, UL18, 2022EE and 2023BPix files, these 8 in 2024/2025 files
(7 in FastSim, which has no `TrigObj`). The two jet branches do not exist in NanoAODv12.

**Physics / data impact (2024 and later only).**
- Jet ID. Each `Short_t` element received two of the one-byte values, so
  `Jet_chMultiplicity[i]` was `ch[2i] + 256·ch[2i+1]`, and elements from index `nJet/2` up
  were not written at all and kept values from earlier events. The tight jet ID for
  `|eta| <= 2.6` and `|eta| > 3` uses these numbers, so jets were accepted or rejected on the
  multiplicities of other jets.
- Electron conversion veto. `Electron_seediEtaOriX` took `2·nElectron` bytes in a 6-byte
  array, overwriting `Electron_convVeto` for events with 4 or more electrons (traced in
  entry 8; contained since entry 8, removed here).
- `Photon_seediEtaOriX` and `TrigObj_filterBits` overflowed in the same way into
  `Photon_cutBased` and `TrigObj_pt/eta/phi`, which the skimmer does not use.

**Fix.**
- `Jet_chMultiplicity`, `Jet_neMultiplicity`: declared `UChar_t`.
- The six unused branches are no longer declared or bound (member, `TBranch*` and
  `SetBranchAddress` line removed; a comment in the header says why). Their types differ
  between the two NanoAOD versions the header serves, and nothing reads them.
- New `tests/audit/check_header_vs_file.py <header> <file>…`: lists type mismatches and
  counters above the capacity for a real file, from the file's metadata only. Run it on one
  file of each NanoAOD version before a production; it exits 1 if it finds any.

**Output change.** Before/after on the 20 slices: the 13 slices of UL16APV, UL17, UL18,
2022EE and 2023BPix are bit-identical. The 7 slices of 2024/2025 (one 2024 FastSim slice is
identical) change. Matching events by number in the nominal trees: 476 selected before, 484
after; 11 gained, 3 lost; of the 473 in both, 47 (10%) change `Njet`, and with it `PTISR`,
`RISR` and the other jet-derived quantities. `Nlep`, `MET` and `Nbjet` are the same for all
473 (`Nbjet` is 0 everywhere in 2024/2025 before entry 10).

**Verification.** Full build on CMS Connect: 0 errors, 0 warnings. All 20 slices exit 0.
`check_header_vs_file.py` on the 2024 file: 8 mismatches before, 0 after.

**Not covered.** The jet-ID thresholds themselves are unchanged; the code comment
("Need to eventually update to use correction lib") still applies.

## 10. 2024 and later: read the UParT b-tag score from the branch that exists — **changes 2024/2025 output**

**Problem and root cause.** For `m_year >= 2024` the jet b-tag score was taken from
`Jet_btagRobustParTAK4B` (`src/AnalysisBase.cc:5268`, and `:895` for the efficiency
histograms; introduced in `3bcd0bc9`). NanoAODv15 has no such branch: the UParT score is
`Jet_btagUParTAK4B` (checked in the 2024 and 2025 test files; `Jet_btagRobustParTAK4B` exists
only in NanoAODv12). A member whose branch is missing is never filled, so every jet got
whatever the array held, in practice 0. The working points (`UParTAK4_wp_values`) and scale
factors (`UParTAK4_comb`, `UParTAK4_light`) were already the UParT ones.

**Physics / data impact (2024, 2025, 2026).**
- No jet passed any b-tag working point: `Nbjet`, `Nbjet_ISR`, `Nbjet_S`, `Nbjet_a`,
  `Nbjet_b` were 0 in every event of every 2024/2025 test slice, including the ttbar-like
  background slices.
- `BtagHFSFweight` / `BtagLFSFweight` were computed with every jet treated as untagged.
- `BuildHistograms` filled the b-tag efficiency numerators from the same array. Efficiency
  histograms for 2024 and later made with `3bcd0bc9` or `ccb1f3e3` have empty numerators
  and must be remade after this fix.

**Fix.** `Jet_btagUParTAK4B` is declared and bound in `NANORun3.hh`, and the two places above
read it. The UL and pre-UL headers get the same member only because shared template code
names it; no UL file has the branch and no UL code path reads it.
`Jet_btagRobustParTAK4B` stays declared (unused).

**Output change.** Before/after on the 20 slices: the 12 slices of UL16APV, UL17, UL18,
2022EE and 2023BPix are bit-identical. In the 8 slices of 2024/2025 the same events are
selected (640 of 640 matched over all slices) and only the `Nbjet*` and
`Btag{HF,LF}SFweight*` branches change: `Nbjet` changes in 80 of 484 selected 2024/2025
events, in 14 of 15 for the 2024 background slice. No other branch changes. (`XSec` and
`weight` of one mass point in `24_sms_fastsim_f1` also differ between the two runs; that is
the separate fault of entry 11, not an effect of this commit.)

**Verification.** Full build on CMS Connect: 0 errors, 0 warnings. All 20 slices exit 0.

**For Zach / Derek to confirm.** That `Jet_btagUParTAK4B` with the `UParTAK4` working points
is the intended 2024+ tagger. The stored 2024/2025 efficiency maps should be checked against
the commit they were made with.

## 11. Signal cross sections: lookup reads past the tables, and five tables have a missing or extra entry — **changes Run 3 signal `XSec` and `weight`**

**Problem and root cause.** `XsecTool::GetXsec_SMS` and `GetXsec_SMS_code`
(`src/XsecTool.cc:98-118, 144-165`) took the number of table points from a hand-written
count, `m_N_SMS[label]` (`:770-809`), not from the tables. For 16 of the 30 labels the count,
the mass table and the cross-section table did not have the same length
(`tests/audit/test_xsec_tables.cc`, run on the parent commit, lists all 16 and
AddressSanitizer reports a `container-overflow`):

| label(s) | count | masses | cross sections | what was wrong |
|---|---|---|---|---|
| `C1N2_wino_Run3` | 57 | 40 | 40 | count copied from the 13 TeV table |
| `Cascade_SnuSnu_left_{plus,minus}_Run3` | 49 | 48 | 48 | count |
| `Cascade_SnuSnu_right_{plus,minus}_Run3` | 49 | 48 | 49 | count, and one extra cross section |
| `SlepSlep_{left,right}_Run3`, `Cascade_SlepSlep_{left,right}_{plus,minus}_Run3` | 22 | 22 | 21 | 300 GeV cross section missing |
| `Cascade_SlepSnu_left_{plus,minus}_Run3` | 48 | 48 | 47 | 300 GeV cross section missing |
| `GluinoGluino` | 499 | 500 | 501 | mass 1225 GeV missing |
| `StopStop` | 381 | 381 | 281 | cross sections end at 1500 GeV, masses go to 2000 |
| `Higgsino-N2N1` | 1 | 0 | 0 | no table at all |

**Physics / data impact.**
- `C1N2_wino_Run3` (all Run 3 TChiWZ / TChiWG): the range test `MP > mass[N-1]` read element
  56 of a 40-element vector. The result depended on what the heap held there. In the test
  runs, all 12 mass points of the three 2024 TChiWZ slices were written with `XSec = 0` and
  `weight = 0`; in one of six otherwise unrelated builds one mass point got its correct value.
- Run 3 sleptons (`TSlepSlep`, and Cascades through `GetXsec_Cascades`): with the 300 GeV
  value missing, every mass from 300 GeV up got the cross section of the next table mass:
  2.673 fb instead of 5.053 fb at 300 GeV (−47%), 0.894 instead of 1.509 fb at 400 GeV
  (−41%), 0.350 instead of 0.551 fb at 500 GeV (−36%). 1000 GeV read past the table.
- Run 3 left-handed slepton–sneutrino: the same shift from 300 GeV up (−12% at 300 GeV,
  −40% at 400 GeV, where the table step changes).
- Run 3 right-handed sneutrino pairs: one extra entry after 280 GeV shifted every later
  value the other way (+2% at 290 GeV, about +15% from 300 GeV up); and all four `SnuSnu`
  labels read one element past the mass table in the range test, as for `C1N2_wino_Run3`.
- `GluinoGluino`: every mass from 1230 GeV up had the cross section of the mass 5 GeV below.
- `StopStop`: masses above 1500 GeV read past the cross-section table.

**Fix.**
- Both functions now call one helper, `InterpolateXsec_SMS(label, MP, BR)`, which takes the
  number of points from the tables. If the mass and cross-section tables of the label in use
  differ in length, the job stops with a message naming the label and both lengths: a
  missing or extra entry means every later value belongs to the wrong mass. The
  interpolation formula and the "0 outside the table" behaviour are unchanged.
- Counts corrected: `C1N2_wino_Run3` 40, `Cascade_SnuSnu_*_Run3` 48, `GluinoGluino` 501,
  `StopStop` 281. `Higgsino-N2N1` removed from the count map (it never had a table; Higgsino
  cross sections come from `GetXsec_Higgsino`).
- Table entries, each checked against the LHC SUSY Cross Section WG 13.6 TeV pages
  (`SUSYCrossSections13x6TeVslepslep`, `…13x6TeVsneutrino`), whose neighbouring rows match
  the code's existing values exactly:
  - `Cascade_SlepSlep_left_minus_Run3`: 300 GeV `10.106/2.` (table: 5.053 fb)
  - `Cascade_SlepSlep_right_minus_Run3`: 300 GeV `3.83/2.` (table: 1.915 fb)
  - `Cascade_SlepSnu_left_plus_Run3`: 300 GeV `2.99E+01/2.` (table: 14.95 fb)
  - `Cascade_SlepSnu_left_minus_Run3`: 300 GeV `14.05/2.` (table: 7.025 fb)
  - `GluinoGluino`: mass `1225.` inserted (the grid is in steps of 5 GeV).
  - `StopStop`: the 100 masses 1505–2000 GeV removed; they had no cross sections, so a
    lookup there now returns 0, as for any mass outside a table.
  - `Cascade_SnuSnu_right_minus_Run3`: entry `4.188430501/2.` removed. It sits next to
    `4.088430501/2.` and differs in one digit; only the latter continues the fall-off of its
    neighbours (step ratios 0.865, 0.868, 0.872 with it; 0.890, 0.851 with the other).
    There is no public right-handed sneutrino table to check this against. **To confirm.**

**Output change.** Before/after on the 20 slices: 14 are bit-identical (all UL, 2022EE,
2023BPix including Cascades, 2024/2025 background, data). In the six 2024 signal slices only
`XSec`, `weight` and `weight2` change:
- TChiWZ: all 12 mass points go from 0 to the table value (100 GeV: 24915 fb; 200 GeV:
  2015.7 fb; 500 GeV: 53.24 fb).
- TSlepSlep: the 8 mass points below 300 GeV are unchanged; the 9 from 300 GeV up rise by
  a factor 1.57–1.89 (300 GeV: 2.673 → 5.053 fb).

**Verification.** `tests/audit/run.sh test_xsec_tables` (ASan + UBSan): fails with the 16
mismatches and a container overflow before, passes after; it also checks that masses
increase and that lookups are reproducible. Full build on CMS Connect: 0 errors, 0 warnings.
All 20 slices exit 0.

**Not covered.** Which production a signal sample is normalised to (for example
`TSlepSlep` uses the left-handed, single-flavour table) is unchanged and is a physics choice.
A parent mass outside its table still gives `XSec = 0` without an error.

---

# Phase 1 — UB, Run 3 & 2026 fixes (`fix/p1-ub-run3-2026_A3-A5-A7-A8-D8-A10-A12-A14-A15-F1-F2-F5`)

Base: `master` at `9745bce3`.

## P1-1 (`A3`): Populate Run 3 `jetID` bitmask unconditionally

**Root cause.** `src/AnalysisBase.cc:5263-5264` (`AnalysisBase<NANORun3>::GetJetsMET`) only
called `jet.SetjetID(6)` when `forJVM` was true, leaving `jetID` unset for non-JVM Run 3
jets.

**Effect.** Non-JVM Run 3 jets did not record the reconstructed Tight (`2`) / TightLepVeto
(`4`) bitmask in `Particle::jetID()`.

**Fix.** Always call
`jet.SetjetID((Jet_passJetIdTight ? 2 : 0) | (Jet_passJetIdTightLepVeto ? 4 : 0));`
for all Run 3 jets while leaving the ID filter cuts at `:5260-5261` unchanged.

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice `era_test.sh`
regression diff vs `master@9745bce3`: **13/13 files EXACT MATCH** (0 diffs across UL,
2022, 2023BPix, 2024, 2025, 2026).

## P1-2 (`A5`): Initialize Data `weight2` and 72 new LepSF weights to `1`

**Root cause.** `src/ReducedNtuple.cc:2269-2449` only computed `m_weight2` and the 72 new
lepton scale-factor branches inside `if(!AnalysisBase<Base>::IsData())`, leaving them
uninitialized (zero/stale) for Data events.

**Effect.** Data ntuples (including `--slim` outputs) stored `0`/uninitialized values for
`weight2` and all 72 new LepSF branches instead of `1`.

**Fix.** Set `m_weight2 = 1;` in the `else` (Data) branch after `m_weight = 1;`, and move
the 72 new LepSF getter assignments immediately after the `if/else` block (all 24 getters
return `1.` immediately when `IsData()`).

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice regression diff
vs `A3`: **12/13 files EXACT MATCH** (all MC/signal identical); `Run3_23BPix_Data` changes
on exactly **73/397 branches** (`weight2` + 72 new LepSF weights, all `0 -> 1`; verified
106/106 weight/SF branches equal `1.0`).

## P1-3 (`A7`): Guard gen-jet index and parton flavour on `m_IsData`

**Root cause.** `src/AnalysisBase.cc` read MC-only branches unconditionally in both jet
builders: `Jet_genJetIdx[j]` (UL `:4381`, Run 3 `:5150`) to fill the JER gen match, and
`Jet_partonFlavour[i]` (UL `:4474`, Run 3 `:5279`) for `jet.SetPDGID`. Data NanoAOD has
neither branch, so these reads return whatever is left in the member arrays.

**Effect.** On Data, `Flavor_jet` and the JER gen-match inputs come from unread memory.
They are zero today only because the arrays happen to be zero-initialised; nothing
guarantees it.

**Fix.** `const int genIdx = m_IsData ? -1 : Jet_genJetIdx[j];` and
`jet.SetPDGID(m_IsData ? 0 : Jet_partonFlavour[i]);` in both the UL and Run 3 builders.
`Jet_partonFlavour` stays the flavour source; switching to `Jet_hadronFlavour` is out of
scope here.

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice regression diff
vs `A5`: **13/13 files EXACT MATCH**. `Run3_23BPix_Data`: `Flavor_jet` is `0` for all 6
jets (it was already `0`, so the only change is that the value no longer depends on
unread memory).

## P1-4 (`A8+D8`): Enable UL 2018 L1 prefiring weights and guard Data/FastSim/missing branch

**Root cause.** `src/AnalysisBase.cc:4175-4181` (`AnalysisBase<NANOULBase>::GetPrefireWeight`)
short-circuited `if(m_year >= 2018) return 1.;` (disabling UL18 muon L1 prefiring weights)
while failing to guard Data, FastSim, or missing `L1PreFiringWeight_*` branches in UL16/UL17.

**Effect.** UL18 FullSim MC always received `PrefireWeight* = 1`, whereas UL Data and
FastSim samples without `L1PreFiringWeight_*` read unread member floats.

**Fix.** Replace `if(m_year >= 2018) return 1.;` with
`if(IsData() || IsFastSim() || !b_L1PreFiringWeight_Nom) return 1.;`.

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice regression diff
vs `A7`: **12/13 files EXACT MATCH** (UL16, UL17, and all Run 3 slices identical); only
`Summer20UL18_106X` changes, and only on `PrefireWeight`, `PrefireWeight_up`,
`PrefireWeight_down` across all 7 analysis trees with identical entry counts (nominal
`n=32`: 28/32 events move off `1`, mean `0.996666`, min `0.990580`). Extra UL18 SMS
FastSim slice (lacking `L1PreFiringWeight_Nom`): all 14 entries have `PrefireWeight* = 1.0`.

## P1-5 (`A10`): Bounds-check `GenPart` mother/daughter indices in Cascades and LSP helpers

**Root cause.** Four `GenPart` traversal helpers in `src/AnalysisBase.cc` accessed
`GenPart_pdgId` without validating indices or updating the loop condition:
- `GetGenCascadesDecayMode` (`:1980-1994`) dereferenced `GenPart_pdgId[GenIndex]` without
  checking `0 <= GenIndex < N`, and never refreshed `momPDGID` inside the `while` loop
  after stepping `mom = GenPart_genPartIdxMother[mom]`.
- `GetGenCascadesIndex` (`:2020`) checked `mom > 0` instead of `mom >= 0`, skipping a
  valid mother at index `0`.
- `GetGenCascadesTree` (`:2040`) indexed `GenPart_pdgId[SlepSneu1st]` without guarding
  `SlepSneu1st < 0 || SlepSneu2nd < 0`.
- `GetLSPParents` (`:2228`) indexed `GenPart_pdgId[mom]` when `mom == -1` (or `>= N`).

**Effect.** Out-of-bounds reads (UB) on `GenPart_pdgId[-1]` in `GetLSPParents` and
Cascades helpers, stale `momPDGID` in decay-mode walks, and missed index-0 mothers.

**Fix.** Add `0 <= GenIndex < N` guard and in-loop `momPDGID` refresh in
`GetGenCascadesDecayMode` (preserving `else D2PDGID = ...`), change `mom > 0` to
`mom >= 0` in `GetGenCascadesIndex`, guard `SlepSneu1st < 0 || SlepSneu2nd < 0` in
`GetGenCascadesTree`, and push `0` when `mom < 0 || mom >= N` in `GetLSPParents`.

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice regression diff
vs `A8+D8`: **13/13 files EXACT MATCH** (including `Run3_Cascades_Central`,
`Run3_Cascades_Private`, `Run3_SMS_Central`, `Run3_SMS_Private`).

## P1-6 (`A12`): Bind NanoAODv15 `PFMET_*`, zero legacy `Tau_idDeepTau2017v2p1*`, and complete `ClearEvent()`

**Root cause.**
- NanoAODv15 renamed `MET_pt`/`MET_phi` to `PFMET_pt`/`PFMET_phi` and removed
  `Tau_idDeepTau2017v2p1VS{e,jet,mu}`, leaving `AnalysisBase<NANORun3>::GetAltMET()`
  (`src/AnalysisBase.cc:5332-5337`) reading unread `MET_pt`/`MET_phi` and `GetTaus()`
  reading uninitialized `Tau_idDeepTau2017v2p1*` arrays.
- `NANORun3::ClearEvent()` (`include/NANORun3.hh:5236-5248`) only cleared a subset of
  `HLT_*` flags (with two duplicates), and `NANOULBase::ClearEvent()`
  (`include/NANOULBase.hh:5148`) was empty, leaving `MET_*`, `LHE_HT*`, `L1PreFiringWeight_*`,
  and missing `HLT_*` branches uninitialized or stale across files/events.

**Effect.** NanoAODv15 (2024/2025/2026) ntuples wrote `0`/uninitialized values for
`altMET` and `altMET_phi`, and files missing optional `HLT_*`/`LHE_HT*`/`L1PreFiringWeight_*`
branches risked reading uninitialized or stale member values.

**Fix.**
- `include/NANORun3.hh`: declare and bind `PFMET_phi` and `PFMET_pt` (`Float_t` +
  `TBranch*` + `SetBranchAddress`), zero `Tau_idDeepTau2017v2p1VS{e,jet,mu}` once in
  `NANORun3::Init()`, and reset `MET_{pt,phi}`, `PFMET_{pt,phi}`, `LHE_HT{,Incoming}`,
  all 25 Run 3 read `HLT_*` flags (removing duplicates), plus the 4 legacy `HLT_PFHT*`
  flags in `NANORun3::ClearEvent()`.
- `include/NANOULBase.hh`: reset `L1PreFiringWeight_{Nom,Up,Dn} = 1.f`, `MET_{pt,phi}`,
  `LHE_HT{,Incoming}`, and all 35 UL read `HLT_*` flags in `NANOULBase::ClearEvent()`.
- `src/AnalysisBase.cc:5332-5337`: use `PFMET_pt`/`PFMET_phi` in
  `AnalysisBase<NANORun3>::GetAltMET()` when `m_NanoV15` is true.

**Verification.** `make clean && make cmssw -j 8`: 0 errors, 0 warnings (clean rebuild
required because `Makefile` does not track `NANORun3.hh` layout dependencies for
`ReducedNtuple.o`/`NtupleBase.o`). `tests/audit/check_header_vs_file.py`: **0 TYPE / 0
COUNT mismatches** for `NANORun3.hh` on v12 (`23BPix MC`), v15 (`2024 MC`), and v15
(`2026 Data`) (`1709` declared branches) and for `NANOULBase.hh` on UL18 MC. Full
13-slice regression diff vs `A10`: **11/13 files EXACT MATCH** (all UL, v12 MC/signal,
and Data identical); only `Summer24_130X` (nominal `n=4`) and `Summer25_130X` (nominal
`n=15`) change, and strictly on `altMET` (`0 -> 189.625`, max `292.6`/`460.5`) and
`altMET_phi` (`0 -> 2.34668`) across all 7 analysis trees.

## P1-7 (`A14`): Replace fixed-size CLI/list `char[]` buffers with `std::string` + `GetArg`

**Root cause.** `src/MakeReducedNtuple_NANO.C:36-56` and `:95-134` parsed 21 CLI arguments
into fixed `char[400]` stack arrays using unbounded `sscanf(..., "%s", ...)`, and
`:162-194` read `-ilist` entries via `char Buffer[500]` / `char MyRootFile[2000]`.

**Effect.** Any CLI argument >= 400 characters (e.g. long XRootD/EOS paths or dataset
names) or list line >= 500 characters caused stack buffer overflow (UB / crash).

**Fix.** Extract `GetArg`, `ParseMakeReducedNtupleArgs`, and `ReadFileList` into
`include/MakeReducedNtupleCLI.hh` using `std::string`, `std::getline`, and
`std::istringstream`; update `src/MakeReducedNtuple_NANO.C` to use them and pass `.c_str()`
at `opendir`, `new TChain`, and `buildChain` call sites. Add standalone ASan+UBSan unit
test `tests/audit/test_a14_cli_args.cc`.

**Verification.**
- Red -> Green ASan+UBSan on `MakeReducedNtuple_NANO.C` with a 460-char `-ifile=`:
  unpatched fails with `AddressSanitizer: stack-buffer-overflow (WRITE of size 461 in
  __interceptor_sscanf)`; patched runs with 0 sanitizer errors.
- `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_a14_cli_args`: `PASS`
  (verifies >400-char `-ifile`/`-ofile`/`-json`/`-dataset`, >2000-char `-ilist` line,
  exact `key=` prefix matching, and flag handling).
- `make cmssw -j 8`: 0 errors, 0 warnings.
- Full 13-slice regression diff vs `A12`: **13/13 files EXACT MATCH**.

## P1-8 (`A15`): Reset stale RJR ISR scalars, guard finite `PTISR`/`RISR`, and preserve `L_Cand::m_hemi`

**Root cause.**
- `ReducedNtuple::ClearVariables()` (`src/ReducedNtuple.cc:931`) did not reset `m_MISR`,
  `m_PISR`, `m_PTISR`, `m_RISR`, `m_RISRT`, or `m_leadSjet_Pt45`. When an event had
  `Njet_ISR == 0`, those scalars stayed equal to the previous event's values and could
  pass the `m_PTISR`/`m_RISR` selection cuts (`:1538-1543`). Furthermore, `NaN` values
  for `m_PTISR`/`m_RISR` compare false against `< 95.` / `< 0.69` / `> 1.01` and slipped
  past the cuts.
- `L_Cand` copy constructor (`src/L_Cand.cc:127-130`) and `operator=` (`:143-151`) copied
  `m_hemi` before calling `init(...)`, which unconditionally overwrote `m_hemi = false`.

**Effect.** Events with `Njet_ISR == 0` leaked into reduced ntuples with stale ISR
kinematics from the preceding event, and copying `L_Cand` silently cleared `m_hemi`.

**Fix.**
- Reset `m_MISR = m_PISR = m_PTISR = m_RISR = m_RISRT = 0.; m_leadSjet_Pt45 = false;` in
  `ReducedNtuple::ClearVariables()` (leaving `m_EventFilter`, `m_PassesJVM`, and
  `m_PrefireWeight*` untouched).
- Guard `if(!std::isfinite(m_PTISR) || !std::isfinite(m_RISR)) return;` immediately
  before the existing `master` selection cuts (`95 / 0.69 / 1.01 / 245 / 195`, untouched).
- Assign `m_hemi = other.m_hemi;` after `init(...)` in both `L_Cand::L_Cand(const L_Cand&)`
  and `L_Cand::operator=`.

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice regression diff
vs `A14`: **13/13 files EXACT MATCH** (0 `Njet_ISR == 0` events were present in these 13
small `era_test.sh` slices; across all `1,121` surviving entries, 0 have `Njet_ISR == 0`
and 0 have non-finite `PTISR`/`RISR`). All `master` selection cuts (`95 / 0.69 / 1.01 /
245 / 195`) are preserved untouched.

## P1-9 (`F1`): Parse GRL with `nlohmann::json`, merge `*.txt`+`*.json` to `GRL_JSON.json`, update scripts

**Root cause.**
- `src/JSONTool.cc:97-137` used ad-hoc single-line string slicing (`getline`, `find("[[")`,
  `sscanf`), which hung/exhausted memory on multi-line JSON files such as the 2026 golden
  JSON (`Cert_Collisions2026_401624_403937_golden.json`).
- `scripts/condor_submit_nano_connect_ntuples.py:465-467` concatenated only
  `json/GoodRunList/*.txt` (excluding `*.json`) via shell `cat`+`tr` into malformed
  multi-object `GRL_JSON.txt`.

**Effect.** All 2026 Data runs were excluded from the merged GRL (yielding 0 certified
events in `Run2026A`), and any multi-line CMS golden JSON crashed/hung `JSONTool::BuildMap`.

**Fix.**
- `src/JSONTool.cc`: replace ad-hoc string parsing with `nlohmann::json::parse(ifile)`
  and populate `lumi_blocks` for each valid `[lumi_beg, lumi_end]` with `lumi_beg <= lumi_end`.
- `scripts/condor_submit_nano_connect_ntuples.py`: merge all `json/GoodRunList/*.txt` and
  `*.json` files into a single valid JSON object written to `config/GRL_JSON.json`
  (`JSON = "./config/GRL_JSON.json"`).
- Update all `GRL_JSON.txt` references to `GRL_JSON.json` in
  `scripts/local_test_commands/era_test.sh` (15 occurrences) and
  `scripts/local_test_commands/cascades_{10,20,40}.sh` (1 each).
- Add Red -> Green ASan+UBSan unit test `tests/audit/test_f1_grl_json.cc`.

**Verification.**
- Red -> Green ASan+UBSan (`tests/audit/run.sh test_f1_grl_json`):
  - **RED** (unpatched `src/JSONTool.cc`): fails with `AddressSanitizer: allocator is out
    of memory` (infinite loop on multi-line 2026 JSON), exit 1.
  - **GREEN** (patched): `PASS` with exact certified lumi counts `1,443,218` (`<=2025`
    `*.txt`) + `64,150` (`2026` `*.json`) = `1,507,368` total (plus boundary/uncertified
    run checks); `test_jsontool_block`: `PASS`.
- Full end-to-end `bash scripts/local_test_commands/era_test.sh` (`make clean && make
  cmssw -j 8`: 0 errors, 0 warnings): **12/13 slices EXACT MATCH** vs `A15`; `Run2026A`
  Data now passes GRL at `event = 0` and immediately reaches `JecConfig::requireYear: year
  "2026" not found for jet kind AK4` (confirming 2026 GRL certification works and exposing
  the `F2` 2026 JME gap fixed in the next commit).

## P1-10 (`F2`): Add 2026 Data JEC configuration and year flags

**Root cause.** `data/JME/JecConfigAK4.json` had no `"2026"` entry, and
`include/JecApplication.hh:18-35` omitted `"2026"` from `hasPhiDependentL2`,
`requiresRunBasedResidual`, and `usesPuppiMet`. Once `F1` enabled 2026 GRL certification,
2026 Data jobs aborted at the first certified event with
`JecConfig::requireYear: year "2026" not found for jet kind AK4`.

**Effect.** 2026 Data could not be processed once GRL-certified events were admitted.

**Fix.**
- `include/JecApplication.hh:18-35`: add `"2026"` to `hasPhiDependentL2`,
  `requiresRunBasedResidual`, and `usesPuppiMet`.
- `data/JME/JecConfigAK4.json`: add `"2026"` block pointing to
  `/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-26Prompt-Summer24-NanoAODv15/latest/jet_jerc.json.gz`
  with `ApplyOnData -> JesNominal -> Era2026All` using
  `Summer24Prompt26_V1_DATA_{L1FastJet,L2Relative,L2L3Residual}_AK4PFPuppi`.

**Verification.** `make cmssw -j 8` (after rebuilding `JecApplication.o`, `JMETool.o`,
`AnalysisBase.o`, `ReducedNtuple.o`): 0 errors, 0 warnings. Full 13-slice regression diff
vs `F1`: **12/13 files EXACT MATCH**, and `Run2026A` Data (`Summer26_130X`) now succeeds
with **1 certified event** in `KUAnalysis` (`run=401733`, `lumi=301`, `event=472416135`,
5 jets; `Summer24Prompt26_V1_DATA_L2L3Residual_AK4PFPuppi` is non-unit on 5/5 jets, range
`0.979731..1.026470`, mean `1.004693`; leading jet `raw_pt=89.24 GeV -> PT_jet[0]=101.30 GeV`).

## P1-11 (`F5` / `RN-06`): Pass quantized `0.01 * Q_MP` to `GetXsec_SMS`

**Root cause.** `src/AnalysisBase.cc:2204` (`AnalysisBase<Base>::GetSampleIndex`) cached
the cross section for tree `SMS_<Q_MP>_<Q_MC>` using the first event's unquantized `MP`
(`m_XsecTool.GetXsec_SMS(m_DataSet, MP, m_IsRun3)`) rather than the tree's quantized mass
`0.01 * Q_MP`, making the lookup depend on event ordering whenever `MP` differed from the
quantized grid mass.

**Effect.** For SMS samples whose first event in a mass bin had a slightly shifted `MP`,
the entire `SMS_<Q_MP>_<Q_MC>` tree inherited that event's cross section instead of the
quantized mass point's cross section.

**Fix.** Pass `0.01 * Q_MP` (`Q_MP` is stored in units of `0.01 GeV`) to
`m_XsecTool.GetXsec_SMS` at `src/AnalysisBase.cc:2204`. Cascades (`GetXsec_SMS_code` at
`:2174` and `GetXsec_Cascades` at `:2183`) are left untouched.

**Verification.** `make cmssw -j 8`: 0 errors, 0 warnings. Full 13-slice regression diff
vs `F2`: **13/13 files EXACT MATCH**. `sms_xsec_table.py` across all 17 populated nominal
mass points in `Run3_SMS_Central` (`MP = 200..500 GeV`): 17/17 exact match (`0.0000%`
diff, confirming `0.01 * Q_MP` preserves exact GeV grid values while removing event-order
dependence).
## P1-12 (`F1` review follow-up): Fail loudly on bad GRL JSON, guard duplicate runs, use unique temp paths

**Root cause.** Follow-up to Phase 1 review of `F1` (`5c68e978`):
- `JSONTool::BuildMap` previously printed to `std::cout` and returned on open/parse failure,
  leaving `m_block == nullptr` and silently failing every `IsGood(run, lumi)` check instead
  of aborting the job.
- `scripts/condor_submit_nano_connect_ntuples.py` merged GRL files by extending existing
  run lists when a run appeared in multiple files, which could violate `block::IsGood`'s
  non-overlapping range invariant.
- `tests/audit/test_f1_grl_json.cc` wrote to fixed `/tmp/test_f1_grl_*.json` paths and did
  not test failure cases.

**Fix.**
- `src/JSONTool.cc`: include `<stdexcept>` and throw `std::runtime_error` in
  `JSONTool::BuildMap` when the file cannot be opened, JSON parsing fails, or the parsed
  JSON is not a non-empty object (`!grl.is_object() || grl.empty()`).
- `scripts/condor_submit_nano_connect_ntuples.py`: track run provenance during GRL merge
  and raise `ValueError` if any run number appears in more than one GRL file.
- `tests/audit/test_f1_grl_json.cc`: use an `mkdtemp`-backed RAII `TempDir` with automatic
  cleanup and add assertions that old-style multi-object `GRL_JSON.txt`, missing files,
  empty `{}` objects, and non-object `[]` inputs throw `std::runtime_error`.

**Verification.**
- `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_f1_grl_json`: `PASS`
  (`lumis_2025=1443218 lumis_2026=64150 lumis_all=1507368`, plus all 4 error-path checks).
- `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_jsontool_block`: `PASS`.
- `python3 -m py_compile scripts/condor_submit_nano_connect_ntuples.py`: exit 0.
## P1-13 (`A14`, `A12`, `F5` review follow-up): Extend `A14` CLI helper to all executables, branch-presence `PFMET` check + mixed-chain tau reset, `F5` snap warning

**Root cause.** Follow-up nits from Phase 1 review:
- `A14`: `src/MakeEventCount_NANO.C` and `src/MakeHistograms.C` still used fixed
  `char[400]` CLI arrays, `sscanf("%s", ...)`, and fixed `Buffer[500]` / `MyRootFile[2000]`
  list-reading buffers, and `tests/audit/test_a14_cli_args.cc` used a fixed `/tmp/...` path.
- `A12`: `AnalysisBase<NANORun3>::GetAltMET()` gated `PFMET_pt`/`PFMET_phi` on `m_NanoV15`
  instead of branch presence (`b_PFMET_pt && b_PFMET_phi`), and a mixed NanoAODv12 -> v15
  `TChain` could carry stale `Tau_idDeepTau2017v2p1{VSe,VSjet,VSmu}` entries from a v12
  event into subsequent v15 events.
- `F5`: if an unbranched SMS sample had `MP` snapped onto the 25 GeV grid by `QuantizeMass`,
  there was no runtime warning surfacing the snap.

**Fix.**
- `src/MakeEventCount_NANO.C` & `src/MakeHistograms.C`: include `MakeReducedNtupleCLI.hh`,
  replace all fixed `char[400]` CLI buffers and `sscanf("%s", ...)` with `std::string` +
  `GetArg`, replace `Buffer[500]` / `MyRootFile[2000]` list parsing with `ReadFileList`,
  close `DIR*` after `DO_FOLDER` scan, and pass `.c_str()` to C/ROOT APIs.
- `tests/audit/test_a14_cli_args.cc`: replace fixed `/tmp/test_a14_long.list` with an
  `mkdtemp`-backed RAII `TempDir` with automatic cleanup.
- `include/NANORun3.hh` & `src/AnalysisBase.cc`: initialize `nTau(0)`, `b_PFMET_phi(nullptr)`,
  `b_PFMET_pt(nullptr)` in `NANORun3::NANORun3` and `NANORun3::Init()`; switch
  `AnalysisBase<NANORun3>::GetAltMET()` to check `if (b_PFMET_pt && b_PFMET_phi)` directly;
  in `NANORun3::ClearEvent()`, zero the previous event's `min(nTau, kNanoArrayCapacity)`
  slots of `Tau_idDeepTau2017v2p1{VSe,VSjet,VSmu}` and reset `nTau = 0` while preserving
  the one-time full `Init()` zeroing.
- `src/AnalysisBase.cc` (`GetSampleIndex`, SMS branch): emit a one-time warning to
  `std::cerr` if `std::abs(MP - 0.01 * Q_MP) > 1.0` GeV. Cascades `:2176`/`:2185` untouched.

**Verification.**
- `make clean && make cmssw -j 8`: 0 errors, 0 warnings; all 3 executables
  (`MakeReducedNtuple_NANO.x`, `MakeEventCount_NANO.x`, `MakeHistograms.x`) built cleanly.
- `bash tests/audit/syntax_check.sh`: 0 errors.
- `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh`: **7/7 PASS**.
- `python3 tests/audit/check_header_vs_file.py` on Run 3 v12 MC, v15 MC, v15 2026 Data
  (`NANORun3.hh`: 1709 declared branches) and UL18 MC (`NANOULBase.hh`: 1680 declared
  branches): **0 TYPE/COUNT mismatches**.
- `condor_submit_nano_connect_ntuples.py` dryrun (`Summer26_130X_Data_local.list`): succeeds
  with duplicate-run guard (`runs=2971`, `total_lumis=1507368`).
- Targeted 5-slice `uproot_diff.py` vs
  `/ospool/cms-user/zflowers/audit_tests/runs/phase1_p1-ub-run3-2026/`: **5/5 IDENTICAL**
  (`Run3_24_MC` 8 trees, `Run3_25_MC` 8 trees, `Run3_26_Data` 2 trees, `Run3_23BPix_MC`
  8 trees, `Run3_SMS_Central` 435 trees).


---

# Phase 2A — JME & MET (`fix/p2a-jme-met_B1-B2-B3-B4-B8-B5-B6-B7-B9-B10-B11`)

## P2A-1 (`B1`): Add Run 3 unclustered MET shift instead of overwriting re-corrected MET

**Root cause.** `AnalysisBase<NANORun3>::GetJetsMET` (`src/AnalysisBase.cc:5316-5324` on
`master@606cbe41`) overwrote the re-corrected Type-1 `MET` with `dUncl`
(`PuppiMET_{pt,phi}Unclustered{Up,Down}`), discarding all re-applied JEC/JER corrections
and diverging from the UL implementation (`src/AnalysisBase.cc:4506-4510`).

**Fix.** Compute `nanoNom` from `(PuppiMET_pt, 0., PuppiMET_phi)` and apply
`MET += dUncl - nanoNom;` so only the unclustered energy shift is added to re-corrected MET.

**Expected output delta.** Only Run 3 MC `METUncer_UnClust_{up,down}` trees change.
Nominal, Data, UL, and all other systematic trees: zero diff.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings); `tests/audit/syntax_check.sh src/AnalysisBase.cc` (0 errors).

## P2A-2 (`B2`): Direct 2-arg JER `ScaleFactor` lookup and additive `SFUncertainty`

**Root cause.** `JecApplication::Applier::jerFactor` (`src/JecApplication.cc:165-189` on
`master@606cbe41`) attempted a 3-arg/2-arg variation-axis lookup that threw and caught a C++
exception on every MC jet in all 10 configured eras (CVMFS verified all 10 eras `2016Pre`–`2025`,
plus `2026` MC keys, take `[JetEta, JetPt]` with no variation axis), and applied
`SFUncertainty` multiplicatively (`sf * (1 +- sfUnc)`) instead of additively (`sf +- sfUnc`).

**Fix.** Remove `try/catch` and call `(*ctx_.jer.scaleFactor)->evaluate({ jAfterJes.eta, jAfterJes.pt })`
directly. For `"up"`/`"down"`, evaluate `(*ctx_.jer.sfUncertainty)->evaluate({ jAfterJes.eta, jAfterJes.pt })`
and compute `sf + sfUnc` / `std::max(0.0, sf - sfUnc)`, throwing `std::runtime_error` if
`sfUncertainty` is not configured when a variation is requested.

**Expected output delta.** Nominal MC trees and all Data trees: zero diff (eliminates per-jet
exception overhead). Only `JERUncer_*` up/down systematic trees change.

**Verification.** `make cmssw -j 8` (0 errors, 0 warnings); `tests/audit/syntax_check.sh src/JecApplication.cc`
(0 errors); `test_b2_b4_jer` B2 assertions transition Red -> Green.

## P2A-3 (`B3+B4+B8`): Single shared JER draw, EE horn protection, and post-JEC/JER pT cut

**Root cause.**
- `B3`: `GetJetsMET` and `JecApplication::Applier::correctedMet` drew independent JER
  factors (and jets failing ID/eta cuts skipped the jet-loop draw), breaking jet-MET
  coherence.
- `B4`: Unmatched low-pT jets in the EE horn (`2.5 < |eta| < 3.0`, `pT < 50 GeV`) were
  stochastically smeared, inflating Type-1 MET tails up to `|eta| < 5`.
- `B8`: `NANOULBase::GetJetsMET` (`src/AnalysisBase.cc:4465`) and `!forJVM` in
  `NANORun3::GetJetsMET` (`src/AnalysisBase.cc:5233`) applied the `15 GeV` cut on
  pre-correction `Jet_pt[i]` instead of post-JEC/JER `jet.Pt()`.

**Fix.**
- `include/JecApplication.hh` & `src/JecApplication.cc`: add `double jerFactor{-1.0}` to
  `JetForMet`, reuse `v.jerFactor` when `> 0` in `Applier::correctedMet`, and return `1.0`
  in `Applier::jerFactor` for `!matched && jAfterJes.pt < 50.0 && absEta > 2.5 && absEta < 3.0`.
- `src/AnalysisBase.cc`: in both `NANOULBase::GetJetsMET` and `NANORun3::GetJetsMET`,
  compute `sJer` right after JES systematic and before any `continue`, store it in
  `jetsForMet[i].jerFactor`, and move the `jet.Pt() < 15.` cut post-JEC/JER.
- `tests/audit/run.sh` & `tests/audit/test_b2_b4_jer.cc`: add `// NEEDS: correctionlib`
  support and ASan+UBSan regression coverage for `B2`, `B3`, `B4`, `B6`.

**Expected output delta.** MET changes in every MC tree (single consistent JER draw + EE
horn rule); Data unchanged except rare jets crossing 15 GeV after JEC (`B8`).

**Verification.** Clean build `make clean && make cmssw -j 8` (required due to
`include/JecApplication.hh` layout change; 0 errors, 0 new warnings);
`tests/audit/syntax_check.sh src/JecApplication.cc src/JMETool.cc src/AnalysisBase.cc`;
`ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_b2_b4_jer` (Red 7 failures ->
Green PASS); external Python `correctionlib 2.2.2` parity check across all 10 MC eras
(`2016Pre`–`2025`, 330 evaluations, `< 1e-12`).

## P2A-4 (`B5`): Scale jet mass by nominal and systematic JES factors

**Root cause.** `NANOULBase::GetJetsMET` and `NANORun3::GetJetsMET` (`src/AnalysisBase.cc`)
scaled jet `pT` by `jesNominal` and `jesSystFactor` while leaving jet mass unscaled,
distorting `M / pT` relative to NanoAOD.

**Fix.** Scale `mass` by `jesNominal` and `jet.M()` by `jesSystFactor` in both
`NANOULBase::GetJetsMET` and `NANORun3::GetJetsMET` (matching JER, which already scales
`jet.M() * sJer`).

**Expected output delta.** Small shifts in RJR mass variables in Data and MC across all
eras; isolated in its own commit so it never masks other diffs.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

## P2A-5 (`B6`): Remove 32-bit `static_cast<int>` truncation of `RunNum` and `EventNum` in `GetJetsMET`

**Root cause.** `NANOULBase::GetJetsMET` and `NANORun3::GetJetsMET` (`src/AnalysisBase.cc`)
truncated `GetRunNum()` and `GetEventNum()` via `static_cast<int>(...)` before storing into
`long long` locals.

**Fix.** Remove `static_cast<int>` so `RunNum` and `EventNum` preserve 64-bit values in
both `GetJetsMET` overloads. `JecApplication.cc:217` intentionally keeps
`static_cast<int>(jer.event)` because CMSSW `correctionlib 2.2.2` `correction::Variable::Type`
is `std::variant<int, double, std::string>` (no `int64_t` alternative), preserving exact
JER RNG seed bit-pattern.

**Expected output delta.** Strict zero diff across all slices.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

## P2A-6 (`B7`): Gate UL jet ID cut in `NANOULBase::GetJetsMET` with `id > 0`

**Root cause.** `NANOULBase::GetJetsMET` (`src/AnalysisBase.cc:4475`) unconditionally
applied the TightLepVeto-like jet ID cut regardless of the `id` argument, even when
called with `id = -1` for `Jets_noID`, making `Jets_noID == Jets` and
`EventFlag_FailJetID` always `false` in UL.

**Fix.** Gate the UL jet ID cut with `id > 0 && (...)`, matching `NANORun3::GetJetsMET`
semantics (`id <= 0` skips jet ID, `id = 3` applies the full cut).

**Expected output delta.** UL `EventFlag_FailJetID`, `EventFlag_JetInHEM*`, and
`HT_eta{5,3,24}` (no-ID) branches can now differ when a jet fails ID; analysis `Jets`
(`id = 3`) and Run 3 slices: zero diff.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

## P2A-7 (`B9`): Jet Veto Map `phi` clamp and PF-muon cleaning

**Root cause.** `JvmApplication::VetoChecker::passMinimalSelection` (`include/JvmApplication.hh:53`)
rejected jets with `|phi| > 3.1415926` as outside the veto map instead of clamping into
`[-kMaxPhiInMap, kMaxPhiInMap]`, and `AnalysisBase::PassesJVM` (`src/AnalysisBase.cc:484-495`)
did not exclude jets overlapping a PF muon (`dR < 0.2`) per CMS JME JVM guidelines.

**Fix.** Remove the `|phi| > kMaxPhiInMap` early return in `JvmApplication.hh`, clamp `j.phi`
with `std::clamp(j.phi, -kMaxPhiInMap, std::nextafter(kMaxPhiInMap, 0.0))` in `insideVeto`, and skip jets within
`dR < 0.2` of any `Muon_isPFcand` muon in `PassesJVM` (guarded with `if constexpr`). Add
ASan+UBSan regression test `tests/audit/test_b9_jvm_phi.cc`.

**Expected output delta.** Only Run 3 `PassesJVM` branch changes (mostly `false -> true`
when a veto-region jet overlaps a PF muon; rare `true -> false` for `|phi| in (3.1415926, pi]`).
UL slices: zero diff.

**Verification.** Clean build `make clean && make cmssw -j 8` (required due to
`include/JvmApplication.hh` edit; 0 errors, 0 new warnings);
`ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_b9_jvm_phi` (Red -> Green PASS).

## P2A-8 (`B10`): Fix `FastSimEventVeto` (`Jet_chHEF` and capture `RemoveOverlap`)

**Root cause.** `AnalysisBase::FastSimEventVeto` (`src/AnalysisBase.cc:1530-1560`) checked
`Jet_chEmEF` instead of `Jet_chHEF` (charged hadron energy fraction) and discarded the
return value of `const` method `jets.RemoveOverlap(GenJets, 0.3)`.

**Fix.** Switch `Jet_chEmEF` to `Jet_chHEF` in both the `if constexpr` guard and body, and
assign `jets = jets.RemoveOverlap(GenJets, 0.3);`.

**Expected output delta.** Only `FastSimEventVeto` branch changes (moves from mostly
`false` to mostly `true`).

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

## P2A-9 (`B11`): Preserve heaviest flavor in `Particle::Merge` and evaluate b-tag SFs on pre-merge jets

**Root cause.** `Particle::Merge` (`src/Particle.cc:366-376`) kept only `*this` PDGID when
merging two jets, dropping heavy flavor (`|PDGID| == 5` or `4`) whenever a heavy-flavor jet
was merged into a light jet; and `ReducedNtuple` (`src/ReducedNtuple.cc:2264-2269`) evaluated
all 6 `GetBtagSFWeight` calls on post-`BinaryMerge` `Jets` instead of physical pre-merge jets.

**Fix.** Update `Particle::Merge` to preserve the heaviest flavor (`|PDGID| == 5 > 4 > light`)
and save `const ParticleList BtagJets = Jets.PtEtaCut(20., 2.4);` before `BinaryMerge` in
`src/ReducedNtuple.cc`, passing `BtagJets` to all 6 `GetBtagSFWeight` calls. Note that `Nbjet`
still counts merged jets while b-tag SFs are evaluated per physical pre-merge jet. Add
ASan+UBSan regression test `tests/audit/test_b11_particle_merge.cc`.

**Expected output delta.** Only MC events where `Leptons.size() + Jets.size() > 13` (where
`BinaryMerge` actually merges jets) change (`Flavor_jet`, `Btag*SFweight*`).

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings);
`ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_b11_particle_merge` (Red -> Green PASS).

## P2B-1 (`D2`): Switch `Jet_partonFlavour` to `Jet_hadronFlavour` and emit correlated + uncorrelated BTV SF branches

**Root cause.** `AnalysisBase::GetJetsMET` (`src/AnalysisBase.cc:3797, 4510, 5317`) and
`DefineFlavorCol` (`:768, 784, 800`) assigned jet flavor from `Jet_partonFlavour` instead
of `Jet_hadronFlavour` (the BTV POG standard for b-tagging SFs, especially for gluon
splitting). In addition, `GetBtagSFWeight` (`:4211-4221, 4952-4962`) only evaluated
`up_correlated`/`down_correlated`, omitting the era-uncorrelated BTV SF variations.

**Fix.** Switch `GetJetsMET` (`SUSYNANOBase`, `NANOULBase`, `NANORun3`) and `DefineFlavorCol`
to `Jet_hadronFlavour` (using `static_cast<int>` and `RVec<unsigned char>` for `NANORun3`
where `Jet_hadronFlavour` is `UChar_t`). Add `bool uncorrelated = false` to
`GetBtagSFWeight`, selecting `up_uncorrelated`/`down_uncorrelated` when `uncorrelated` is
true (verified present across all 10 CVMFS `btagging.json.gz` eras `2016preVFP`–`2025`).
Keep existing `Btag{HF,LF}SFweight{,_up,_down}` branches as correlated for backward
compatibility and add 4 new branches `Btag{HF,LF}SFweight_uncorr_{up,down}` in
`ReducedNtuple` (evaluated on pre-merge `BtagJets`; set to `1` on Data).

**Expected output delta.** Data existing branches unchanged; 4 new `_uncorr_{up,down}`
branches identically `1.0`. MC `Flavor_jet` now takes hadron-flavor values `{0, 4, 5}` only
(no `1–3` or `21`), `Btag{HF,LF}SFweight*` shifts on flavor-reassigned jets, and the 4 new
`_uncorr_{up,down}` branches are populated.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings across all 3
executables); `bash tests/audit/syntax_check.sh`.

## P2B-2 (`D3`): Fix `BuildHistograms` (JEC/ID/OR/`hadronFlavour`) and `BtagSFTool` (bin clamping, caching, ownership, throw on open failure)

**Root cause.** (1) `AnalysisBase::BuildHistograms` (`src/AnalysisBase.cc:805-915`)
discarded the JEC/JER-corrected, ID-filtered jets from `GetJetsMET`, looping instead over
raw `Jet_pt`, `Jet_eta`, and `Jet_partonFlavour` without lepton overlap removal and
duplicating the 2024+ `UParTAK4` branch check. (2) `BtagSFTool::EFF` (`src/BtagSFTool.cc:62-65`)
did not clamp `pT`/`eta`, so jets with `pT > 1000 GeV` read the overflow bin (`EFF = 0`,
collapsing event b-tag SF weight to `1.0`). (3) `BtagSFTool::SetEfficiencies` (`:70-130`)
reopened `BtagEff.root` on every call (6-10x per SMS event/syst), leaked the `TFile*`, left
`TEfficiency` objects attached to the file directory, and silently returned on failed open.

**Fix.** (1) In `BuildHistograms`, capture `ParticleList jets = GetJetsMET(met, 3);`, apply
`jets = jets.RemoveOverlap(leptons, 0.2).PtEtaCut(20., 2.4);`, and fill unweighted 2D
`(pT, signed eta)` histograms using `jets[j].PDGID()` (hadronFlavour from `D2`) and
`jets[j].BtagID() >= kMedium` (keeping fills unweighted so negative `genWeight` cannot
break `TEfficiency::CheckConsistency`, and preserving signed `eta` in `[-2.4, 2.4]`).
(2) In `BtagSFTool::EFF`, clamp `pT` and signed `eta` to `[BinCenter(1), BinCenter(Nbins)]`.
(3) In `BtagSFTool::SetEfficiencies`, cache `m_effKey = rootfile + "|" + dataset_filetag`,
detach `TEfficiency` objects via `SetDirectory(nullptr)`, manage `TFile` with
`std::unique_ptr<TFile>`, and throw `std::runtime_error` on failed open. Add ASan+UBSan
regression test `tests/audit/test_d3_btagsftool.cc`. Note: full 245-dataset 2024/2025
Condor `BtagEff` map regeneration (`root/BtagSF/Summer24_130X_HISTS`, `Summer25_130X_HISTS`)
is deferred to run once after all Phase 1-2 code fixes (including `C3`) land.

**Expected output delta.** High-`pT` (>1000 GeV) jet MC events no longer collapse to
`Btag{HF,LF}SFweight == 1.0`; SMS/Cascades runs avoid repeated `BtagEff.root` opens;
`MakeHistograms.x` produces JEC/ID/OR/hadronFlavour-consistent `BtagEff` maps.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings across all 3
executables); `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_d3_btagsftool`
(Red -> Green PASS); local `MakeHistograms.x` smoke test on 2024 MC and 2025 MC verifying
every `num <= den` bin, zero `Inconsistent` warnings, and `BtagSFTool` load + closure check.

---

### C2 — Fix `LowPtElectron` barrel crack boundary typo (`1.442` -> `1.4442`)

**Root cause.** `NANOULBase::GetLowPtElectrons` (`src/AnalysisBase.cc:4689,4694`) and
`NANORun3::GetLowPtElectrons` (`src/AnalysisBase.cc:5505,5510`) checked `absEta < 1.442`
instead of `1.4442` for the outer barrel ID bin, misclassifying low-pT electrons in
`1.442 <= |eta| < 1.4442` as `kBronze`.

**Fix.** Replace `absEta < 1.442` with `absEta < 1.4442` at all four sites in
`src/AnalysisBase.cc`.

**Expected output delta.** Only low-pT electrons with `1.442 <= |eta| < 1.4442` change
quality (`kBronze` -> `kSilver`/`kGold`).

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### C4 — Use supercluster `eta_SC` for electron ECAL crack and endcap cuts

**Root cause.** `SUSYNANOBase::GetElectrons`, `NANOULBase::{GetElectrons,GetLowPtElectrons}`,
and `NANORun3::{GetElectrons,GetLowPtElectrons}` applied the `|eta| > 2.5`,
`pT < 10 && |eta| > 1.4442`, and ECAL transition crack `[1.4442, 1.566]` vetoes using track
`eta` instead of supercluster `|eta + deltaEtaSC|`.

**Fix.** Compute `const double absEtaSC = std::fabs(*_eta[i] + *_deltaEtaSC[i])` in all five
methods and use `absEtaSC` for the ECAL crack and endcap cuts, while keeping track `eta` for
`SetPtEtaPhiM` and SF/LowPt ID binning.

**Expected output delta.** Gained/lost electrons occur only near `|eta| = 1.4442`, `1.566`, or `2.5`.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### C3 — Add cross-collection lepton overlap removal in `GetSelectedLeptons`

**Root cause.** `AnalysisBase<Base>::GetSelectedLeptons` returned `electrons` and
`lowPtElectrons` without removing overlaps against `muons` (`dR < 0.05`) or `electrons`
(`dR < 0.1` for low-pT electrons), allowing double-counted leptons in both `ReducedNtuple`
and `BuildHistograms`.

**Fix.** Apply `.RemoveOverlap(muons, 0.05)` to `electrons` and
`.RemoveOverlap(muons, 0.05).RemoveOverlap(electrons, 0.1)` to `lowPtElectrons` in
`AnalysisBase<Base>::GetSelectedLeptons` (removing any overlapping electron regardless of
muon quality, including `Bronze` muons).

**Expected output delta.** Overlapping electrons (`dR(e, mu) < 0.05`) and low-pT electrons
(`dR(lowPtE, mu) < 0.05` or `dR(lowPtE, e) < 0.1`) are removed consistently across ntuples
and histograms.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### C7a — Fix FastSim MET trigger efficiency (`eff_data^2/eff_bkg` -> `eff_data` with MC band)

**Root cause.** `NANOULBase::GetMETTriggerSFWeight` and `NANORun3::GetMETTriggerSFWeight`
multiplied `Get_EFF_JSON(...) * Get_SF_JSON(...)` for FastSim, yielding `eff_data^2 / eff_bkg`
instead of `eff_data`. Because data curves in `Fit_Parameters.json` carry no `"bands"`,
`Get_EFF_JSON(..., updown)` alone would also have zero uncertainty.

**Fix.** For FastSim, return `std::min(1., Get_EFF_JSON(..., 0) * rel)` where
`rel = (sf0 > 0.) ? Get_SF_JSON(..., updown) / sf0 : 1.` preserves the relative MC band
while evaluating nominal at `eff_data` and capping variations at `1.0`.

**Expected output delta.** FullSim zero diff; FastSim nominal equals `eff_data`, with
non-zero `_up`/`_down` variations capped at `1.0`.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### C8 — Exempt Run 3 FastSim from `Flag_globalSuperTightHalo2016Filter`

**Root cause.** `AnalysisBase<NANORun3>::PassEventFilter` unconditionally required
`Flag_globalSuperTightHalo2016Filter`, unlike `SUSYNANOBase` and `NANOULBase` which exempt
FastSim per CMS MET filter recommendations.

**Fix.** Replace `Flag_globalSuperTightHalo2016Filter &&` with
`(IsFastSim() || Flag_globalSuperTightHalo2016Filter) &&` in `NANORun3::PassEventFilter`.

**Expected output delta.** Only Run 3 FastSim `EventFilter` changes (`false` -> `true`);
Data and FullSim have zero diff.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### C9 — Switch UL and Run 3 dilepton/trilepton triggers to unprescaled HLT paths

**Root cause.** Several trigger getters in `NANOULBase` and `NANORun3` used prescaled HLT
paths (`HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL` in 2016, `HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL`
in 2016H/2017/2018/Run 3), omitted the 2016B–G non-`_DZ` `e-mu` paths, returned `true`
unconditionally for `GetDiMuEleLowPTtrigger` in 2016–2017, or used
`HLT_TripleMu_5_3_3_DZ_Mass3p8` in 2016 (absent in 2016 MC and 2016B–G data).

**Fix.**
- `NANOULBase::GetDoubleElectrontrigger`: use `_DZ` only in 2016; non-`_DZ` in 2017/2018.
- `NANOULBase::GetDoubleMuontrigger`: run-gate non-`_DZ` to `GetRunNum() < 280919` in 2016
  Data (`|| _DZ`); run-gate plain `_DZ` to `GetRunNum() < 299368` in 2017 Data
  (`|| _DZ_Mass8 || _DZ_Mass3p8`); use `_DZ_Mass3p8` in 2018.
- `NANOULBase::GetDiMuEleLowPTtrigger`: `return (m_year == 2018) && HLT_DiMu4_Ele9_CaloIdL_TrackIdL_DZ_Mass3p8;`.
- `NANOULBase::GetEMu{,Mu,E}trigger`: in 2016, run-gate non-`_DZ` to `GetRunNum() < 280919`
  on Data (`|| _DZ`); keep `_DZ` only in 2017/2018.
- `NANOULBase::GetTripleMuonLowPTtrigger`: return `false` for `m_year == 2016` (no
  unprescaled low-pT TripleMuon path existed in 2016 MC or 2016B–G data).
- `NANORun3::GetDoubleMuontrigger`: `HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass3p8 || HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass8`.

**Expected output delta.** Prescaled dilepton triggers no longer fire; 2016B–G `e-mu` and
2017B `DoubleMuon` efficiencies are recovered; 2016–2017 `DiMuEleLowPT` and 2016
`TripleMuonLowPT` no longer spuriously pass.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### C10 — Use `PV_npvsGood` in `GetNPV` and `double` precision in `GetPV`

**Root cause.** `AnalysisBase<Base>::GetNPV` returned `nOtherPV + 1` instead of
`PV_npvsGood`, and `AnalysisBase<Base>::GetPV` truncated `PV_chi2`, `PV_ndof`, `PV_x`,
`PV_y`, and `PV_z` to `int` (dropping vertices with `4.0 < PV_ndof < 5.0` and quantizing
PV coordinates).

**Fix.** Prefer `PV_npvsGood` via `if constexpr` in `GetNPV()`; use `const double` for PV
quantities and `if(PV_ndof <= 4.)` in `GetPV(bool& good)`.

**Expected output delta.** `NPV` reflects `PV_npvsGood`; `PV` coordinates retain full
floating-point precision and vertices with `4.0 < PV_ndof < 5.0` pass.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings); `bash tests/audit/syntax_check.sh src/AnalysisBase.cc`.

### D9 — LHE Scale & PDF Weights (Hessian Quadrature, `alpha_s` Split, `LHEScaleWeight[4]` Norm, 8-Entry Safety)

**Root cause.** `GetMuFWeight` and `GetMuRWeight` indexed 9-entry `LHEScaleWeight` without
guarding `nLHEScaleWeight == 8` vs `9` or normalizing by `LHEScaleWeight[4]`.
`LHETool::GetWeight` inferred replica vs Hessian from `nPDFWeights == 101` alone, used
population stddev instead of Hessian quadrature relative to `PDFWeights[0]`, included
`alpha_s` entries `[101, 102]` in 103-entry arrays, lacked a `mean <= 0` guard, and allowed
negative down-variations.

**Fix.**
- `AnalysisBase::GetMuFWeight` & `GetMuRWeight`: return `1.` for `updown == 0`; guard
  `n != 8 && n != 9`; normalize by `nom = (n == 9) ? LHEScaleWeight[4] : 1.` (guarding
  `!(nom > 0.)`); use indices `5/3` (9-entry) or `4/3` (8-entry) for MuF and `7/1`
  (9-entry) or `6/1` (8-entry) for MuR.
- `AnalysisBase::GetPDFWeight`: inspect `b_LHEPdfWeight->GetTitle()` (cached per title in
  `m_pdfTitleCache`/`m_pdfIsHessian`) and query `LHAPDF::lookupPDF` / `getPDFSet().errorType()`
  under `#ifdef _CMSSW_` to pass explicit `isHessian` to `LHETool::GetWeight`.
- `LHETool::GetWeight`: add `bool isHessian = true`; use Hessian quadrature relative to
  `PDFWeights[0]` excluding `alpha_s` entries `101/102` when `size == 103`; sort `[1..100]`
  for replica sets; guard `!(mean > 0.)`; floor down-variations at `0.0`.

**Expected output delta.** Accurate Hessian PDF uncertainties (excluding `alpha_s`),
safe 8-entry/normalized scale variations, and no negative or NaN/Inf PDF weights.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings);
`ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_d9_lhe_weights` (RED -> GREEN).

### D10 — Gen / Cascades / Tau / RJR Sub-Bugs

**Root cause.** Multiple gen-level, encoding, matching, and ntuple-booking bugs:
`CascadesTreeEncoder::Decode` bit-shifts did not invert `Encode`; `GetGenSUSYNBosons`
omitted `abs(momPDGID)` for antiparticle sparticles; `GetLepSource` missed Higgs (`25`)
and prompt-photon (`22` with `isPrompt`) mothers while `GetGenElectrons`/`GetGenMuons`
overwrote `momStatus == 23` breaks and mishandled out-of-bounds mother indices; jet/lepton
gen-matching wrote stale loop indices; disabled RJR trees overwrote `m_MVa`/`m_MVb`;
`MX2a/b_BoostT_LEP` double-swapped on `BSideIsA`; and `decayModePNet_tau` was never booked.

**Fix.**
- `src/CascadesTreeEncoder.cc`: fix `Decode` bit masks/shifts to invert `Encode`.
- `src/AnalysisBase.cc`: use `abs(momPDGID)` in `GetGenSUSYNBosons`; fix `momStatus == 23`
  and out-of-bounds breaks plus `GenPart_statusFlags & 1` prompt-mother check in
  `GetGenElectrons` and `GetGenMuons`.
- `include/Leptonic.hh` & `src/Leptonic.cc`: add `bool isPromptMother = false` to
  `GetLepSource` and classify Higgs (`25`) and prompt photons (`22 && isPromptMother`) as `kSignal`.
- `src/ReducedNtuple.cc`: fix `index = g` and post-loop `genmatch_jet`/`genmatch` writes;
  swap `m_MVa_JET_ISR`/`m_MVb_JET_ISR` and `m_MVa_JET`/`m_MVb_JET` instead of `m_MVa`/`m_MVb`;
  delete duplicate `BSideIsA` swap on `MX2a/b_BoostT_LEP`; book `decayModePNet_tau`.

**Expected output delta.** Exact `CascadesTreeEncoder` round-trip, accurate gen-lepton
source classification and jet/lepton matching indices, uncorrupted `MVa/b` and
`MX2a/b_BoostT_LEP`, and populated `decayModePNet_tau` branch.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings);
`ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_d10_cascades_and_lepsource` (RED -> GREEN).

### D4 — Fix 2016 `preVFP`/`postVFP` FullSim Electron LepSF Era Swap

**Root cause.** `AnalysisBase::AddLepSF` mapped `m_IsAPV` to `"postVFP"` and `!m_IsAPV`
to `"preVFP"` for 2016, inverting the 2016APV (`preVFP`) and 2016 (`postVFP`) electron SF tables.

**Fix.** Set `lep_era = m_IsAPV ? "preVFP" : "postVFP";` for `m_year == 2016` in `src/AnalysisBase.cc`.

**Expected output delta.** 2016 and 2016APV FullSim electron LepSF branches use the correct
VFP era tables; muon and FastSim branches are unchanged.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### D5 — Assign Lepton `SourceID` Before LepSF Evaluation & Keep `kTau` as Signal

**Root cause.** `ReducedNtuple.cc` passed `Electrons`/`LowPtElectrons`/`Muons` to all LepSF
getters before `SourceID` was assigned (leaving every lepton at default `kSignal = 0`), while
all 32 LepSF getters in `AnalysisBase.cc` skipped `SourceID() > 0` (which would drop `kTau = 1`).

**Fix.**
- `src/ReducedNtuple.cc`: compute `GenMuons`/`GenElectrons`/`GenLeptons` immediately after
  `GetSelectedLeptons`, run flavor-checked `nearestGen` (`|PDGID|` match, `dR < 0.1`) in-place
  on `Electrons`, `LowPtElectrons`, and `Muons` before forming `Leptons`, and reuse `nearestGen`
  when filling `m_Index_lep`/`genmatch`/`m_SourceID_lep`.
- `src/AnalysisBase.cc`: update all 24 Cascades/FastSim getters and 8 legacy Run 2 getters
  from `SourceID() > 0` to `SourceID() > kTau`.

**Expected output delta.** Prompt and tau-decay leptons retain LepSFs; non-prompt/HF/fake
leptons (`SourceID > 1`) no longer receive prompt LepSFs.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### D6 — Floor FastSim (and FullSim) LepSF Down-Variations at `0.0`

**Root cause.** In low-statistics FastSim bins where `err > SF`, `SF += updown * err`
produced negative `*_fs_weight_down` event weights.

**Fix.**
- `src/AnalysisBase.cc`: replace `SF += updown * ...;` with `SF = std::max(0., SF + updown * ...);`
  across all 12 FastSim and 12 FullSim Cascades LepSF getters (no upper caps added; 5-era
  FastSim table cloning unchanged).
- `tests/audit/run.sh`: add `// NEEDS: correctionlib` support.

**Expected output delta.** Zero negative `*_fs_weight_down` (or FullSim down) weights;
nominal and up variations are unchanged.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings);
`ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_d6_lepsf_floor` (PASS);
`bash tests/audit/syntax_check.sh`.

## Phase 3A — Cross-Section Tool Audit (`E1`, `E2`, `E3`)

### E1/E2/E3 (Core) — Log-Log Interpolation, Routing, XSDB Conflict Resolution, and Run 3 Signal Tables

**Root cause.**
- `src/XsecTool.cc:132-133` (`InterpolateXsec_SMS`): used semi-log interpolation, introducing +7–8% bias at 50 GeV Run 3 midpoints (e.g. 125 GeV).
- `src/XsecTool.cc:31-106` (`GetXsec_SMS`): independent `if` statements allowed `"T5"`/`"T1"` substrings to overwrite electroweakino/slepton labels; lacked `C1N2_hino_Run3`/`N1N2_hino_Run3` tables and 1505–2000 GeV `StopStop` entries.
- `src/XsecTool.cc:722-765` (`IsMCMMatchFileTag`, `ResolveXsecConflict`): ranked `"unknown"` (`3`) above `"NNLO"` (`2`), and searched for the full `m_FileTag` (including `_130X`/`_106X`) inside XSDB `MCM` strings (0/784 matches across all 13 `knowntags`).
- `src/XsecTool.cc:278-298` (`GetXsec_Higgsino`): lacked `C1C1_higgsino` routing and `+1 GeV` fallback for CMS NanoAOD `526/576 -> 525/575` GeV rounding.

**Fix.**
- `src/XsecTool.cc`: replaced semi-log formula inside `InterpolateXsec_SMS` (preserving `mass.size() != xsec.size()` runtime check) with piecewise log-log interpolation; converted `GetXsec_SMS` routing to mutually exclusive `if / else if` with double-`_Run3` guard; fixed `GetXsec_Cascades` fallback to sum `112 + 212 + 211 + 113` (while preserving all three explicit `SlepSnuCascade_*` `56.26` entries per Zach's exception); added `C1N2_hino_Run3`, `N1N2_hino_Run3`, 381-point `StopStop`, 4 Run 2 wino endpoint fixes, `C1C1_higgsino` routing, and `526/576` GeV fallback; fixed `accuracy_order` (`unknown=-1 < LO=0 < NLO=1 < NNLO=2`) and era-stripping `IsMCMMatchFileTag` with `EE`/`BPix`/`APV` collision guard.

**Expected output delta.** Signal `XSec` at off-grid mass points shifts from semi-log to log-log (up to ~7% at 125 GeV Run 3 midpoints); XSDB-loaded background datasets with conflicting entries now select highest accuracy then matching era campaign.

**Verification.** `make cmssw -j 8` (0 errors, 0 new warnings).

### E3 (Background Overrides) — 106 Cited Run 2 UL & Run 3 Background Cross-Section Overrides

**Root cause.** `src/XsecTool.cc` (`InitMap_Xsec_BKG`) and XSDB contained raw pre-BR Powheg/aMC@NLO cross sections, missing combinatorial factor-of-2 in `GluGluHToWWToLNuQQ`, LO/NLO `ttbar` era discontinuities, and missing Higgs/tW/t-channel/s-channel branching ratios.

**Fix.**
- `src/XsecTool.cc` (`InitMap_Xsec_BKG`): applied 106 cited Run 2 UL (LHCHXSWG YR4, CMS TOP WG, CMS UL XSDB) and Run 3 13.6 TeV (LHCHWG-2024-001, arXiv:2503.15043, LHCtopWG TOP++ 2.0) background cross-section overrides (all three `SlepSnuCascade_*` `56.26` entries kept unchanged).
- `tests/audit/test_xsec_tables.cc`: added ASan+UBSan regression checks for log-log interpolation, `else if` routing, Run 3 Higgsino/`StopStop`, `526/576` GeV fallback, XSDB conflict resolution, Zach `56.26` guard, and background overrides.

**Expected output delta.** Affected background datasets (`ST_tW`, `WZTo3LNu`, `ZZTo2L2Nu`, `TTJets_*`, `TTto*`, `ttH*`/`TTH*`, `GluGluH*`, `VH*`/`WplusH*`/`WminusH*`/`ZH*`, Run 3 single-top) receive updated `XSec` and `weight`.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings); `bash tests/audit/syntax_check.sh src/XsecTool.cc`; `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_xsec_tables` (PASS); full pinned XSDB diff table in `/ospool/cms-user/zflowers/audit_tests/logs/xsec_diff_phase3_3a_vs_master.tsv`.

## Phase 3B — EventCount, ctau Parsing, FilterEff Fallback, and Signed Cascade Charge (`E5`, `F3`)

### E5 — LLP `ctau` Double Parsing, Median `FilterEff` Fallback, and PrivateMC `genWeight`

**Root cause.**
- `include/NeventTool.hh`: `LLPBranchInfo::ctau` and `ParseLLPBranchName` parsed `ctau` with `std::stoi` into an `int`, truncating displaced branches such as `ctau0p10` to `0` so `InitializeLLPBranches` accepted displaced events as prompt.
- `src/NeventTool.cc`: `GetFilterEff` fell back to `1.0` whenever a lumiblock was absent from the `FilterEff` tree even for datasets present in the file, over-weighting missing lumiblocks instead of using the dataset median.
- `src/AnalysisBase.cc`: `GetEventWeight` ignored `genWeight` for PrivateMC (`1./Nevent` instead of `genWeight/Nweight`) even though all 5 `*Private*` `EventCount` ROOT files store real, non-zero `Nweight`.

**Fix.**
- `include/NeventTool.hh`: changed `LLPBranchInfo::ctau` and `ParseLLPBranchName`'s `ctau` parameter to `double`, replaced `std::stoi` with `std::stod`, and checked `if (info.ctau != 0.0) continue;` in `InitializeLLPBranches`.
- `src/NeventTool.cc`: computed the per-dataset median efficiency in `Initialize_FE` into `m_Label2FilterEff[label][-1]` (preserving `1.0` fallback for datasets absent from the `FilterEff` file) and counted/logged median fallback uses cleanly in `~NeventTool()`.
- `src/AnalysisBase.cc`: unified `GetEventWeight` so PrivateMC uses `this->genWeight / m_IndexToNweight[m_SampleIndex]`.
- `tests/audit/test_e5_llp_and_fe.cc`: added Red->Green ASan+UBSan unit test for `ctau0p10` vs `ctau0p00`, `InitializeLLPBranches`, and median vs absent-dataset `FilterEff` fallback.
- **Note (deferred input regeneration):** Code-ready only; regeneration of Higgsino LLP `EventCount` and `BtagEff` input ROOT files is deferred to a later production pass (do not mix newly generated Higgsino ntuples with old Higgsino `EventCount` files until regenerated).

**Expected output delta.** Displaced LLP branches (`ctau0p10`, etc.) are now rejected from prompt Higgsino selection; missing lumiblocks in known `FilterEff` datasets receive the dataset median efficiency instead of `1.0`; PrivateMC events use signed `genWeight / Nweight`.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings); `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh test_e5_llp_and_fe` (RED on `master@d3f0e851` -> GREEN after `E5`).

### F3 — True Chunk `NDAS` & `Nweight`, Multi-Run `EventCount` Loop, Signed Cascade Charge, and Skip Empty Trees

**Root cause.**
- `src/NtupleBase.cc` / `include/NtupleBase.hh`: `NtupleBase::WriteNtuple` never populated `Nweight` (leaving it `0.`), overwrote `NDAS = Nevent` on every mass row (breaking DAS chunk totals when prompt LLP selection filters events), wrote empty `TTree`s with `0` entries, and did not clear `m_masses` / `m_mapNevent` at the end of `WriteNtuple`.
- `src/MakeEventCount_NANO.C`: only read `chain->GetEntry(0)` from the `Runs` tree (dropping `genEventCount` / `genEventSumw` from entries `1..N-1` in multi-run/multi-file chains) and overwrote `NDAS = Nevent` in multi-mass `EventCount` fills.
- `src/AnalysisBase.cc` (`GetSampleIndex`) and `src/MakeEventCount_NANO.C`: checked `if (PDGID > 0)` after `PDGID = fabs(GenPart_pdgId[i])`, making `is_plus` unconditionally `false` (whereas `BuildHistograms` already checked the signed `pdgId`).

**Fix.**
- `include/NtupleBase.hh` & `src/NtupleBase.cc`: added `m_mapNweight`, accumulated `AnalysisBase<Base>::GetGenEventWeight()` per `(Q_MP, Q_MC, SMSFlag)`, wrote `Nweight` and preserved true chunk `NDAS` in row 0 (`NDAS = (i == 0) ? chunkNDAS : 0`, keeping `int` branch type), skipped writing empty `TTree`s (`GetEntries() > 0`), and cleared `m_masses`, `m_mapNevent`, `m_mapNweight` at the end of `WriteNtuple`.
- `src/MakeEventCount_NANO.C`: looped over all `Runs` entries (`0 .. chain->GetEntries()-1`) summing `genEventCount` and `genEventSumw`, applied row-0 `chunkNDAS` in multi-mass `EventCount` fills, and checked signed `GenPart_pdgId[i] > 0` for `is_plus`.
- `src/AnalysisBase.cc`: checked signed `this->GenPart_pdgId[i] > 0` for `is_plus` in `GetSampleIndex` (matching `BuildHistograms`).
- **Note (EventCount regeneration required before production):** Existing `root/EventCount/` files generated under the old code — specifically Higgsino LLP `EventCount` files (which included displaced `ctau` branches and overwritten `NDAS`), SlepSnuCascade `EventCount` files (which had all-negative `is_plus` codes), and any multi-run `EventCount` files produced by `MakeEventCount_NANO.x` — must be regenerated before production physics plots.

**Expected output delta.** Output `EventCount` trees now contain non-zero `Nweight`, `int32` `NDAS` summing to the true chunk DAS count across mass rows, zero empty `TTree`s in ntuples, multi-run `Runs` sums in `MakeEventCount_NANO.x`, and properly signed `is_plus` cascade codes across both `MakeEventCount_NANO.x` and `MakeReducedNtuple_NANO.x`.

**Verification.** `make clean && make cmssw -j 8` (0 errors, 0 new warnings); `bash tests/audit/syntax_check.sh`; `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (15/15 PASS); `MakeEventCount_NANO.x` smoke test into `/tmp/p3_audit/f3_smoke/`.

---

### F4: Exact CLI flag matching, `Long64_t` event loop counters, and production script fixes

- **Problem:**
  1. `include/MakeReducedNtupleCLI.hh:95-111` used `std::strncmp(..., "--sys", 5)` (and `strncmp` for other exact boolean flags), causing `--sysJES`/`--sysJER`/`--sysMET`/`--sysMMS`/`--sysEES` to also set `opts.DO_SYS = true`.
  2. `src/MakeEventCount_NANO.C:158,255-256` used `int` for `NEVENT`, `e`, and `mymod` instead of `Long64_t`.
  3. `scripts/condor_submit_nano_connect_ntuples.py` had five bugs: `sys.argv(0)` (`TypeError` on `--help` at L268); `--dry-run` wiped real `TARGET` and `OUT_DIR` folders (L416, L696, L704); `BtagEff` `hadd` glob used `extra_EC_str` and a trailing `*` instead of `extra_BTAG_str + _HISTS` (L525); `MIN_JOBS_SUB` scaling recomputed `factor` inside the loop (L682-690); and broken `f"{0}".format(...)` CSV formatting (L811).
  4. `python/CheckFiles.py:243` added `+resubmitFiles` instead of subtracting `-resubmitFiles` from the Condor job threshold.
  5. `python/new_countEvents.py:115-118,599` had an inverted `if event_count.checkInternalDASCount(...)` condition and did not handle PrivateMC (`NDAS == 0`) or LLP (`0 < Nevent <= NDAS`) files.
  6. `scripts/DO_hadd.py:130` and `scripts/DO_hadd_Meta.py:153` passed `target+str(i)` instead of `target+"_"+str(i)+".root"` to `is_target_running(...)`.
- **Fix:** Switched exact boolean CLI flags in `include/MakeReducedNtupleCLI.hh` to `std::strcmp` (including `--privateMC`); widened `NEVENT`, `e`, and `mymod` to `Long64_t` in `src/MakeEventCount_NANO.C`; fixed all five bugs in `scripts/condor_submit_nano_connect_ntuples.py` (redirecting `TARGET` to `_dryrun/` only when `TARGET` already exists so `era_test.sh` works cleanly while protecting existing targets); fixed the threshold floor in `python/CheckFiles.py`; fixed `checkInternalDASCount` and its inverted caller in `python/new_countEvents.py`; and fixed `is_target_running` arguments in `scripts/DO_hadd.py` and `scripts/DO_hadd_Meta.py`.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_a14_cli_args.cc`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `tests/audit/syntax_check.sh`; full `tests/audit/run.sh` (15/15 PASS); `py_compile` on all 5 Python scripts; `--help` usage check; `--dry-run` sentinel safety test; and `new_countEvents.py -t -d` functional test with good, truncated, and PrivateMC ROOT files.

### Phase 4 / `E4`: Remove 4 empty sample lists
- **Branch**: `fix/p4-e4-empty-lists_E4`
- **Root cause**: 4 zero-entry sample list files (`samples/NANO/Summer25_130X/GJ_Bin-PTG-100to200_TuneCP5_13p6TeV_amcatnlo-pythia8.txt`, `samples/NANO/Summer25_130X/GJ_Bin-PTG-200to400_TuneCP5_13p6TeV_amcatnlo-pythia8.txt`, `samples/NANO/Summer25_130X/GJ_Bin-PTG-400to600_TuneCP5_13p6TeV_amcatnlo-pythia8.txt`, and `samples/NANO/Lists/Additional_Lists/Autumn18_102X_SMS_FullSim_Quick.list`) had 0 active entries (empty `.txt` / all-comment `.list`) and 0 active references in `samples/NANO/Lists/`.
- **Confirmed untouched (per Zach)**: legacy `102X` `_ext` lists (0 UL/Run 3 `_ext` filenames), intentional cross-era proxy lists, and minor SM diffs (missing HToTauTau centrally, QCD).
- **Output delta**: Zero impact on any compiled binary or ntuple (`era_test.sh` unaffected).

### Phase 4 / `E4`: Remove `TZQB-ZtoLL-TtoL-CPV` EFT dataset from Run 3 SM lists
- **Branch**: `fix/p4-e4-empty-lists_E4`
- **Root cause**: `TZQB-ZtoLL-TtoL-CPV_TuneCP5_13p6TeV_madgraph-pythia8` is a BSM/EFT dataset that was inadvertently included in Run 3 SM background lists (`Summer22`–`Summer25`).
- **Fix**: Removed all 6 `samples/NANO/Summer{22,22EE,23,23BPix,24,25}_130X/TZQB-ZtoLL-TtoL-CPV_TuneCP5_13p6TeV_madgraph-pythia8.txt` files and stripped every `TZQB-ZtoLL-TtoL-CPV` reference across all Run 3 `.list` files under `samples/NANO/Lists/` (verified 0 remaining `TZQB` hits under `samples/NANO/`).
- **Output delta**: Zero impact on any compiled binary or existing `era_test.sh` slices.

---

### TRIG-01: Clamp unphysical MET trigger efficiencies at `1.0` and fix `JSON_EvalEFF` comment

- **Problem:**
  1. `src/METTriggerTool.cc` (`JSON_EvalEFF` and legacy CSV `Get_EFF`) returned raw `eff` for `updown == 0` without clamping at `1.0`. Because `Electron2__Data_DoubleElectron_2016Comb` in `csv/METTrigger/Fit_Parameters.json` has `norm > 1.0`, `Get_EFF_JSON(500, 2016, 2, 0)` returned `~1.019` and `Get_EFF_JSON(1000, 2016, 2, 0)` returned `~1.080` (unphysical efficiency `> 1.0`).
  2. The `JSON_EvalEFF` header comment at `src/METTriggerTool.cc:385` documented `CDF(x, sigma, mean+scale)` instead of the actual `CDF(x, sigma+scale, mean)` formula.
- **Fix:**
  - Added `if (eff > 1.0) eff = 1.0; // clamp un-physical efficiencies` in `JSON_EvalEFF` (before `if (updown == 0) return eff;`) and the matching `if (EFF > 1.0) EFF = 1.0;` clamp in legacy CSV `METTriggerTool::Get_EFF`. `Get_SF_JSON` (`eff_data / eff_bkg`) remains unclamped since scale factors can legitimately exceed `1.0`.
  - Fixed the `JSON_EvalEFF` comment from `mean+scale` to `sigma+scale`.
  - Added standalone ASan+UBSan regression test `tests/audit/test_trig01_met_trigger.cc`.
  - Implemented general failed-fit fallback in `METTriggerTool::BuildMapJSON` (`src/METTriggerTool.cc`, leaving `csv/METTrigger/Fit_Parameters.json` untouched): when the selected `fit` corresponds to a fit whose `status != "SUCCESSFUL"` while the alternate fit (`fGauss` or `fDGauss`) has `status == "SUCCESSFUL"`, `BuildMapJSON` overrides `(norm, sigma, mean, scale, weight)` from the successful fit's `parameters` (resolving `Electron0__Data_DoubleMuon_2018`, `Electron0__bkg_2018`, `Electron0__bkg_2025`, and `Electron2__Data_SingleElectron_2023BPix`). Extended `tests/audit/test_trig01_met_trigger.cc` to verify monotonicity and `[0, 1]` bounds across all 42 active `(Nele, year, isData)` curves.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_trig01_met_trigger.cc`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `bash tests/audit/syntax_check.sh`; full `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (16/16 PASS); `tests/audit/check_header_vs_file.py` (0 mismatches); 13-slice `era_test.sh` + `uproot_diff.py` vs `phase3_p3c-prod-scripts`.

## Phase 4C — Run 2 UL Electron VID Bitmap Check (`C1`)

### C1 — Enable `minus_iso_hoe` VID Bitmap Check for Run 2 UL Electrons

- **Problem:** `AnalysisBase::minus_iso_hoe` (`src/AnalysisBase.cc:1270`) returned `true` unconditionally whenever `!m_IsRun3`, bypassing the 8 non-Iso/non-H/E cut-based electron VID checks for all Run 2 UL eras (`UL16APV`, `UL16`, `UL17`, `UL18`), even though Run 2 UL NanoAODv9 stores the identical 10-cut 3-bit-per-cut `Electron_vidNestedWPBitmap` layout verified on UL18 NanoAODv9 (shifts `0`: `MinPtCut`, `3`: `GsfEleSCEtaMultiRangeCut`, `6`: `GsfEleDEtaInSeedCut`, `9`: `GsfEleDPhiInCut`, `12`: `GsfEleFull5x5SigmaIEtaIEtaCut`, `15`: `GsfEleHadronicOverEMEnergyScaledCut` [skipped], `18`: `GsfEleEInverseMinusPInverseCut`, `21`: `GsfEleRelPFIsoScaledCut` [skipped], `24`: `GsfEleConversionVetoCut`, `27`: `GsfEleMissingHitsCut`).
- **Fix:** Extracted the pure inline helper `ElectronVIDHelper::minus_iso_hoe` in `include/ElectronVIDHelper.hh`, called directly from `AnalysisBase::minus_iso_hoe`, and tightened the early-return guard from `if (!m_IsRun3) return true;` to `if (!isRun3 && !isUL) return true; // pre-UL only`. Added Red->Green ASan+UBSan unit test `tests/audit/test_c1_minus_iso_hoe.cc` covering pre-UL bypass, Run 2 UL enforcement of all 8 non-Iso/non-H/E shifts (while ignoring shifts `15` and `21`), and Run 3 parity.
- **Affected eras & expected physics delta:** Only Run 2 UL (`UL16APV`, `UL16`, `UL17`, `UL18`) is affected; pre-UL (bypassed) and all Run 3 eras (`2022`–`2026`, already enforced) are bit-identical. In Run 2 UL, electrons failing the non-Iso/non-H/E VID cuts at `threshold=2` (Bronze/Silver baseline) are rejected, and electrons failing `threshold=4` are demoted from Gold to Silver/Bronze, tightening electron ID quality and reducing fake/mis-ID electrons.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_c1_minus_iso_hoe.cc`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `bash tests/audit/syntax_check.sh`; full `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (16/16 PASS); `check_header_vs_file.py`; 13-slice `era_test.sh` + `uproot_diff.py` confirming 10/10 Run 3 slices bit-identical; `plot_lepton_id_eff.py` UL vs Run 3 diagnostics.

---

## Phase 5 / `A1.1` — 2026 MC JES + JER Configuration (`fix/jme-a1-2026-jerc`)

- **Problem:** `data/JME/JecConfigAK4.json` wired 2026 Data JES (`Era2026All`, `Summer24Prompt26_V1_DATA_*`) but omitted the `"ApplyOnMC"` block under `"2026"`, causing `Applier::McAK4(..., "2026")` and MC JES/JER uncertainty lookups to throw.
- **Fix:** Added the complete `"ApplyOnMC"` block under `"2026"` in `data/JME/JecConfigAK4.json` mirroring `"2025"` 1-to-1 against `/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-26Prompt-Summer24-NanoAODv15/latest/jet_jerc.json.gz`:
  - `JesNominal`: `Summer24Prompt26_V1_MC_{L1FastJet,L2Relative}_AK4PFPuppi`
  - `JerNominal`: `Summer24Prompt26_RunBD_JRV1_MC_{PtResolution,ScaleFactor,SFUncertainty}_AK4PFPuppi` (`Run2026C` is low-PU with 0 runs in the 2026 Golden JSON; `RunBD_JRV1` per JME contact)
  - `JesUncertaintySet`: 27 `Full` sources (`_2026`), 11 `Reduced` (`Regrouped_*_2026_AK4PFPuppi`), and 1 `Total` (`Summer24Prompt26_V1_MC_Total_AK4PFPuppi`)
  - `JerUncertaintySet`: 6 `Full` bins (`CMS_res_j_*_2026`) and 1 `Total` (`CMS_res_j_2026`)
  - Added standalone ASan+UBSan regression test `tests/audit/test_a1_2026_jerc.cc` verifying 2026 Data IOV parity (`Run2026A == Run2026B != Run2026D`), 2025 Data IOV parity (`Run2025B == Run2025C`), and 2026 MC JES/JER nominal + uncertainties + EE-horn rule.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_a1_2026_jerc.cc`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `bash tests/audit/syntax_check.sh`; full `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (18/18 PASS); `tests/audit/check_header_vs_file.py` (0 mismatches); 13-slice `era_test.sh` + `uproot_diff.py` vs `baseline_master_b7a2160a` (0 diffs across all 13 slices).

---
## Phase 5 — JME Contact Feedback

### A3 — Apply Run 2 UL Jet-Level Veto Maps and Add `KUAnalysis_NoJVM` Tree

- **Problem:** Run 2 UL (`year < 2019 && m_IsUL`) did not load or apply CMS jet veto maps (`AddJMEFolder` only configured JVM for `m_year >= 2022`), and `data/JME/JvmConfig.json` referenced `"jetvetomap_hot"` instead of the recommended `"jetvetomap"` key for `2016Pre`, `2016Post`, `2017`, and `2018`. Per JME contact feedback, Run 2 should apply jet veto maps at the **jet level** (vetoing individual jets rather than the whole event).
- **Fix:**
  - Updated `data/JME/JvmConfig.json` Run 2 UL (`2016Pre`, `2016Post`, `2017`, `2018`) `"jvmKeyName"` from `"jetvetomap_hot"` to `"jetvetomap"`.
  - Updated `AnalysisBase::AddJMEFolder` (`src/AnalysisBase.cc`) to load and configure JVM for `m_year >= 2022 || (m_year < 2019 && m_IsUL)` (and guarded `AddJVMFile` against empty paths); kept `PassesJVM()` returning `true` for `m_year < 2022` so Run 2 never vetoes events.
  - Applied Run 2 UL jet-level veto inside `AnalysisBase<NANOULBase>::GetJetsMET` (`src/AnalysisBase.cc`) after post-JEC/JER pT/ID selection (leaving `jetsForMet`/MET completely untouched), matching the CMS JME JVM jet definition (`dR(jet, PF muon) >= 0.2` using `Muon_isPFcand`, `JMETool::JetInJVM(pt, eta, phi, jetId, chEmEF, neEmEF)`), skipped when `CurrentSystematic().IsNoJVM()`.
  - Added single-sided `Systematic::NoJVM()` (`include/Systematics.hh`, `src/Systematics.cc`: `!IsUp() && !IsDown()`, `TreeName("KUAnalysis") == "KUAnalysis_NoJVM"`, excluded from generic `GetTreeSystematics()`).
  - Updated `NtupleBase::WriteNtuple` (`src/NtupleBase.cc`) to automatically register `Systematic::NoJVM()` for all 106X UL jobs (`m_year < 2019 && m_IsUL`, with or without `--sys`, Data or MC) and initialize `KUAnalysis_NoJVM` with `tree_is_sys = false` so its branch schema matches `KUAnalysis` (including `PT_jet`, `Eta_jet`, `Phi_jet` under `--slim`).
  - Added Red->Green ASan+UBSan regression test `tests/audit/test_a3_run2_jvm.cc`.
- **Affected eras & expected physics delta:** All 10 Run 3 slices (`2022`–`2026`) are 100% bit-identical with no `KUAnalysis_NoJVM` tree. All Run 2 UL slices (`UL16`, `UL17`, `UL18`) now write both `KUAnalysis` (Run 2 jet-level JVM applied) and `KUAnalysis_NoJVM` (100% bit-identical to pre-A3 `master@b7a2160a` `KUAnalysis`), with MET unaffected on common events.

---

## Phase 5 / JME Feedback — Run 2 UL CHS Pileup Jet ID (`A4`)

### A4 — Apply Run 2 UL Loose Pileup Jet ID, `PUJetID_eff` Method 1a Scale Factors, and `KUAnalysis_NoPUID` Tree

- **Problem:** Run 2 UL (`UL16APV`, `UL16`, `UL17`, `UL18`) AK4 CHS jets with `pT < 50 GeV` did not apply the JMAR Loose Pileup Jet ID (`Jet_puId`) or compute the corresponding `PUJetID_eff` Method 1a efficiency scale factors.
- **Fix:**
  - Added pure inline helper `include/PuidHelper.hh`:
    - `PassesRun2ULPuId(year, puId, pt, wp)`: jets with `pT >= 50 GeV` always pass; decodes the empirically verified NanoAODv9 bitmask (`2016`: bit 0 = L, bit 1 = M, bit 2 = T; `2017`/`2018`: bit 2 = L, bit 1 = M, bit 0 = T).
    - `Method1aJetFactor(passes, sf, mcEff)`: Method 1a per-jet factor (`SF` for passing jets; `max(0.0, 1.0 - SF * mcEff) / (1.0 - mcEff)` for failing jets with `1.0 - mcEff <= 1e-9` guard).
    - `JmarJsonPathForYear(jmeFolder, year, isAPV)`: resolves `<jmeFolder>/Run2-{2016preVFP,2016postVFP,2017,2018}-UL-NanoAODv9/latest/jmar.json.gz`.
  - Extended `JMETool` (`SetupPUJetID`, `IsPUJetIDEnabled`, `GetPUJetIDSF`) to load `PUJetID_eff` from CVMFS `jmar.json.gz` via the existing `-jme` path, strictly guarding against the `pt < 20`, `pt >= 50`, and `|eta| >= 5.0` padding bins (returning `1.0`).
  - Applied Loose PU Jet ID in `AnalysisBase<NANOULBase>::GetJetsMET` strictly for Run 2 UL (`m_year < 2019 && m_IsUL`), Data and FullSim MC (`!m_IsFastSim`), leaving Type-1 MET (`jetsForMet`), FastSim, pre-UL 102X, and Run 3 untouched. Recorded baseline-ID jet candidates per event so `AnalysisBase::GetPUJetIDSFWeight` evaluates Method 1a on gen-matched (`Jet_genJetIdx >= 0`) jets in `20 <= pT < 50`, `|eta| <= 2.4` after Jet–Lepton OR (`dR >= 0.2`).
  - Added output branches `PUJetIDSFweight`, `PUJetIDSFweight_up`, `PUJetIDSFweight_down` to `ReducedNtuple` (initialized to `1.0`; equal to `1.0` on Data, FastSim, Run 3, pre-UL, and `KUAnalysis_NoPUID`; `m_weight` untouched).
  - Added single-sided `Systematic::NoPUID()` (`IsNoPUID()`, `TreeName("KUAnalysis") == "KUAnalysis_NoPUID"`, excluded from `GetTreeSystematics()`) and auto-registered it in `NtupleBase::WriteNtuple` strictly for `m_year < 2019 && m_IsUL && !IsFastSim()` (skipping FastSim where PUID is inactive) (`tree_is_sys = false`, no `EventCount` double-counting).
  - Added Red->Green ASan+UBSan regression test `tests/audit/test_a4_run2_puid.cc`.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_a4_run2_puid.cc`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `bash tests/audit/syntax_check.sh`; full `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (18/18 PASS); `tests/audit/check_header_vs_file.py`; 13-slice `era_test.sh` + `uproot_diff.py` + dedicated A4 `KUAnalysis` vs `KUAnalysis_NoPUID` vs baseline & FastSim checks.

---

### A5 — Official Run 2 UL FastSim MC-Truth JECs (`Summer20FastSimUL{16,17,18}_V1_MC`) & `*_FullSimJEC` Comparison Tree

- **Problem:** Run 2 UL 106X FastSim (`m_year < 2019 && m_IsUL && m_IsFastSim`) previously applied FullSim `Summer19UL*_MC` AK4PFchs JECs via `JecApplication` for both reco jets and Type-1 MET propagation, instead of the official Run 2 UL FastSim MC-truth JECs from `cms-jet/JECDatabase` PR #215 (`Summer20FastSimUL{16,17,18}_V1_MC`).
- **Fix:**
  - Vendored the 6 official `.txt` payloads (`L1FastJet` & `L2Relative` for `AK4PFchs`) under `data/JME/Summer20FastSimUL{16,17,18}_V1_MC/` (with `Summer20FastSimUL16_V1_MC` shared across `UL16APV`/`2016Pre` and `UL16`/`2016Post`).
  - Added header-only parser/evaluator `include/FastSimJecHelper.hh` with exact sequential evaluation `L1FastJet(eta, raw_pt, area, rho)` -> `L2Relative(eta, raw_pt * L1)` and CMSSW `SimpleJetCorrector` variable/domain clamping, integrated into `JMETool` (`LoadFastSimJEC`, `HasFastSimJEC`, `GetFastSimL1Factor`, `GetFastSimL2Factor`, `GetFastSimJESFactor`).
  - Added optional per-jet `l1FactorOverride` / `l2FactorOverride` in `JecApplication::JetForMet` and `Applier::correctedMet` so Type-1 MET propagation uses FastSim `L1FastJet` & `L2Relative` consistently with reco jets while retaining FullSim UL JES uncertainties and FullSim UL JER.
  - Added single-sided `Systematic::FullSimJEC()` (`IsFullSimJEC()`, `!IsUp() && !IsDown()`, `TreeName("KUAnalysis") == "KUAnalysis_FullSimJEC"`, excluded from `SystematicsTool::GetTreeSystematics()`), auto-registered in `NtupleBase::WriteNtuple` strictly for `m_year < 2019 && m_IsUL && m_IsFastSim` (with or without `--sys`, `tree_is_sys = false`, no `EventCount` double-counting), where `AnalysisBase<NANOULBase>::GetJetsMET` reverts both jets and Type-1 MET to FullSim `Summer19UL*_MC` JECs.
  - Updated `AnalysisBase::AddJECFile` / `AddJMEFolder` to resolve `Summer20FastSimUL{16,17,18}_V1_MC` relative to `-jec` config dir (with fallbacks to `-jme` and `data/JME`), and updated `scripts/condor_submit_nano_connect_{ntuples,histograms}.py` to bundle the 3 FastSim JEC directories into `config.tgz`.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_a5_fastsim_jec.cc`; CMSSW `FactorizedJetCorrector` numerical parity check across UL16/UL17/UL18 grid (`max_rel_diff < 1e-5`); `make clean && make cmssw -j 8` (0 errors, 0 warnings); `syntax_check.sh` + `py_compile`; full `tests/audit/run.sh`; `check_header_vs_file.py`; 13-slice `era_test.sh` + `uproot_diff.py` null control (13/13 EXACT MATCH vs `baseline_master_b7a2160a`); dedicated 106X UL18/UL16APV FastSim SMS & 130X Run 3 FastSim SMS verification.

---

### B2 — Include `CorrT1METJet` in Type-1 MET Propagation (106X & 130X) (`fix/jme-b2-corrt1metjet`)

- **Problem:** Both `AnalysisBase<NANOULBase>::GetJetsMET` (106X CHS) and `AnalysisBase<NANORun3>::GetJetsMET` (130X PUPPI) populated `jetsForMet` exclusively from `Jet_*`, omitting the low-pT `CorrT1METJet_*` collection that crosses the 15 GeV Type-1 MET threshold after JEC/JER propagation.
- **Fix:**
  - Bound optional NanoAODv15 `CorrT1METJet_EmEF` conditionally via `fChain->GetBranch("CorrT1METJet_EmEF")` in `include/NANORun3.hh` (zero warnings on NanoAODv12 `2022`/`2023`; enforces `EmEF < 0.9` on NanoAODv15 `2024`/`2025`/`2026`).
  - Added `if (ptRawMinusMuon <= 0.0) continue;` guard in `JecApplication::Applier::correctedMet` (`src/JecApplication.cc`) to protect `correctionlib` against muon-dominated low-pT jets.
  - Appended `CorrT1METJet_*` (after `0..nAk4Jets-1` to preserve reco-jet `jerFactor` index alignment) to `jetsForMet`/`jersForMet` in both `AnalysisBase<NANOULBase>::GetJetsMET` (with FastSim L1/L2 overrides when `useFastSimJec` is active) and `AnalysisBase<NANORun3>::GetJetsMET`, matching MC `CorrT1METJet` to the closest `GenJet` within `dR < 0.2` for hybrid JER propagation.
  - Added Red->Green ASan+UBSan regression test `tests/audit/test_b2_corrt1metjet.cc`.
- **Checks:** Red->Green ASan+UBSan `tests/audit/test_b2_corrt1metjet.cc`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `bash tests/audit/syntax_check.sh`; `check_header_vs_file.py` (0 TYPE / 0 COUNT mismatches on UL18, UL16APV, Summer22, Summer24); full `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (22/22 PASS); 13-slice `era_test.sh` + UL18/Summer24 FastSim + MET physics diagnostics vs `baseline_master_94e5ff05`.

---

### B3 — Add Single-Pass `MET_NoJER` and `MET_NoJER_phi` Branches (`fix/jme-b3-b4-met-nojer-ecalcalib`)

- **Problem:** `ReducedNtuple` stored only JER-propagated Type-1 `MET` / `MET_phi`, preventing direct JME closure comparisons of pre-JER vs. post-JER MET propagation on MC.
- **Fix:**
  - Extended `JecApplication::Applier::correctedMet` and `JMETool::GetCorrectedMET` with an optional trailing `TLorentzVector* metNoJerOut = nullptr` parameter that accumulates the pre-JER Type-1 MET (`ptCorrNoJer > 15.0`, `|eta| < 5.2`, `emEF < 0.9`, subtracting `ptCorrNoJer - ptCorrL1`) in a single pass over `jetsForMet` with zero extra `correctionlib` calls.
  - Stored `m_MET_NoJER` in `AnalysisBase` (`GetMETNoJER()`), propagating identical `METUncer_UnClust` and `METUncer_GenMET` shifts, guarding `NANORun3::GetJetsMET` with `if (!forJVM)` so the Run 3 JVM pass never overwrites `m_MET_NoJER`, and setting `m_MET_NoJER = MET` in legacy `SUSYNANOBase`.
  - Branched `MET_NoJER` and `MET_NoJER_phi` unconditionally alongside `MET` / `MET_phi` in `ReducedNtuple` (both `--slim` and non-slim, nominal and sys trees).
  - Added Red->Green ASan+UBSan regression test `tests/audit/test_b3_met_nojer.cc`.

---

### B4 & A3×B7 — Factor `Flag_ecalBadCalibFilter` into Standalone Branch + `id > 0` Guard on Run 2 UL JVM (`fix/jme-b3-b4-met-nojer-ecalcalib`)

- **Problem:** `Flag_ecalBadCalibFilter` was hardcoded inside `EventFilter` for 2017–2018 and Run 3 (preventing independent downstream toggling per JME recommendations), and A3's Run 2 UL jet-level veto map ran on `id == 0` (`Jets_noID`), masking 2018 `hem1516` jets from `HEM_Veto` on `KUAnalysis`.
- **Fix:**
  - Removed `Flag_ecalBadCalibFilter` from `AnalysisBase<NANOULBase>::PassEventFilter()` (`2017`–`2018`) and `AnalysisBase<NANORun3>::PassEventFilter()` (`Run 3`), added `PassEcalBadCalibFilter()` returning `Flag_ecalBadCalibFilter` on both `NANOULBase` and `NANORun3`, and branched `Flag_ecalBadCalibFilter` unconditionally next to `EventFilter` in `ReducedNtuple` (lossless factorization: `EventFilter && Flag_ecalBadCalibFilter` reproduces pre-B4 `EventFilter` 100%).
  - Added `id > 0 &&` to A3's Run 2 UL JVM jet veto in `AnalysisBase<NANOULBase>::GetJetsMET` so `Jets_noID` / `HEM_Veto` stays identical between `KUAnalysis` and `KUAnalysis_NoJVM`.
  - Added Red->Green ASan+UBSan regression test `tests/audit/test_b4_ecalbadcalib.cc`.
- **Checks:** Red->Green ASan+UBSan `test_b3_met_nojer` & `test_b4_ecalbadcalib`; `make clean && make cmssw -j 8` (0 errors, 0 warnings); `syntax_check.sh`; `check_header_vs_file.py` (0/0 mismatches); full `tests/audit/run.sh` (24/24 PASS); 13-slice `era_test.sh` + UL18/Summer24 FastSim + full parity & MET_NoJER diagnostics vs `baseline_master_08485a1f`.

---

### A3 Follow-up & Submitter Return-Code Checks (`fix/a3-run2-jvm-met-exclusion`)

- **Problem:** In `AnalysisBase<NANOULBase>::GetJetsMET`, Run 2 UL jet-level veto map (A3) dropped vetoed jets from the output jet list but left their entries active in `jetsForMet`, so vetoed jets still contributed Type-1 JEC and JER shifts to `MET` and `MET_NoJER`. Separately, `scripts/condor_submit_nano_connect_ntuples.py` used unchecked `os.system("hadd ...")` for `FilterEff.root`, and `scripts/HADD_EventCount.py` / `scripts/HADD_Hists.py` used unchecked `os.system("... | tee ...")`, silently swallowing failed `hadd` invocations.
- **Fix:**
  - In `AnalysisBase<NANOULBase>::GetJetsMET` (`src/AnalysisBase.cc`), zeroed `jetsForMet[i].rawPt = 0.0` and reset `jetsForMet[i].jerFactor = 1.0` before `continue` for Run 2 UL JVM-vetoed jets (matching `if (ptRawMinusMuon <= 0.0) continue;` in `src/JecApplication.cc`), excluding them completely from Type-1 MET and JER propagation while `KUAnalysis_NoJVM` retains both; `CorrT1METJet` and Run 2 event-level JVM remain untouched. Guarded `m_MET_NoJER` updates (nominal, `METUncer_UnClust`, `METUncer_GenMET`) with `if (id > 0)` so `Jets_noID` (`id == 0`) can never overwrite `m_MET_NoJER`.
  - Replaced unchecked `FilterEff.root` `os.system("hadd ...")` in `scripts/condor_submit_nano_connect_ntuples.py` with `run_hadd(config + "FilterEff.root", fe_files)` from `python/HaddHelpers.py`, and guarded empty-glob Data/non-SMS cases (`if ec_files or not DO_DATA:` for `EventCount.root`, `if fe_files or DO_SMS:` for `FilterEff.root`, `if btag_files or not DO_DATA:` for `BtagEff.root`, e.g. `Summer26_130X_Data`) with warnings while keeping MC EventCount/BtagEff and SMS FilterEff strict.
  - Replaced `os.system(command)` in `scripts/HADD_EventCount.py` and `scripts/HADD_Hists.py` with `subprocess.run(["bash", "-o", "pipefail", "-c", command], check=True)`.
  - Extended `tests/audit/test_a3_run2_jvm.cc` (verifying zero Type-1 JEC shift and zero JER smearing from JVM-vetoed jets vs `NoJVM` baseline) and `tests/audit/test_preprocessing_submitters.py` (verifying `pipefail` and `FilterEff` `run_hadd` return-code checks).

---

### A2 — Opt-In Reduced (11-Source) & Full (27-Source) JES Uncertainty Schemes (`fix/jme-a2-jes-regrouped`)

- **Problem:** Default `--sys` only expanded `JesUncertaintySetTotal` (1 source, 2 trees). Enabling `JesUncertaintySetReduced` (11 sources, 22 trees) or `JesUncertaintySetFull` (27 sources, 54 trees) had no CLI/submitter flags, and the JES `Correction::Ref` lookup in `AnalysisBase::GetJetsMET` (`NANOULBase` & `NANORun3`) and `JMETool::GetJESFactorSystCLIB` unconditionally searched `{full, reduced, total}`, causing keys shared between `Reduced` and `Full` (`FlavorQCD`, `RelativeBal`, `RelativeSample_<era>`) to resolve to `Full` instead of `MC_Regrouped_*`.
- **Fix:**
  - Added opt-in additive flags `--JESreduced` and `--JESfull` to `include/MakeReducedNtupleCLI.hh`, `src/MakeReducedNtuple_NANO.C`, and `scripts/condor_submit_nano_connect_ntuples.py` (with strict validation: mutually exclusive and requiring `--sys`; clean no-op on `--data`; default `--sys` unchanged).
  - Added `AnalysisBase::AddJESReducedSystematics()` and `AnalysisBase::AddJESFullSystematics()` (`include/AnalysisBase.hh`, `src/AnalysisBase.cc`), expanding `JesUncertaintySetReduced` / `JesUncertaintySetFull` alongside `Total`.
  - Added set-aware ref binding (`m_jesBoundRefs`) populated during `ExpandJESMacroSystematics()` and consulted first in both `NANOULBase::GetJetsMET` and `NANORun3::GetJetsMET` (falling back to `{full, reduced, total}` only for legacy unbound `--sysJES`).
  - Added `JMETool::GetJESFactorSystCLIB(const correction::Correction::Ref&, ...)` overload (`include/JMETool.hh`, `src/JMETool.cc`) so per-jet JES syst evaluation reuses the exact same bound `*systOpts.jesSystRef` as Type-1 MET (`Applier::correctedMet`).
  - Added ASan+UBSan regression test `tests/audit/test_a2_jes_regrouped.cc` and extended `tests/audit/test_preprocessing_submitters.py`.
- **Checks:** `make clean && make cmssw -j 8` (0 errors, 0 warnings); `bash tests/audit/syntax_check.sh`; `py_compile`; `ASAN_OPTIONS=detect_leaks=0 bash tests/audit/run.sh` (including `test_a2_jes_regrouped`); `tests/audit/test_preprocessing_submitters.py`; `tests/audit/check_header_vs_file.py` (0 TYPE / 0 COUNT).

---

### Server-safe `hadd`: fix the `sssd` lookup flood / pipe deadlock in `DO_hadd_Meta.py` and `DO_hadd.py`

- **Incident (2026-12-23/24, `cmscon.hep.wisc.edu`):** `scripts/HADD_EventCount.py` → `scripts/DO_hadd_Meta.py` on `Summer22EE_130X_EventCount` ran for 18h42m at 61.5% CPU with 110 child `hadd` / `<defunct>` processes. Its `psutil` process-table scans triggered an endless `sssd` user-lookup loop that filled `/` at ~20 MB/s. CMS Connect admins killed the process tree.
- **Root cause:**
  1. `find_hadd_procs()` / `is_target_running()` (added in `7c9f7053`, Mar 2025) called `psutil.Process().username()` and `psutil.process_iter(attrs=[..., 'username', ...])`, which means one `sssd` UID→name lookup per process on the shared node. They were called from `while` loops with no `sleep()`.
  2. Every `hadd` was started with `stdout=subprocess.PIPE, stderr=subprocess.PIPE`, and the pipes were only read after exit. `hadd` prints one `Source file` line per input (~350 B with the long staging paths), so any sub-merge with more than ~190 inputs filled the 64 KB pipe and blocked forever.
  3. F4 #6 (`1e565cba`, 2026-12-18) corrected `is_target_running(target+str(i))` to `target+"_"+str(i)+".root"`. The old typo never matched, so `hadd_sml.communicate()` used to run unconditionally, which drained the pipes and waited for every sub-merge. After the correction, still-running sub-merges were skipped. On the first era with datasets of more than 2,000 files (`Summer22EE_130X`, up to 3,215), all 10 sub-merges of each such dataset deadlocked on their pipes. The final merges ran on unclosed 670 B partial files, producing 10 empty ~1 KB outputs, and became unreaped zombies. The `while len(hadd_big_processes) >= 10:` loop then spun forever on `psutil`.
  4. `write_git_hashes_to_output` sat outside the dataset loop, so only the last dataset of each era got `meta/GitHash_*`. Also, `hadd` exit codes were never checked, which made the `pipefail` added in `880efb37` ineffective.
- **Fix:**
  - New shared engine `python/SafeHadd.py`. `scripts/DO_hadd.py` and `scripts/DO_hadd_Meta.py` are now thin wrappers with an unchanged CLI (`-idir`, `-odir`, `--redo`, `--skip-bad-files`, `--skip-copy`, `--skip-small`, `--dry-run`) plus new options `-j/--max-procs` (default 2), `--only-target`, `--stall-timeout-min` (default 120), `--max-runtime-hours` (default 0 = off), `--min-free-gb` (default 50), `--log-dir`, `--nice` (default 10) and `--no-preload`.
  - The engine never uses `psutil`: it tracks only its own `Popen` children. `hadd` gets `stdout=DEVNULL`, and its stderr goes to a file inside `OUT_DIR`, read after exit, capped at 2 MB and appended to `HADD_logs`. One global cap covers sub-merges and final merges together. Waiting blocks in `Popen.wait(timeout=1)`, so there is no busy loop.
  - Every sub-merge of a dataset must exit 0 before its final merge starts, and any partial sub-merge file left by a non-zero `hadd` is immediately removed. `--skip-bad-files` passes `-k` **only** to sub-merges (never to the final merge) and reports skipped staging inputs in the final summary. `--skip-copy` and `--skip-small` require atomic JSON completion markers (`.staged_complete.json` / `.submerges_complete.json`) so an interrupted or partially failed run can never publish an incomplete output.
  - The final merge is written to `<dataset>/_merged_tmp.root`, git hashes are attached (`DO_hadd_Meta.py`, now for every dataset, gathered during the single `strip_meta` pass with multi-cycle key deduplication via `fin.Get(name)`), and the file is renamed with `os.replace()` over `<dataset>.root` only on success. Failed datasets keep their previous output and staging directory, per-dataset errors (e.g. broken symlinks) are isolated to that dataset, and the script exits 1.
  - Server safety:
    - Exclusive non-blocking `fcntl.flock` on `OUT_DIR/.hadd.lock` blocks concurrent runs on the same `-odir` and removes the lock cleanly on exit.
    - It refuses to run if `-odir` or the log dir overlaps `-idir`, or lies on the root filesystem (`/` and `/tmp` were 99% full).
    - `rmtree` is limited to paths strictly inside `OUT_DIR` or the log dir.
    - `TMPDIR` for children is `OUT_DIR/.tmp_hadd`.
    - It calls `os.nice(10)`.
    - SIGTERM/SIGHUP/Ctrl-C stop and reap all children. SIGHUP keeps its `nohup` behavior.
    - On Linux, `setpriv --pdeathsig TERM` makes children die if the driver is killed.
    - A watchdog kills a `hadd` with no I/O progress (`/proc/<pid>/io` plus output size) for `--stall-timeout-min`, or if its live `.stderr` file exceeds 100 MB.
    - It checks free disk space before each dataset (≥ max(50 GB, 4× input size)).
    - `DO_hadd.py` stages inputs with hard links when on the same filesystem (no copy I/O or extra disk), falling back to `shutil.copy2`. `rsync -a` is gone.
  - Only `<dataset>_*.root` files in each dataset directory are merged (bucketed evenly as `sorted(files)[i::10]`); stray `.root` files (e.g. a leftover merged `<dataset>.root`) are ignored with a warning instead of double-counting. Empty buckets are skipped. `--dry-run` creates, deletes and runs nothing. `DO_hadd_Meta.py` imports ROOT lazily, so `--help` and `--dry-run` work without `cmsenv`.
  - `scripts/HADD_EventCount.py` / `scripts/HADD_Hists.py`:
    - Run the era pipeline (`python3 -u ... | tee`) in its own process group; on SIGTERM/SIGHUP/Ctrl-C, `_stop_child_group()` polls `os.killpg(pgid, 0)` until the entire process group is empty and escalates to `SIGKILL` if any member ignores `SIGTERM`.
    - Shell-quote all paths and call the `DO_hadd*.py` script by absolute path.
    - Add `--only`, `--skip`, `-j` (default 2), `--stall-timeout-min`, `--max-runtime-hours`, `--min-free-gb`, and `--keep-going`.
    - On failure print `ERROR: an era failed` and exit 1. `run_command` still raises `CalledProcessError`.
  - `python/GitHelpers.py`: `write_git_hashes_to_output` raises `RuntimeError` instead of `AttributeError` when the output cannot be opened.
  - `README.md`: updated the NTUPLE, EventCount, and Btag histogram HADD sections to use the new `nice`/`ionice`/`-u`/`-j 2` commands, `--only`/`--skip`/`--keep-going`/`--only-target` options, and safe monitoring/shutdown instructions.
  - New self-test `tests/audit/test_safe_hadd_fake.py` (14 tests). It uses a fake `hadd` that floods 1 MB to stdout and stderr, under `$SAFE_HADD_TEST_BASE`, with no ROOT and no `/tmp`. It covers: no `psutil`/`PIPE`, `strip_meta` multi-cycle deduplication, no deadlock, ≤ 2 concurrent `hadd`, `TMPDIR` confinement, sub-merge failure removing partial output and blocking final merge, `-k` never passed to final merge + skipped-input reporting, `--skip-copy`/`--skip-small` marker validation, concurrent `flock` rejection, broken symlink isolation + stray `.root` warning, failed final merge preserving the previous output, SIGTERM reaping, wrapper process-group `SIGKILL` escalation, watchdog, overlap/root-fs refusal, and side-effect-free `--dry-run`.
- **Data impact (audited 2026-12-24):** Summer20UL16APV/16/17/18 (16 eras, 516 datasets) were verified exact: `EventCount` entries equal the input files (MC) and the summed input entries (SMS), but only 1 file per era has `meta/GitHash_*`. `Summer22EE_130X` was interrupted: 108 datasets are exact, 10 are empty (~1 KB) and 15 were never reached (stale Jul 27 files), and 11 staging directories are left over. It must be re-merged.
- **Checks:** `tests/audit/test_safe_hadd_fake.py` (14/14 PASS, 46 s); `tests/audit/test_preprocessing_submitters.py` under `cmsenv` (all HADD/submitter tests PASS: `test_help_cli`, `test_hadd_dryrun`, `test_hadd_glob_deduplication`, `test_hist_checkfiles`, `test_dryrun_preserves_existing_target`, `test_hadd_return_code_checks`, `test_a2_jes_submitter_flags`; pre-existing unrelated `SMS_FullSim` list check in `test_shell_wrappers_and_lists`); 3,215-file real canary (`DYto2L-2Jets_MLL-50_..._Summer22EE_130X` → `/home/zflowers/hadd_canary/out`, PASS in 3.78 min, 3,215/3,215 entries, `Nevent == NDAS`, `meta/GitHash_12e5ea98` verified, 2.7% peak CPU, 0 `/` writes); full `Summer22EE_130X` era (`--only Summer22EE_130X -j 2`, PASS in 85.3 min: 133/133 exact, 53,631/53,631 entries, 133/133 `meta/GitHash_*`, 0 `.err` files, 0 leaked zombies, peak 3.8% driver CPU / 1.01 GB combined RSS, `NI=19`, 0 bytes written to `/tmp`).
