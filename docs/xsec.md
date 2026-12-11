# Cross-Section Registry & `XsecTool` Architecture

> **Status on this branch (`fix/xsectool-audit`):** [`src/XsecTool.cc`](../src/XsecTool.cc) carries the **standalone drop-in C++ fixes** (preserving [`include/XsecTool.hh`](../include/XsecTool.hh), legacy model compatibility, and direct `info_XSDB_*.json` / `results.csv` reading in [`scripts/condor_submit_nano_connect_ntuples.py`](../scripts/condor_submit_nano_connect_ntuples.py) with zero extra LPC Python dependencies). The pure-Python registry (`ku_susy.xsec`) and the long-term data-free C++ replacement live in [`KU_SUSY_framework`](https://gitlab.cern.ch/dgrove/KU_SUSY_framework/-/blob/main/docs/xsec.md).

---

## 1. Architecture Overview

```text
  Raw Inputs (authoritative, audited)
   ├── src/ku_susy/xsec/data/bkg_overrides.toml   (106 cited BR / k-factor / NNLO overrides)
   ├── src/ku_susy/xsec/data/signals_1d.json      (12 tables: 13.0 & 13.6 TeV)
   ├── src/ku_susy/xsec/data/higgsino_2d.csv      (3,028 2D (MN1, MN2) NNLO+NNLL points)
   └── CMS XSDB JSON snapshot (e.g. info_XSDB_*.json at submit/build time)
                    │
                    ▼
   Pure-Python Core (KU_SUSY_framework: stdlib-only Python 3.9+ via _toml.py)
   ├── resolver.py   -> XsecResolver, route_signal, log_log_interp, resolve_xsdb_conflict
   ├── linter.py     -> lint_datasets (catches 26 double-counted + 8 missing-era gaps)
   ├── export.py     -> validates overrides/tables/points -> resolved_xsec_catalog.json
   └── reweight.py   -> build_v11_bkg_reweight_map, compute_{bkg,signal}_reweight_factor
                    │
        ┌───────────┴───────────────┬──────────────────────────────┐
        ▼                           ▼                              ▼
  KU_SUSY_framework          SUSYCascades (contrib/)       CascadesCombine (contrib/)
  limits/xsec.py             XsecTool.cc (127 lines)       CollectLimits.py + PlotLimitJSON.C
  calls load_signals_1d,     reads resolved_xsec_catalog   Python stamps "xsec_fb" in JSON;
  load_higgsino_2d,          .json only (0 hardcoded       PlotLimitJSON reads entry["xsec_fb"]
  route_signal directly      tables or N_SMS counts)       with XsecTool removed
```

The single source of truth in `KU_SUSY_framework` (`src/ku_susy/xsec/`) uses **only the Python standard library** and parses cleanly under Python 3.9+ AST rules so the exact same code can run locally and inside CMSSW on LPC without third-party dependencies.

---

## 2. Immediate Drop-In Fixes in `SUSYCascades` ([`src/XsecTool.cc`](../src/XsecTool.cc))

Until LPC Condor workflows install `ku_susy.xsec`, [`src/XsecTool.cc`](../src/XsecTool.cc) applies all audit fixes directly inside the existing C++ interface:
- **ASan container-overflow fix:** Fixes out-of-bounds indexing in `InitMap_Mass_SMS()` / `GetXsec_SMS()` when querying Run 3 tables such as `SMS-TChiWZ-2L`.
- **Run 3 (`13.6` TeV) tables & piecewise log-log interpolation:** Uses `13.6` TeV LHC SUSY Xsec WG NNLOapprox+NNLL cross sections for `TSlepSlep`, `TChiWZ`, `TChiWW`, and `Higgsino`, with piecewise linear interpolation in $(\ln m, \ln \sigma)$.
- **106 cited background overrides:** Applies verified branching-fraction fixes (e.g., single-top $t$-/$s$-channel $BR(W\to\ell\nu)$, $t\bar{t}H$, $VH$), factor-of-2 fixes (`GluGluHToWW*`), NNLO+NNLL $t\bar{t}$ / $tW$ updates, and Run 2 HT $k$-factors in `InitMap_Xsec_BKG()`.
- **XSDB era-matched tie-breaking (`ResolveXsecConflict` / `IsMCMMatchFileTag`):** Matches era tags (`Summer22` vs `Summer22EE`, `Summer23` vs `Summer23BPix`, `UL16` vs `UL16APV`) before breaking ties on perturbative order and uncertainty.
- **Signal routing & Higgsino fallback guards:** Prevents `SMS-TChiWZ_genHT50` from misrouting to `T5` stops, and permits the `526/576 -> 525/575 GeV` Higgsino lookup fallback only when `MN1_q > 0` (preventing collapsed `MN1 = 0` ntuples from receiving bogus non-zero weights).

---

## 3. Central Registry Design in `KU_SUSY_framework`

### 3.1 Declarative Reference Data (`src/ku_susy/xsec/data/`)
- **`bkg_overrides.toml`:** 106 declarative background cross-section overrides in `pb`, each carrying `category`, `energy_tev`, `citation`, and optional algebraic `formula`, `base_pb`, and `factor` (checked via AST arithmetic in `eval_formula()`).
- **`signals_1d.json`:** Strictly scoped to the 4 active analysis models (`TSlepSlep`, `TChiWZ`, `TChiWW`, and degenerate `Higgsino` `C1N2`/`N1N2`) at `13.0` TeV and `13.6` TeV.
- **`higgsino_2d.csv`:** 3,028 non-degenerate 2D `(MN1, MN2)` NNLO+NNLL points across `C1N2_higgsino` and `N1N2_higgsino` at `13.0` and `13.6` TeV.
- **`resolved_xsec_catalog.json`:** Deterministic `schema_version = 1` flat JSON snapshot (`136.9 KB`, in `fb`) bundling all 898 active `(filetag, dataset)` background tuples across all 10 eras, all 12 1D signal tables, all 4 2D Higgsino grids, and a canonical `catalog_sha256`.

### 3.2 Stdlib-Only Resolver, Exporter, Linter & Reweighter
- **`resolver.py` & `_toml.py`:** `XsecResolver.get_bkg_xsec_fb` checks `bkg_overrides.toml` first, then era-matched XSDB JSON (`is_mcm_match_filetag` before `unknown < LO < NLO < NNLO` and `total_uncertainty`), then bundled `resolved_xsec_catalog.json`, raising `XsecLookupError` on missing or non-positive values. `route_signal()` handles dataset routing, `Z->ll` (`0.10099`) and `WW->2l2nu` (`(3 * 0.1086)^2`) branching factors, and optional `2.77x` `TSlepSlep` multiplicity scaling (`apply_scale=True`).
- **`export.py` & `linter.py`:** `python3 -m ku_susy.xsec build` validates overrides, checks 1D monotonicity, resolves all datasets in `skims/datasets.toml` (plus Condor `.list` files via `--require-filetag` / `--require-list`), validates `skims/signal_points.toml`, and flags the 26 double-counted (`ttV` / `t-channel` / `s-channel`) and 8 missing 2024/2025 (`TWminusto*` / antitop $t$-channel) datasets via `lint_datasets()`.
- **`reweight.py` & `limits/xsec.py`:** `ku_susy.limits` reads the exact same tables and log-log interpolation; `reweight.py` computes `new_xsec_fb / old_xsec_fb` reweight factors for existing v11 skims and fails fast on `old_xsec_fb <= 0` (`MN1 = 0` points requiring a re-skim).

### 3.3 Long-Term Data-Free Integration (`contrib/susycascades/` in `KU_SUSY_framework`)
Once `ku_susy.xsec` is available on LPC:
- `contrib/susycascades/src/XsecTool.cc` replaces the 4,671-line hardcoded C++ tables with a **127-line data-free C++17 JSON reader** (`0` hardcoded cross sections, `0` `N_SMS` counts).
- `contrib/susycascades/scripts/condor_submit_nano_connect_ntuples.py` runs `python3 -m ku_susy.xsec build` at Condor submit time and ships `resolved_xsec_catalog.json` inside `config.tgz`.

---

## 4. Verification
- **Drop-in `src/XsecTool.cc`:** Compiled against [`include/XsecTool.hh`](../include/XsecTool.hh) with `clang++ -std=c++17 -Wall -Wextra -Werror -g -O1 -fsanitize=address,undefined` and verified across all 898 background era-dataset tuples, 14,908 SMS + 4,242 Higgsino points, 1,305 LHC SUSY Xsec WG grid points, and 31 SMS tables (0 compiler warnings, 0 ASan/UBSan errors).
- **Central registry & data-free C++ parity:** Full `KU_SUSY_framework` `pytest` suite (`tests/test_xsec_registry.py`, `tests/test_xsec_integrations.py`) verifies `<1e-12` Python <-> C++ ASan/UBSan parity across all 898 backgrounds and 19,024 valid signal points (+ 126 fail-fast `MN1 = 0` checks), `<0.1%` WG JSON closure, and `<0.5%` 25 GeV off-grid log-log interpolation.
