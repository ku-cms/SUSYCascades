// SOURCES: src/METTriggerTool.cc
// Regression test for TRIG-01: METTriggerTool::JSON_EvalEFF (and legacy CSV
// Get_EFF) must clamp unphysical efficiencies > 1.0 to 1.0 while leaving
// normal efficiencies (< 1.0) and Get_SF_JSON ratios (> 1.0 allowed) intact.

#include "METTriggerTool.hh"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

static std::string find_json_path() {
  const char* candidates[] = {
    "csv/METTrigger/Fit_Parameters.json",
    "../../csv/METTrigger/Fit_Parameters.json",
  };
  for (const char* p : candidates) {
    std::ifstream f(p);
    if (f.good()) return std::string(p);
  }
  return "";
}

int main() {
  std::string json_path = find_json_path();
  if (json_path.empty()) {
    std::printf("FAIL: could not locate csv/METTrigger/Fit_Parameters.json\n");
    return 1;
  }

  METTriggerTool tool;
  tool.BuildMapJSON(json_path);

  const std::vector<int> years = {2016, 2017, 2018, 2022, 2023, 2024, 2025};
  const std::vector<int> neles = {0, 1, 2};
  const std::vector<int> updowns = {-1, 0, 1};
  const std::vector<double> mets = {150., 200., 300., 400., 500., 750., 1000., 1500., 2000.};

  int nfail = 0;
  int nchecks = 0;

  for (int year : years) {
    for (int nele : neles) {
      for (int ud : updowns) {
        for (double met : mets) {
          double eff = tool.Get_EFF_JSON(met, year, nele, ud);
          ++nchecks;
          if (!std::isfinite(eff) || eff < 0.0 || eff > 1.0) {
            if (nfail < 15) {
              std::printf("FAIL: Get_EFF_JSON(MET=%.1f, year=%d, Nele=%d, updown=%d) = %.6f out of [0,1]\n",
                          met, year, nele, ud, eff);
            }
            ++nfail;
          }
        }
      }
    }
  }

  // Explicit regression checks on Electron2__Data_DoubleElectron_2016Comb
  double eff_500 = tool.Get_EFF_JSON(500.0, 2016, 2, 0);
  double eff_1000 = tool.Get_EFF_JSON(1000.0, 2016, 2, 0);
  if (!std::isfinite(eff_500) || eff_500 < 0.0 || eff_500 > 1.0) {
    std::printf("FAIL: Electron2__Data_DoubleElectron_2016Comb MET=500 eff=%.6f > 1.0\n", eff_500);
    ++nfail;
  }
  if (!std::isfinite(eff_1000) || eff_1000 < 0.0 || eff_1000 > 1.0) {
    std::printf("FAIL: Electron2__Data_DoubleElectron_2016Comb MET=1000 eff=%.6f > 1.0\n", eff_1000);
    ++nfail;
  }

  // Normal curve check: strictly < 1.0 and unchanged
  double eff_2018_norm = tool.Get_EFF_JSON(200.0, 2018, 1, 0);
  if (!std::isfinite(eff_2018_norm) || eff_2018_norm <= 0.5 || eff_2018_norm >= 1.0) {
    std::printf("FAIL: normal curve Get_EFF_JSON(200.0, 2018, 1, 0) = %.6f unexpected\n", eff_2018_norm);
    ++nfail;
  }

  // SF ratio check: finite and positive; verify SF > 1.0 is NOT clamped
  int n_sf_gt_1 = 0;
  for (int year : years) {
    for (int nele : neles) {
      for (double met : mets) {
        double sf = tool.Get_SF_JSON(met, year, nele, 0);
        if (!std::isfinite(sf) || sf <= 0.0) {
          if (nfail < 15) {
            std::printf("FAIL: Get_SF_JSON(MET=%.1f, year=%d, Nele=%d, 0) = %.6f invalid\n",
                        met, year, nele, sf);
          }
          ++nfail;
        }
        if (sf > 1.0) ++n_sf_gt_1;
      }
    }
  }
  if (n_sf_gt_1 == 0) {
    std::printf("FAIL: expected some Get_SF_JSON values > 1.0 (SF must not be clamped)\n");
    ++nfail;
  }

  // Monotonicity + [0, 1] check across ALL 42 active (Nele, year, isData) curves
  // (21 data curves via Get_EFF_JSON and 21 bkg curves via eff_data / Get_SF_JSON).
  int n_mono_curves = 0;
  for (int year : years) {
    for (int nele : neles) {
      double prev_data = -1.0;
      double prev_bkg  = -1.0;
      for (double met : mets) {
        double eff_data = tool.Get_EFF_JSON(met, year, nele, 0);
        double sf       = tool.Get_SF_JSON(met, year, nele, 0);
        double eff_bkg  = (sf > 0.0) ? (eff_data / sf) : -1.0;
        if (!std::isfinite(eff_data) || eff_data < 0.0 || eff_data > 1.0) {
          if (nfail < 20)
            std::printf("FAIL: data curve (year=%d, Nele=%d) MET=%.1f eff=%.6f out of [0,1]\n",
                        year, nele, met, eff_data);
          ++nfail;
        }
        if (!std::isfinite(eff_bkg) || eff_bkg < 0.0 || eff_bkg > 1.0 + 1e-9) {
          if (nfail < 20)
            std::printf("FAIL: bkg curve (year=%d, Nele=%d) MET=%.1f eff=%.6f out of [0,1]\n",
                        year, nele, met, eff_bkg);
          ++nfail;
        }
        if (prev_data >= 0.0 && eff_data < prev_data - 1e-9) {
          if (nfail < 20)
            std::printf("FAIL: non-monotonic data curve (year=%d, Nele=%d) at MET=%.1f: %.6f < prev %.6f\n",
                        year, nele, met, eff_data, prev_data);
          ++nfail;
        }
        if (prev_bkg >= 0.0 && eff_bkg < prev_bkg - 1e-9) {
          if (nfail < 20)
            std::printf("FAIL: non-monotonic bkg curve (year=%d, Nele=%d) at MET=%.1f: %.6f < prev %.6f\n",
                        year, nele, met, eff_bkg, prev_bkg);
          ++nfail;
        }
        prev_data = eff_data;
        prev_bkg  = eff_bkg;
      }
      n_mono_curves += 2;
    }
  }

  // Explicit regression check for Electron0__data_2018 (failed fDGauss -> fGauss fallback)
  double eff_2018_e0_300  = tool.Get_EFF_JSON(300.0, 2018, 0, 0);
  double eff_2018_e0_1000 = tool.Get_EFF_JSON(1000.0, 2018, 0, 0);
  if (eff_2018_e0_1000 < eff_2018_e0_300) {
    std::printf("FAIL: Electron0__data_2018 non-monotonic: eff(1000)=%.6f < eff(300)=%.6f\n",
                eff_2018_e0_1000, eff_2018_e0_300);
    ++nfail;
  }

  if (nfail > 0) {
    std::printf("FAIL: test_trig01_met_trigger (%d failures out of %d eff checks; eff_2016_500=%.6f eff_2016_1000=%.6f eff_2018_200=%.6f)\n",
                nfail, nchecks, eff_500, eff_1000, eff_2018_norm);
    return 1;
  }

  std::printf("test_trig01_met_trigger: PASS (%d eff checks, %d monotonic curves, eff_2016_500=%.6f, eff_2016_1000=%.6f, eff_2018_e0_300=%.6f, eff_2018_e0_1000=%.6f, eff_2018_200=%.6f, sf_gt_1=%d)\n",
              nchecks, n_mono_curves, eff_500, eff_1000, eff_2018_e0_300, eff_2018_e0_1000, eff_2018_norm, n_sf_gt_1);
  return 0;
}
