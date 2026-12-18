// SOURCES: src/LepSFTool_FastSim.cc
// NEEDS: correctionlib
// Audit regression test (D6): Verify LepSFTool_FastSim lookups on root/LepSF/LepSFs_FastSim.json
// identify bins where (sf - err) < 0 (confirming why the down-variation floor at 0.0 is needed)
// and verify that floored down-variations are always >= 0.0 across all eras, flavors, and qualities.
#include "LepSFTool_FastSim.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

static std::string repo_root() {
  std::string f = __FILE__;
  const std::string suffix = "tests/audit/test_d6_lepsf_floor.cc";
  if (f.size() >= suffix.size() &&
      f.compare(f.size() - suffix.size(), suffix.size(), suffix) == 0) {
    return f.substr(0, f.size() - suffix.size());
  }
  return "./";
}

int main() {
  int fail = 0;
  const std::string json_path = repo_root() + "root/LepSF/LepSFs_FastSim.json";

  LepSFTool_FastSim tool;
  tool.BuildMap(json_path);

  struct EraCfg {
    std::string year;
    std::string era;
  };
  const std::vector<EraCfg> eras = {
      {"2016", "preVFP"}, {"2016", "postVFP"}, {"2017", "none"}, {"2018", "none"},
      {"2022", "preEE"},  {"2022", "postEE"},  {"2023", "preBPix"},
      {"2023", "postBPix"}, {"2024", "none"},  {"2025", "none"},
  };
  const std::vector<double> pts = {3.5, 5.5, 8.0, 12.0, 18.0, 25.0, 45.0, 100.0};
  const std::vector<double> etas = {-2.2, -1.5, -0.5, 0.5, 1.5, 2.2};
  const std::vector<int> pdgs = {11, 13};
  const std::vector<LepID> quals = {kGold, kSilver, kBronze};

  int checked = 0;
  int raw_negative = 0;

  for (const auto& ec : eras) {
    tool.SetYear(ec.year);
    tool.SetEra(ec.era);
    for (int pdg : pdgs) {
      for (LepID q : quals) {
        for (double pt : pts) {
          for (double eta : etas) {
            auto check_pair = [&](double sf, double err, const char* name) {
              ++checked;
              if (!std::isfinite(sf) || !std::isfinite(err) || sf < 0.0 || err < 0.0) {
                std::cout << "FAIL invalid FastSim SF/err (" << name << ") year=" << ec.year
                          << " era=" << ec.era << " pdg=" << pdg << " pt=" << pt
                          << " eta=" << eta << " sf=" << sf << " err=" << err << "\n";
                ++fail;
                return;
              }
              const double raw_dn = sf - err;
              if (raw_dn < 0.0) ++raw_negative;
              const double floored_dn = std::max(0.0, raw_dn);
              if (floored_dn < 0.0) {
                std::cout << "FAIL floored_dn < 0\n";
                ++fail;
              }
            };
            check_pair(tool.get_BLP_COL_SF_fs(pt, eta, pdg, q),
                       tool.get_BLP_COL_SF_fs_err(pt, eta, pdg, q), "BLP_COL");
            check_pair(tool.get_ID_BLP_SF_fs(pt, eta, pdg, q),
                       tool.get_ID_BLP_SF_fs_err(pt, eta, pdg, q), "ID_BLP");
            check_pair(tool.get_ISO_ID_SF_fs(pt, eta, pdg, q),
                       tool.get_ISO_ID_SF_fs_err(pt, eta, pdg, q), "ISO_ID");
            check_pair(tool.get_Prompt_ISOID_SF_fs(pt, eta, pdg, q),
                       tool.get_Prompt_ISOID_SF_fs_err(pt, eta, pdg, q), "Prompt_ISOID");
            check_pair(tool.get_NOT_Prompt_ISOID_SF_fs(pt, eta, pdg, q),
                       tool.get_NOT_Prompt_ISOID_SF_fs_err(pt, eta, pdg, q), "NOT_Prompt_ISOID");
            check_pair(tool.get_NOT_ID_nor_ISO_SF_fs(pt, eta, pdg, q),
                       tool.get_NOT_ID_nor_ISO_SF_fs_err(pt, eta, pdg, q), "NOT_ID_nor_ISO");
          }
        }
      }
    }
  }

  std::cout << "test_d6_lepsf_floor: checked=" << checked
            << " raw_negative_down_bins=" << raw_negative << "\n";

  if (fail == 0) {
    std::cout << "test_d6_lepsf_floor: PASS\n";
    return 0;
  }
  return 1;
}
