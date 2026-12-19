// SOURCES: src/NeventTool.cc
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <unistd.h>
#include <vector>

#include "TFile.h"
#include "TTree.h"

#include "NeventTool.hh"

namespace {

struct TempDir {
  std::string path;
  TempDir() {
    std::string tmpl = "/tmp/test_e5_llp_fe_XXXXXX";
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    char* res = mkdtemp(buf.data());
    if (!res) {
      std::cerr << "FAIL: mkdtemp failed\n";
      std::exit(2);
    }
    path = res;
  }
  ~TempDir() {
    std::error_code ec;
    std::filesystem::remove_all(path, ec);
  }
};

} // namespace

int main() {
  int failures = 0;

  // 1. ParseLLPBranchName fractional ctau (ctau0p10 vs ctau0p00)
  {
    int mp = 0, mc = 0;
    decltype(LLPBranchInfo::ctau) ctau_llp{};
    const bool ok_llp = ParseLLPBranchName(
        "GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p10", mp, mc, ctau_llp);
    if (!ok_llp || mp != 250 || mc != 249 ||
        std::fabs(static_cast<double>(ctau_llp) - 0.10) > 1e-6) {
      std::cerr << "FAIL [ParseLLPBranchName ctau0p10]: ok=" << ok_llp
                << " mp=" << mp << " mc=" << mc
                << " ctau=" << static_cast<double>(ctau_llp) << " (expected 0.10)\n";
      ++failures;
    }

    int mp0 = 0, mc0 = 0;
    decltype(LLPBranchInfo::ctau) ctau_prompt{};
    const bool ok_prompt = ParseLLPBranchName(
        "GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p00", mp0, mc0, ctau_prompt);
    if (!ok_prompt || mp0 != 250 || mc0 != 249 ||
        std::fabs(static_cast<double>(ctau_prompt) - 0.0) > 1e-9) {
      std::cerr << "FAIL [ParseLLPBranchName ctau0p00]: ok=" << ok_prompt
                << " mp=" << mp0 << " mc=" << mc0
                << " ctau=" << static_cast<double>(ctau_prompt) << " (expected 0.0)\n";
      ++failures;
    }
  }

  // 2. InitializeLLPBranches rejects displaced ctau0p10 and keeps prompt ctau0p00
  {
    TTree tree("Events", "Events");
    bool b_llp = false;
    bool b_prompt = false;
    tree.Branch("GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p10", &b_llp, "b_llp/O");
    tree.Branch("GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p00", &b_prompt, "b_prompt/O");

    std::vector<LLPBranchInfo> branches;
    const bool has_prompt = InitializeLLPBranches(&tree, branches);
    if (!has_prompt || branches.size() != 1 ||
        branches[0].name != "GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p00" ||
        std::fabs(static_cast<double>(branches[0].ctau)) > 1e-9) {
      std::cerr << "FAIL [InitializeLLPBranches]: has_prompt=" << has_prompt
                << " size=" << branches.size() << " (expected 1 prompt branch)\n";
      ++failures;
    }
  }

  // 3. NeventTool::GetFilterEff median fallback vs absent dataset
  {
    TempDir tmp;
    const std::string fe_file = tmp.path + "/fe_test.root";
    {
      TFile f(fe_file.c_str(), "RECREATE");
      TTree t("FilterEff", "FilterEff");
      std::string dataset = "TestSMS_E5";
      std::string filetag = "Summer22_130X";
      int lumiblock = 0;
      double efficiency = 0.0;
      t.Branch("dataset", &dataset);
      t.Branch("filetag", &filetag);
      t.Branch("lumiblock", &lumiblock);
      t.Branch("efficiency", &efficiency);

      const std::vector<std::pair<int, double>> rows = {
          {1, 0.1},
          {2, 0.2},
          {3, 0.9},
      };
      for (const auto& r : rows) {
        lumiblock = r.first;
        efficiency = r.second;
        t.Fill();
      }
      t.Write();
      f.Close();
    }

    NeventTool nt;
    nt.BuildFilterEffMap(fe_file);

    const double fe_lb1 = nt.GetFilterEff("TestSMS_E5", "Summer22_130X", 1);
    const double fe_lb2 = nt.GetFilterEff("TestSMS_E5", "Summer22_130X", 2);
    const double fe_missing = nt.GetFilterEff("TestSMS_E5", "Summer22_130X", 999);
    const double fe_absent = nt.GetFilterEff("AbsentDataset_E5", "Summer22_130X", 999);

    if (std::fabs(fe_lb1 - 0.1) > 1e-9 || std::fabs(fe_lb2 - 0.2) > 1e-9) {
      std::cerr << "FAIL [GetFilterEff known lumiblocks]: lb1=" << fe_lb1
                << " lb2=" << fe_lb2 << "\n";
      ++failures;
    }
    if (std::fabs(fe_missing - 0.2) > 1e-9) {
      std::cerr << "FAIL [GetFilterEff missing lumiblock median]: got=" << fe_missing
                << " (expected 0.2)\n";
      ++failures;
    }
    if (std::fabs(fe_absent - 1.0) > 1e-9) {
      std::cerr << "FAIL [GetFilterEff absent dataset]: got=" << fe_absent
                << " (expected 1.0)\n";
      ++failures;
    }
  }

  if (failures == 0) {
    std::cout << "PASS: test_e5_llp_and_fe\n";
    return 0;
  }
  std::cerr << "TOTAL FAILURES: " << failures << "\n";
  return 1;
}
