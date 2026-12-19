// Regression test for JME A4: Run 2 UL CHS Pileup Jet ID, PUJetID_eff Method 1a SF, and Systematic::NoPUID.
// SOURCES: src/Systematics.cc src/JMETool.cc src/FormulaBin.cc src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// NEEDS: roofit

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "JMETool.hh"
#include "PuidHelper.hh"
#include "Systematics.hh"

static int g_fail = 0;

static void check(bool cond, const char* msg) {
  if (!cond) {
    std::cout << "FAIL: " << msg << "\n";
    ++g_fail;
  }
}

int main() {
  // 1. Year-dependent Jet_puId bitmask decoding (empirically verified on UL16/17/18 NanoAODv9)
  // 2016 (UL16APV & UL16, unique values [0, 1, 3, 7]): bit 0 = L, bit 1 = M, bit 2 = T
  check(!PuidHelper::PassesRun2ULPuId(2016, 0, 30.0, 'L'), "2016 puId=0 fails L");
  check( PuidHelper::PassesRun2ULPuId(2016, 1, 30.0, 'L'), "2016 puId=1 passes L");
  check(!PuidHelper::PassesRun2ULPuId(2016, 1, 30.0, 'M'), "2016 puId=1 fails M");
  check(!PuidHelper::PassesRun2ULPuId(2016, 4, 30.0, 'L'), "2016 puId=4 alone does NOT pass L");
  check( PuidHelper::PassesRun2ULPuId(2016, 3, 30.0, 'L'), "2016 puId=3 passes L");
  check( PuidHelper::PassesRun2ULPuId(2016, 3, 30.0, 'M'), "2016 puId=3 passes M");
  check(!PuidHelper::PassesRun2ULPuId(2016, 3, 30.0, 'T'), "2016 puId=3 fails T");
  check( PuidHelper::PassesRun2ULPuId(2016, 7, 30.0, 'T'), "2016 puId=7 passes T");

  // 2017 & 2018 (UL17 & UL18, unique values [0, 4, 6, 7]): bit 2 = L, bit 1 = M, bit 0 = T
  for (int yr : {2017, 2018}) {
    check(!PuidHelper::PassesRun2ULPuId(yr, 0, 30.0, 'L'), "2017/18 puId=0 fails L");
    check( PuidHelper::PassesRun2ULPuId(yr, 4, 30.0, 'L'), "2017/18 puId=4 passes L");
    check(!PuidHelper::PassesRun2ULPuId(yr, 4, 30.0, 'M'), "2017/18 puId=4 fails M");
    check(!PuidHelper::PassesRun2ULPuId(yr, 1, 30.0, 'L'), "2017/18 puId=1 alone does NOT pass L");
    check( PuidHelper::PassesRun2ULPuId(yr, 6, 30.0, 'L'), "2017/18 puId=6 passes L");
    check( PuidHelper::PassesRun2ULPuId(yr, 6, 30.0, 'M'), "2017/18 puId=6 passes M");
    check(!PuidHelper::PassesRun2ULPuId(yr, 6, 30.0, 'T'), "2017/18 puId=6 fails T");
    check( PuidHelper::PassesRun2ULPuId(yr, 7, 30.0, 'T'), "2017/18 puId=7 passes T");
  }

  // Jets with pT >= 50.0 GeV always pass even when puId == 0
  check( PuidHelper::PassesRun2ULPuId(2016, 0, 50.0, 'L'), "2016 pt=50.0 passes even when puId=0");
  check( PuidHelper::PassesRun2ULPuId(2017, 0, 50.0, 'L'), "2017 pt=50.0 passes even when puId=0");
  check( PuidHelper::PassesRun2ULPuId(2018, 0, 75.0, 'L'), "2018 pt=75.0 passes even when puId=0");
  check(!PuidHelper::PassesRun2ULPuId(2018, 0, 49.99, 'L'), "2018 pt=49.99 puId=0 fails L");

  // 2. Real CVMFS jmar.json.gz loading & PUJetID_eff evaluation across all 4 Run 2 UL eras
  {
    JMETool uninitTool;
    check(!uninitTool.IsPUJetIDEnabled(), "Uninitialized JMETool has PUJetID disabled");
    check(std::fabs(uninitTool.GetPUJetIDSF(0.5, 30.0, "nom", "L") - 1.0) < 1e-12,
          "Uninitialized JMETool returns 1.0");
  }

  struct EraCfg { int year; bool isAPV; const char* tag; };
  const std::vector<EraCfg> eras = {
    {2016, true,  "2016preVFP"},
    {2016, false, "2016postVFP"},
    {2017, false, "2017"},
    {2018, false, "2018"},
  };
  const std::string jmeBase = "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME";
  for (const auto& era : eras) {
    const std::string path = PuidHelper::JmarJsonPathForYear(jmeBase, era.year, era.isAPV);
    check(path.find(era.tag) != std::string::npos, "JmarJsonPathForYear matches era tag");

    JMETool tool;
    tool.SetupPUJetID(path);
    check(tool.IsPUJetIDEnabled(), "SetupPUJetID enables PUJetID");

    // In-range evaluation: finite positive values across [20, 50) x (-5, 5)
    for (double eta : {-4.5, -2.0, 0.0, 2.0, 4.5}) {
      for (double pt : {20.0, 25.0, 35.0, 49.9}) {
        const double nom  = tool.GetPUJetIDSF(eta, pt, "nom", "L");
        const double up   = tool.GetPUJetIDSF(eta, pt, "up", "L");
        const double down = tool.GetPUJetIDSF(eta, pt, "down", "L");
        const double eff  = tool.GetPUJetIDSF(eta, pt, "MCEff", "L");
        check(std::isfinite(nom)  && nom  > 0.0, "PUJetID_eff nom finite positive");
        check(std::isfinite(up)   && up   > 0.0, "PUJetID_eff up finite positive");
        check(std::isfinite(down) && down > 0.0, "PUJetID_eff down finite positive");
        check(std::isfinite(eff)  && eff  > 0.0 && eff <= 1.0, "PUJetID_eff MCEff in (0, 1]");
        check(down <= nom + 1e-9 && nom <= up + 1e-9, "PUJetID_eff down <= nom <= up");
      }
    }

    // Padding-bin trap guard: MUST return 1.0 (NEVER 0.0!) for pt < 20, pt >= 50, |eta| >= 5.0
    check(std::fabs(tool.GetPUJetIDSF(0.0, 15.0, "nom", "L") - 1.0) < 1e-12, "Padding bin pt=15.0 returns 1.0");
    check(std::fabs(tool.GetPUJetIDSF(0.0, 19.99, "nom", "L") - 1.0) < 1e-12, "Padding bin pt=19.99 returns 1.0");
    check(std::fabs(tool.GetPUJetIDSF(0.0, 50.0, "nom", "L") - 1.0) < 1e-12, "pt=50.0 returns 1.0");
    check(std::fabs(tool.GetPUJetIDSF(0.0, 80.0, "nom", "L") - 1.0) < 1e-12, "pt=80.0 returns 1.0");
    check(std::fabs(tool.GetPUJetIDSF(5.0, 30.0, "nom", "L") - 1.0) < 1e-12, "Padding bin eta=5.0 returns 1.0");
    check(std::fabs(tool.GetPUJetIDSF(-5.1, 30.0, "nom", "L") - 1.0) < 1e-12, "Padding bin eta=-5.1 returns 1.0");
  }

  // 3. Method 1a arithmetic verification
  check(std::fabs(PuidHelper::Method1aJetFactor(true, 1.015, 0.98) - 1.015) < 1e-12,
        "Method 1a passing jet returns SF");
  {
    const double sf = 0.98;
    const double eff = 0.95;
    const double expected = (1.0 - sf * eff) / (1.0 - eff);
    check(std::fabs(PuidHelper::Method1aJetFactor(false, sf, eff) - expected) < 1e-12,
          "Method 1a failing jet returns (1 - SF*eff)/(1 - eff)");
  }
  check(std::fabs(PuidHelper::Method1aJetFactor(false, 1.02, 1.0) - 1.0) < 1e-12,
        "Method 1a eff=1.0 guard returns 1.0");
  check(std::fabs(PuidHelper::Method1aJetFactor(false, 1.05, 0.99) - 0.0) < 1e-12,
        "Method 1a sf*eff > 1.0 clamps numerator to 0.0");

  // 4. Systematic::NoPUID() single-sided behavior
  const Systematic& nopuid = Systematic::NoPUID();
  check(nopuid.IsNoPUID(), "NoPUID().IsNoPUID() is true");
  check(!nopuid.IsDefault(), "NoPUID() is distinct from Default()");
  check(!nopuid.IsUp() && !nopuid.IsDown(), "NoPUID() is single-sided (!IsUp && !IsDown)");
  check(nopuid.TreeName("KUAnalysis") == "KUAnalysis_NoPUID",
        "NoPUID().TreeName('KUAnalysis') == 'KUAnalysis_NoPUID'");
  SystematicsTool st;
  check(!st.GetTreeSystematics().Contains(nopuid),
        "NoPUID() excluded from SystematicsTool::GetTreeSystematics()");

  if (g_fail == 0) {
    std::cout << "test_a4_run2_puid: ALL PASS\n";
    return 0;
  }
  std::cout << "test_a4_run2_puid: " << g_fail << " FAILURES\n";
  return 1;
}
