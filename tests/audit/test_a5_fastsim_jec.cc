// SOURCES: src/Systematics.cc src/JMETool.cc src/FormulaBin.cc src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// NEEDS: roofit
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "FastSimJecHelper.hh"
#include "JMETool.hh"
#include "Systematics.hh"

static int g_fail = 0;
#define CHECK(cond, msg)                                                   \
  do {                                                                     \
    if (!(cond)) {                                                         \
      std::cerr << "FAIL: " << msg << " (" << __FILE__ << ":" << __LINE__  \
                << ")\n";                                                  \
      ++g_fail;                                                            \
    }                                                                      \
  } while (0)

int main() {
  // 1. Systematic::FullSimJEC() contract
  {
    const Systematic& fs = Systematic::FullSimJEC();
    CHECK(fs.IsFullSimJEC(), "FullSimJEC().IsFullSimJEC() must be true");
    CHECK(!fs.IsDefault(), "FullSimJEC().IsDefault() must be false");
    CHECK(!fs.IsUp(), "FullSimJEC().IsUp() must be false (single-sided)");
    CHECK(!fs.IsDown(), "FullSimJEC().IsDown() must be false (single-sided)");
    CHECK(fs.TreeName("KUAnalysis") == "KUAnalysis_FullSimJEC",
          "FullSimJEC().TreeName(\"KUAnalysis\") must be KUAnalysis_FullSimJEC");
    CHECK(fs.TreeName("SMS_500_100") == "SMS_500_100_FullSimJEC",
          "FullSimJEC().TreeName(\"SMS_500_100\") must be SMS_500_100_FullSimJEC");

    SystematicsTool tool;
    Systematics treeSys = tool.GetTreeSystematics();
    for (int i = 0; i < treeSys.GetN(); ++i) {
      CHECK(!treeSys[i].IsFullSimJEC(),
            "FullSimJEC must be excluded from GetTreeSystematics()");
    }
  }

  // 2. Load all 3 eras (UL16 [2016Pre/2016Post], UL17, UL18) via JMETool
  JMETool jme;
  for (int year : {2016, 2017, 2018}) {
    CHECK(jme.LoadFastSimJEC("data/JME", year),
          "LoadFastSimJEC failed for year " + std::to_string(year));
    CHECK(jme.HasFastSimJEC(year),
          "HasFastSimJEC must be true for year " + std::to_string(year));
  }
  CHECK(!jme.HasFastSimJEC(2022), "HasFastSimJEC must be false for Run 3 year 2022");

  // 3. Evaluate across (eta, pt, area, rho) grid including boundary clamping
  struct TestPt { double eta, rawPt, area, rho; };
  const std::vector<TestPt> grid = {
    { 0.0,   50.0, 0.5,  20.0},
    { 1.2,  100.0, 0.5,  25.0},
    { 2.4,   30.0, 0.5,  35.0},
    {-4.9,   15.0, 0.5,  10.0},
    { 0.0,    2.0, 0.5,  20.0}, // pt < L1 ptMin=8
    { 0.0, 8000.0, 0.5,  20.0}, // pt > L1 ptMax=6800
    { 0.0,   50.0, 0.5, 150.0}, // rho > 120
    { 0.0,   50.0, 12.0, 20.0}, // area > 10 (hits max(0.0001, ...))
    { 5.5,   50.0, 0.5,  20.0}, // |eta| > 5.191 -> 1.0
    {-5.5,   50.0, 0.5,  20.0}, // |eta| > 5.191 -> 1.0
  };

  for (int year : {2016, 2017, 2018}) {
    for (const auto& p : grid) {
      const double c1 = jme.GetFastSimL1Factor(year, p.rawPt, p.eta, p.area, p.rho);
      const double c2 = jme.GetFastSimL2Factor(year, p.rawPt * c1, p.eta);
      const double tot = jme.GetFastSimJESFactor(year, p.rawPt, p.eta, p.area, p.rho, 0.0);
      CHECK(std::isfinite(c1) && c1 > 0.0, "L1 finite & positive");
      CHECK(std::isfinite(c2) && c2 > 0.0, "L2 finite & positive");
      CHECK(std::isfinite(tot) && std::fabs(tot - c1 * c2) < 1e-12,
            "Sequential L1*L2 must match GetFastSimJESFactor");
      if (std::fabs(p.eta) > 5.191) {
        CHECK(std::fabs(c1 - 1.0) < 1e-12 && std::fabs(c2 - 1.0) < 1e-12,
              "Out-of-eta-range must return 1.0");
      }
    }
    // Verify rawFactor undoing: pt=60, rawFactor=0.2 => rawPt=48 => pt*jes == rawPt*c1*c2
    const double pt = 60.0, rf = 0.2, rawPt = pt * (1.0 - rf);
    const double c1 = jme.GetFastSimL1Factor(year, rawPt, 0.5, 0.5, 20.0);
    const double c2 = jme.GetFastSimL2Factor(year, rawPt * c1, 0.5);
    const double jes = jme.GetFastSimJESFactor(year, pt, 0.5, 0.5, 20.0, rf);
    CHECK(std::fabs(pt * jes - rawPt * c1 * c2) < 1e-10,
          "rawFactor undo must satisfy pt*jes == rawPt*L1*L2");
  }

  // 4. Verify FastSim JEC differs from FullSim Summer19UL*_MC JEC
  JecConfigReader::ConfigPaths cfg{.ak4 = "data/JME/JecConfigAK4.json", .ak8 = ""};
  JecConfigReader::JecConfig::setDefaultPaths(cfg);
  const std::vector<std::pair<int, std::string>> eras = {
    {2016, "2016Pre"}, {2016, "2016Post"}, {2017, "2017"}, {2018, "2018"}
  };
  for (const auto& [year, key] : eras) {
    const double fs = jme.GetFastSimJESFactor(year, 50.0, 0.0, 0.5, 20.0, 0.0);
    const double full = jme.GetJESFactorCLIB(key, false, "", 0, 50.0, 0.0, 0.0, 0.5, 20.0, 0.0);
    CHECK(std::isfinite(full) && full > 0.5 && full < 2.0,
          "FullSim JES must be physical for " + key);
    CHECK(std::fabs(fs - full) > 1e-4,
          "FastSim JES must differ from FullSim JES for " + key);
  }

  if (g_fail == 0) {
    std::cout << "test_a5_fastsim_jec: PASS\n";
    return 0;
  }
  std::cout << "test_a5_fastsim_jec: FAIL (" << g_fail << " failures)\n";
  return 1;
}
