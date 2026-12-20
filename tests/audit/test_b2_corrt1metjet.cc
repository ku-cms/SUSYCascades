// SOURCES: src/Systematics.cc src/JMETool.cc src/FormulaBin.cc src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// NEEDS: roofit
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "JMETool.hh"
#include "JecApplication.hh"
#include "JecConfigReader.hh"

static int g_fail = 0;
#define CHECK(cond, msg)                                                   \
  do {                                                                     \
    if (!(cond)) {                                                         \
      std::cerr << "FAIL: " << msg << " (" << __FILE__ << ":" << __LINE__  \
                << ")\n";                                                  \
      ++g_fail;                                                            \
    }                                                                      \
  } while (0)

static std::string read_file_str(const std::string& path) {
  std::ifstream ifs(path);
  std::ostringstream oss;
  oss << ifs.rdbuf();
  return oss.str();
}

int main() {
  // Configure JEC reader against repo config
  JecConfigReader::ConfigPaths cfg;
  cfg.ak4 = "data/JME/JecConfigAK4.json";
  cfg.ak8 = "";
  JecConfigReader::JecConfig::setDefaultPaths(cfg);

  // 1. Data 2018 applier (no stochastic JER, deterministic L1/L2/L2L3Res)
  auto& jcfg = JecConfigReader::JecConfig::defaultInstance();
  auto applierData = JecApplication::Applier::DataAK4(jcfg, "2018", "Era2018All", false, 321000.0);
  const double rho = 20.0;
  const JecApplication::MetInputs baseMet{100.0, 0.0};
  const std::vector<JecApplication::JerInputs> emptyJers;
  const JecApplication::SystematicOptions nomSyst{};

  // 1a. CorrT1METJet with rawPt=14.0 crossing > 15.0 after JEC shifts MET by -(ptCorr - ptCorrL1)
  {
    JecApplication::JetForMet j;
    j.rawPt = 14.0;
    j.eta = 0.2;
    j.phi = 0.0;
    j.area = 0.5;
    j.muonSubtrFactor = 0.0;
    j.chEmEf = 0.0;
    j.neEmEf = 0.0;
    j.l1FactorOverride = 0.90; // ptCorrL1 = 12.6
    j.l2FactorOverride = 1.35; // ptAfterL2 = 17.01 (> 15.0)

    const TLorentzVector metOut = applierData.correctedMet(baseMet, {j}, emptyJers, rho, nomSyst);
    CHECK(std::isfinite(metOut.Pt()) && std::isfinite(metOut.Phi()),
          "MET finite for CorrT1METJet crossing 15 GeV");
    CHECK(metOut.Pt() < baseMet.metPt - 2.0,
          "CorrT1METJet crossing >15 GeV after JEC must shift MET along phi=0");
  }

  // 1b. EmEF >= 0.9 excludes CorrT1METJet; EmEF < 0.9 includes it
  {
    JecApplication::JetForMet jPass;
    jPass.rawPt = 14.0;
    jPass.eta = 0.2;
    jPass.phi = 0.0;
    jPass.area = 0.5;
    jPass.muonSubtrFactor = 0.0;
    jPass.chEmEf = 0.50;
    jPass.neEmEf = 0.0;
    jPass.l1FactorOverride = 0.90;
    jPass.l2FactorOverride = 1.35;

    JecApplication::JetForMet jFail = jPass;
    jFail.chEmEf = 0.92; // >= 0.9 => excluded

    const TLorentzVector metPass = applierData.correctedMet(baseMet, {jPass}, emptyJers, rho, nomSyst);
    const TLorentzVector metFail = applierData.correctedMet(baseMet, {jFail}, emptyJers, rho, nomSyst);
    CHECK(std::fabs(metFail.Pt() - baseMet.metPt) < 1e-9,
          "CorrT1METJet with EmEF >= 0.9 must be excluded from Type-1 MET");
    CHECK(std::fabs(metPass.Pt() - baseMet.metPt) > 2.0,
          "CorrT1METJet with EmEF < 0.9 must be included in Type-1 MET");
  }

  // 1c. muonSubtrFactor == 1.0 (ptRawMinusMuon == 0.0) & rawPt == 0.0 safely skipped
  {
    JecApplication::JetForMet jMu;
    jMu.rawPt = 12.0;
    jMu.eta = 0.5;
    jMu.phi = 1.0;
    jMu.area = 0.5;
    jMu.muonSubtrFactor = 1.0;

    JecApplication::JetForMet jZero = jMu;
    jZero.rawPt = 0.0;
    jZero.muonSubtrFactor = 0.0;

    const TLorentzVector metZero = applierData.correctedMet(baseMet, {jMu, jZero}, emptyJers, rho, nomSyst);
    CHECK(std::isfinite(metZero.Pt()) && std::isfinite(metZero.Phi()),
          "ptRawMinusMuon <= 0 must not produce NaN/Inf");
    CHECK(std::fabs(metZero.Pt() - baseMet.metPt) < 1e-9,
          "ptRawMinusMuon <= 0 must leave MET unchanged");
  }

  // 2. FastSim L1/L2 overrides on CorrT1METJet shift MET by exact -(ptCorr - ptCorrL1)
  {
    JMETool tool;
    CHECK(tool.LoadFastSimJEC("data/JME", 2018), "LoadFastSimJEC(2018) succeeds");
    auto applierMc = JecApplication::Applier::McAK4(jcfg, "2018", false);

    JecApplication::JetForMet jFs;
    jFs.rawPt = 18.0;
    jFs.eta = 0.3;
    jFs.phi = 0.0;
    jFs.area = 0.5;
    jFs.muonSubtrFactor = 0.0;
    const double c1 = tool.GetFastSimL1Factor(2018, jFs.rawPt, jFs.eta, jFs.area, rho);
    const double ptL1 = jFs.rawPt * c1;
    const double c2 = tool.GetFastSimL2Factor(2018, ptL1, jFs.eta);
    jFs.l1FactorOverride = c1;
    jFs.l2FactorOverride = c2;
    jFs.jerFactor = 1.0; // isolate exact JEC shift

    const double ptCorr = ptL1 * c2;
    CHECK(ptCorr > 15.0, "FastSim CorrT1METJet test point crosses 15 GeV");
    const double expectedMet = baseMet.metPt - (ptCorr - ptL1);

    JecApplication::JerInputs jr;
    jr.event = 12345;
    jr.hasGen = false;
    const TLorentzVector metFs = applierMc.correctedMet(baseMet, {jFs}, {jr}, rho, nomSyst);
    CHECK(std::fabs(metFs.Pt() - expectedMet) < 1e-6,
          "FastSim L1/L2 override on CorrT1METJet shifts MET by exact -(ptCorr - ptCorrL1)");
  }

  // 3. Source & header wiring contract checks
  {
    const std::string jecAppSrc = read_file_str("src/JecApplication.cc");
    CHECK(jecAppSrc.find("if (ptRawMinusMuon <= 0.0) continue;") != std::string::npos,
          "src/JecApplication.cc guards ptRawMinusMuon <= 0.0");

    const std::string nanoR3 = read_file_str("include/NANORun3.hh");
    CHECK(nanoR3.find("CorrT1METJet_EmEF[kNanoArrayCapacity]") != std::string::npos,
          "include/NANORun3.hh declares CorrT1METJet_EmEF");
    CHECK(nanoR3.find("GetBranch(\"CorrT1METJet_EmEF\")") != std::string::npos,
          "include/NANORun3.hh conditionally binds CorrT1METJet_EmEF");

    const std::string abSrc = read_file_str("src/AnalysisBase.cc");
    const std::size_t firstPos = abSrc.find("CorrT1METJet_rawPt");
    const std::size_t secondPos = (firstPos == std::string::npos)
                                      ? std::string::npos
                                      : abSrc.find("CorrT1METJet_rawPt", firstPos + 1);
    CHECK(firstPos != std::string::npos && secondPos != std::string::npos,
          "src/AnalysisBase.cc wires CorrT1METJet_rawPt in BOTH NANOULBase and NANORun3 GetJetsMET");
  }

  if (g_fail == 0) {
    std::cout << "test_b2_corrt1metjet: PASS\n";
    return 0;
  }
  std::cerr << "test_b2_corrt1metjet: FAILED (" << g_fail << " checks)\n";
  return 1;
}
