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
  JecConfigReader::ConfigPaths cfg;
  cfg.ak4 = "data/JME/JecConfigAK4.json";
  cfg.ak8 = "";
  JecConfigReader::JecConfig::setDefaultPaths(cfg);
  auto& jcfg = JecConfigReader::JecConfig::defaultInstance();

  const double rho = 20.0;
  const JecApplication::MetInputs baseMet{100.0, 0.3};
  const JecApplication::SystematicOptions nomSyst{};

  // 1. Data: metNoJer is bit-identical to MET, and primary MET matches nullptr call
  {
    auto applierData = JecApplication::Applier::DataAK4(jcfg, "2018", "Era2018All", false, 321000.0);
    JecApplication::JetForMet j;
    j.rawPt = 35.0; j.eta = 0.5; j.phi = 0.8; j.area = 0.5;
    j.muonSubtrFactor = 0.0; j.chEmEf = 0.1; j.neEmEf = 0.1;

    TLorentzVector metRef = applierData.correctedMet(baseMet, {j}, {}, rho, nomSyst);
    TLorentzVector metNoJer;
    TLorentzVector metDual = applierData.correctedMet(baseMet, {j}, {}, rho, nomSyst, &metNoJer);
    CHECK(metDual.Pt() == metRef.Pt() && metDual.Phi() == metRef.Phi(),
          "Data primary MET with &metNoJer must be bit-identical to nullptr");
    CHECK(metNoJer.Pt() == metDual.Pt() && metNoJer.Phi() == metDual.Phi(),
          "Data MET_NoJER must be bit-identical to MET");
  }

  // 2. MC with nontrivial jerFactor != 1.0, including threshold-crossing jets
  {
    auto applierMc = JecApplication::Applier::McAK4(jcfg, "2018", false);
    const JecApplication::MetInputs m0{100.0, 0.0};

    // Jet A: well above 15 GeV both pre- and post-JER
    JecApplication::JetForMet jA;
    jA.rawPt = 30.0; jA.eta = 0.2; jA.phi = 0.0; jA.area = 0.5;
    jA.l1FactorOverride = 0.90; // ptL1 = 27.0
    jA.l2FactorOverride = 1.20; // ptNoJer = 32.4
    jA.jerFactor = 1.10;        // ptJer = 35.64

    // Jet B: crosses UP over 15 GeV only with JER (ptNoJer = 14.4 <= 15 < ptJer = 15.84)
    JecApplication::JetForMet jB;
    jB.rawPt = 12.0; jB.eta = 0.3; jB.phi = 0.0; jB.area = 0.5;
    jB.l1FactorOverride = 1.00; // ptL1 = 12.0
    jB.l2FactorOverride = 1.20; // ptNoJer = 14.4 (fails >15)
    jB.jerFactor = 1.10;        // ptJer = 15.84 (passes >15)

    // Jet C: crosses DOWN below 15 GeV with JER (ptNoJer = 15.6 > 15 >= ptJer = 14.04)
    JecApplication::JetForMet jC;
    jC.rawPt = 13.0; jC.eta = -0.3; jC.phi = 0.0; jC.area = 0.5;
    jC.l1FactorOverride = 1.00; // ptL1 = 13.0
    jC.l2FactorOverride = 1.20; // ptNoJer = 15.6 (passes >15)
    jC.jerFactor = 0.90;        // ptJer = 14.04 (fails >15)

    std::vector<JecApplication::JetForMet> jets{jA, jB, jC};
    std::vector<JecApplication::JerInputs> jers(3);

    TLorentzVector metRef = applierMc.correctedMet(m0, jets, jers, rho, nomSyst);
    TLorentzVector metNoJer;
    TLorentzVector metDual = applierMc.correctedMet(m0, jets, jers, rho, nomSyst, &metNoJer);

    CHECK(metDual.Pt() == metRef.Pt() && metDual.Phi() == metRef.Phi(),
          "MC primary MET with &metNoJer must be bit-identical to nullptr");

    const double expectedNoJer = 100.0 - (32.4 - 27.0) - (15.6 - 13.0); // jA + jC
    const double expectedJer   = 100.0 - (35.64 - 27.0) - (15.84 - 12.0); // jA + jB
    CHECK(std::fabs(metNoJer.Pt() - expectedNoJer) < 1e-6,
          "MC MET_NoJER must use exact pre-JER selection and (ptNoJer - ptL1)");
    CHECK(std::fabs(metDual.Pt() - expectedJer) < 1e-6,
          "MC primary MET must use exact post-JER selection and (ptJer - ptL1)");
    CHECK(std::fabs(metDual.Pt() - metNoJer.Pt()) > 1.0,
          "MC MET and MET_NoJER must differ when JER != 1");
  }

  // 3. Source wiring contract checks
  {
    const std::string abSrc = read_file_str("src/AnalysisBase.cc");
    CHECK(abSrc.find("forJVM ? nullptr : &p4CorrectedMET_NoJER") != std::string::npos,
          "NANORun3::GetJetsMET passes nullptr for metNoJerOut when forJVM is true");
    CHECK(abSrc.find("if (!forJVM)") != std::string::npos,
          "NANORun3::GetJetsMET guards m_MET_NoJER updates with if (!forJVM)");

    const std::string rnSrc = read_file_str("src/ReducedNtuple.cc");
    CHECK(rnSrc.find("tree->Branch(\"MET_NoJER\", &m_MET_NoJER);") != std::string::npos,
          "ReducedNtuple.cc branches MET_NoJER");
    CHECK(rnSrc.find("tree->Branch(\"MET_NoJER_phi\", &m_MET_NoJER_phi);") != std::string::npos,
          "ReducedNtuple.cc branches MET_NoJER_phi");
  }

  if (g_fail == 0) {
    std::cout << "test_b3_met_nojer: PASS\n";
    return 0;
  }
  std::cerr << "test_b3_met_nojer: FAILED (" << g_fail << " checks)\n";
  return 1;
}
