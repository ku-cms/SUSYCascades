// SOURCES: src/Systematics.cc src/JMETool.cc src/FormulaBin.cc src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// NEEDS: roofit
// Audit regression test (A3): Run 2 UL jet-level veto maps + KUAnalysis_NoJVM tree.
#include "JMETool.hh"
#include "JecApplication.hh"
#include "JecConfigReader.hh"
#include "JvmApplication.hh"
#include "JvmConfigReader.hh"
#include "Systematics.hh"

#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

int main() {
  int fail = 0;

  // 1. JvmConfigReader for 2016Pre, 2016Post, 2017, 2018 must use "jetvetomap"
  JvmConfigReader::setConfigPath("data/JME/JvmConfig.json", /*reload=*/true);
  struct EraCheck {
    const char* yearKey;
    double vetoEta;
    double vetoPhi;
    const char* desc;
  };
  const std::vector<EraCheck> eras = {
    {"2016Pre",  0.566, -2.400, "2016Pre HBM2/HBP12/QIE11 veto bin"},
    {"2016Post", 0.566, -2.400, "2016Post HBM2/HBP12/QIE11 veto bin"},
    {"2017",     1.087,  2.836, "2017 HEP17/HBPW89 veto bin"},
    {"2018",    -2.000, -1.200, "2018 HEM15/16 veto bin"},
  };

  for (const auto& e : eras) {
    JvmConfigReader::Jvm jvm;
    try {
      jvm = JvmConfigReader::getJvmForYear(e.yearKey);
    } catch (const std::exception& ex) {
      std::printf("FAIL [A3] getJvmForYear(%s) threw: %s\n", e.yearKey, ex.what());
      fail++;
      continue;
    }
    if (!jvm.use) {
      std::printf("FAIL [A3] %s jvm.use is false\n", e.yearKey);
      fail++;
      continue;
    }
    if (jvm.key != "jetvetomap") {
      std::printf("FAIL [A3] %s jvmKeyName is '%s', want 'jetvetomap'\n",
                  e.yearKey, jvm.key.c_str());
      fail++;
    }

    // 2. Verify VetoChecker / JMETool loads CVMFS Run 2 UL jetvetomaps.json.gz
    JMETool tool;
    tool.SetupJVM(jvm);
    if (!tool.IsJVMEnabled()) {
      std::printf("FAIL [A3] %s JMETool::IsJVMEnabled() is false after SetupJVM\n", e.yearKey);
      fail++;
    }
    // Vetoed bin must return true (pt, eta, phi, jetID, ChEmEF, NeEmEF)
    if (!tool.JetInJVM(30.0, e.vetoEta, e.vetoPhi, 6, 0.1, 0.1)) {
      std::printf("FAIL [A3] %s %s (eta=%.3f, phi=%.3f) not vetoed\n",
                  e.yearKey, e.desc, e.vetoEta, e.vetoPhi);
      fail++;
    }
    // Clean central bin (0.0, 0.0) must NOT be vetoed
    if (tool.JetInJVM(30.0, 0.0, 0.0, 6, 0.1, 0.1)) {
      std::printf("FAIL [A3] %s clean central bin (0, 0) unexpectedly vetoed\n", e.yearKey);
      fail++;
    }
    // Jet quality gates must return false even in veto bin
    if (tool.JetInJVM(14.9, e.vetoEta, e.vetoPhi, 6, 0.1, 0.1)) {
      std::printf("FAIL [A3] %s pt<15 should not veto\n", e.yearKey);
      fail++;
    }
    if (tool.JetInJVM(30.0, e.vetoEta, e.vetoPhi, 2, 0.1, 0.1)) {
      std::printf("FAIL [A3] %s jetId<6 should not veto\n", e.yearKey);
      fail++;
    }
    if (tool.JetInJVM(30.0, e.vetoEta, e.vetoPhi, 6, 0.5, 0.45)) {
      std::printf("FAIL [A3] %s chEmEF+neEmEF>=0.9 should not veto\n", e.yearKey);
      fail++;
    }
    // Phi boundary clamping (+/-3.1415927) must not throw
    for (double phi : {3.1415927, -3.1415927}) {
      try {
        (void)tool.JetInJVM(30.0, 0.0, phi, 6, 0.1, 0.1);
      } catch (const std::exception& ex) {
        std::printf("FAIL [A3] %s phi=%.7f threw: %s\n", e.yearKey, phi, ex.what());
        fail++;
      }
    }
  }

  // Uninitialized JMETool::JetInJVM must safely return false without crashing
  {
    JMETool uninitTool;
    if (uninitTool.IsJVMEnabled()) {
      std::printf("FAIL [A3] uninitialized JMETool::IsJVMEnabled() is true\n");
      fail++;
    }
    if (uninitTool.JetInJVM(30.0, -2.0, -1.2, 6, 0.1, 0.1)) {
      std::printf("FAIL [A3] uninitialized JMETool::JetInJVM returned true\n");
      fail++;
    }
  }

  // 3. Systematic::NoJVM() is single-sided (!IsUp() && !IsDown()),
  //    TreeName("KUAnalysis") == "KUAnalysis_NoJVM", and distinct from Default().
  {
    const Systematic& nojvm = Systematic::NoJVM();
    if (nojvm.IsUp() || nojvm.IsDown()) {
      std::printf("FAIL [A3] Systematic::NoJVM() must be single-sided (!IsUp && !IsDown)\n");
      fail++;
    }
    if (nojvm.TreeName("KUAnalysis") != "KUAnalysis_NoJVM") {
      std::printf("FAIL [A3] NoJVM TreeName is '%s', want 'KUAnalysis_NoJVM'\n",
                  nojvm.TreeName("KUAnalysis").c_str());
      fail++;
    }
    if (nojvm == Systematic::Default() || nojvm.IsDefault()) {
      std::printf("FAIL [A3] Systematic::NoJVM() must be distinct from Default()\n");
      fail++;
    }
    SystematicsTool sysTool;
    if (sysTool.GetTreeSystematics().Contains("NoJVM")) {
      std::printf("FAIL [A3] NoJVM must not be in generic GetTreeSystematics()\n");
      fail++;
    }
  }

  // 4. Excluding a JVM-vetoed jet (rawPt = 0.0, jerFactor = 1.0) removes BOTH
  //    its Type-1 JEC shift (MET_NoJER & MET) and its JER smearing (MET)
  //    compared to the un-vetoed (NoJVM) baseline.
  {
    JMETool tool2018;
    tool2018.SetupJVM(JvmConfigReader::getJvmForYear("2018"));

    JecConfigReader::ConfigPaths cfg;
    cfg.ak4 = "data/JME/JecConfigAK4.json";
    cfg.ak8 = "";
    JecConfigReader::JecConfig::setDefaultPaths(cfg);
    auto& jcfg = JecConfigReader::JecConfig::defaultInstance();
    auto applierMc = JecApplication::Applier::McAK4(jcfg, "2018", false);

    const double rho = 20.0;
    const JecApplication::MetInputs rawMet{100.0, 0.2};
    const JecApplication::SystematicOptions nomSyst{};

    // Clean jet at (eta=0.0, phi=0.0) -- not in 2018 JVM
    JecApplication::JetForMet jClean;
    jClean.rawPt = 40.0;
    jClean.eta = 0.0;
    jClean.phi = 0.0;
    jClean.area = 0.5;
    jClean.l1FactorOverride = 0.90;  // ptL1 = 36.0
    jClean.l2FactorOverride = 1.15;  // ptNoJer = 41.4
    jClean.jerFactor = 1.05;         // ptJer = 43.47

    // Vetoed jet in 2018 HEM15/16 bin (eta=-2.0, phi=-1.2)
    JecApplication::JetForMet jVeto;
    jVeto.rawPt = 50.0;
    jVeto.eta = -2.0;
    jVeto.phi = -1.2;
    jVeto.area = 0.5;
    jVeto.l1FactorOverride = 0.95;   // ptL1 = 47.5
    jVeto.l2FactorOverride = 1.25;   // ptNoJer = 59.375
    jVeto.jerFactor = 1.15;          // ptJer = 68.28125

    if (tool2018.JetInJVM(43.47, jClean.eta, jClean.phi, 6, 0.1, 0.1)) {
      std::printf("FAIL [A3-MET] clean jet unexpectedly flagged by 2018 JVM\n");
      fail++;
    }
    if (!tool2018.JetInJVM(68.28, jVeto.eta, jVeto.phi, 6, 0.1, 0.1)) {
      std::printf("FAIL [A3-MET] HEM15/16 jet not flagged by 2018 JVM\n");
      fail++;
    }

    // Baseline (NoJVM): both jets propagate into MET and MET_NoJER
    std::vector<JecApplication::JetForMet> jetsNoJvm{jClean, jVeto};
    std::vector<JecApplication::JerInputs> jers2(2);
    TLorentzVector metNoJer_NoJvm;
    TLorentzVector met_NoJvm = applierMc.correctedMet(rawMet, jetsNoJvm, jers2, rho, nomSyst, &metNoJer_NoJvm);

    // JVM-excluded: mirror AnalysisBase<NANOULBase>::GetJetsMET
    std::vector<JecApplication::JetForMet> jetsJvm = jetsNoJvm;
    jetsJvm[1].rawPt = 0.0;
    jetsJvm[1].jerFactor = 1.0;
    TLorentzVector metNoJer_Jvm;
    TLorentzVector met_Jvm = applierMc.correctedMet(rawMet, jetsJvm, jers2, rho, nomSyst, &metNoJer_Jvm);

    // Reference: only the clean jet present
    std::vector<JecApplication::JetForMet> jetsCleanOnly{jClean};
    std::vector<JecApplication::JerInputs> jers1(1);
    TLorentzVector metNoJer_CleanOnly;
    TLorentzVector met_CleanOnly = applierMc.correctedMet(rawMet, jetsCleanOnly, jers1, rho, nomSyst, &metNoJer_CleanOnly);

    // JVM-excluded MET and MET_NoJER must match clean-jet-only exactly
    if (std::fabs(met_Jvm.Px() - met_CleanOnly.Px()) > 1e-12 ||
        std::fabs(met_Jvm.Py() - met_CleanOnly.Py()) > 1e-12) {
      std::printf("FAIL [A3-MET] JVM-excluded MET (%.6f, %.6f) != clean-only (%.6f, %.6f)\n",
                  met_Jvm.Px(), met_Jvm.Py(), met_CleanOnly.Px(), met_CleanOnly.Py());
      fail++;
    }
    if (std::fabs(metNoJer_Jvm.Px() - metNoJer_CleanOnly.Px()) > 1e-12 ||
        std::fabs(metNoJer_Jvm.Py() - metNoJer_CleanOnly.Py()) > 1e-12) {
      std::printf("FAIL [A3-MET] JVM-excluded MET_NoJER (%.6f, %.6f) != clean-only (%.6f, %.6f)\n",
                  metNoJer_Jvm.Px(), metNoJer_Jvm.Py(), metNoJer_CleanOnly.Px(), metNoJer_CleanOnly.Py());
      fail++;
    }

    // Type-1 JEC shift removed from MET_NoJER compared to NoJVM baseline
    const double dJecPx = metNoJer_Jvm.Px() - metNoJer_NoJvm.Px();
    const double dJecPy = metNoJer_Jvm.Py() - metNoJer_NoJvm.Py();
    const double expectedJecMag = 59.375 - 47.5;  // ptNoJer - ptL1
    if (std::fabs(std::hypot(dJecPx, dJecPy) - expectedJecMag) > 1e-6) {
      std::printf("FAIL [A3-MET] Type-1 JEC shift removed = %.6f, want %.6f\n",
                  std::hypot(dJecPx, dJecPy), expectedJecMag);
      fail++;
    }

    // JER smearing shift removed from (MET - MET_NoJER) compared to NoJVM baseline
    const double jerNoJvmPx = met_NoJvm.Px() - metNoJer_NoJvm.Px();
    const double jerNoJvmPy = met_NoJvm.Py() - metNoJer_NoJvm.Py();
    const double jerJvmPx   = met_Jvm.Px() - metNoJer_Jvm.Px();
    const double jerJvmPy   = met_Jvm.Py() - metNoJer_Jvm.Py();
    const double expectedJerMag = 68.28125 - 59.375;  // ptJer - ptNoJer
    const double removedJerMag = std::hypot(jerJvmPx - jerNoJvmPx, jerJvmPy - jerNoJvmPy);
    if (std::fabs(removedJerMag - expectedJerMag) > 1e-6) {
      std::printf("FAIL [A3-MET] JER smearing shift removed = %.6f, want %.6f\n",
                  removedJerMag, expectedJerMag);
      fail++;
    }

    // Source wiring check in AnalysisBase<NANOULBase>::GetJetsMET
    std::ifstream abFile("src/AnalysisBase.cc");
    std::ostringstream abBuf;
    abBuf << abFile.rdbuf();
    const std::string abSrc = abBuf.str();
    if (abSrc.find("jetsForMet[i].rawPt = 0.0;") == std::string::npos ||
        abSrc.find("jetsForMet[i].jerFactor = 1.0;") == std::string::npos) {
      std::printf("FAIL [A3-MET] AnalysisBase.cc missing jetsForMet[i] zeroing in Run 2 UL JVM block\n");
      fail++;
    }
  }

  std::printf(fail ? "test_a3_run2_jvm: %d FAILURES\n" : "test_a3_run2_jvm: PASS\n", fail);
  return fail ? 1 : 0;
}
