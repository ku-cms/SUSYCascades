// SOURCES: src/Systematics.cc src/JMETool.cc src/FormulaBin.cc src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// NEEDS: roofit
// Audit regression test (A3): Run 2 UL jet-level veto maps + KUAnalysis_NoJVM tree.
#include "JMETool.hh"
#include "JvmApplication.hh"
#include "JvmConfigReader.hh"
#include "Systematics.hh"

#include <cstdio>
#include <exception>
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

  std::printf(fail ? "test_a3_run2_jvm: %d FAILURES\n" : "test_a3_run2_jvm: PASS\n", fail);
  return fail ? 1 : 0;
}
