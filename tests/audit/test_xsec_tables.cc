// Signal & background cross-section tables, interpolation, routing, and XSDB conflict resolution.
// SOURCES: src/XsecTool.cc
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>
#include <nlohmann/json.hpp>

// The tables are private static members. Everything XsecTool.hh includes is included above,
// so the define reaches only the class itself.
#define private public
#include "XsecTool.hh"
#undef private

static int failures = 0;
#define CHECK(cond, ...) do { if(!(cond)){ std::printf("FAIL "); std::printf(__VA_ARGS__); std::printf("\n"); failures++; } } while(0)

struct TempDirGuard {
  std::string path;
  explicit TempDirGuard(const char* tmpl) {
    std::string buf(tmpl);
    char* res = mkdtemp(&buf[0]);
    if (res) path = res;
  }
  ~TempDirGuard() {
    if (!path.empty()) {
      std::remove((path + "/xsdb_test.json").c_str());
      rmdir(path.c_str());
    }
  }
};

int main(){
  for(const auto& [label, n] : XsecTool::m_N_SMS){
    const size_t nmass = XsecTool::m_Label2Mass_SMS.count(label) ? XsecTool::m_Label2Mass_SMS[label].size() : 0;
    const size_t nxsec = XsecTool::m_Label2Xsec_SMS.count(label) ? XsecTool::m_Label2Xsec_SMS[label].size() : 0;
    CHECK(nmass == size_t(n) && nxsec == size_t(n), "%s: declared %d points, %zu masses, %zu cross sections",
          label.c_str(), n, nmass, nxsec);
    if(nmass == 0) continue;
    const auto& m = XsecTool::m_Label2Mass_SMS[label];
    bool increasing = true;
    for(size_t i = 1; i < m.size(); i++) if(!(m[i] > m[i-1])) increasing = false;
    CHECK(increasing, "%s: masses are not strictly increasing", label.c_str());
  }

  // Lookups through the public interface (ASan reports any read outside a table).
  XsecTool tool;
  struct Case { const char* dataset; bool run3; double mass; };
  const Case cases[] = {
    {"SMS-TChiWZ_Bin-genHT-50-genMET-80_TuneCP5_13p6TeV_madgraphMLM-pythia8", true, 100.},
    {"SMS-TChiWZ_Bin-genHT-50-genMET-80_TuneCP5_13p6TeV_madgraphMLM-pythia8", true, 500.},
    {"SMS-TChiWZ_genHT-50_genMET-80_TuneCP5_13TeV-madgraphMLM-pythia8", false, 300.},
    {"SMS-TChiWW_genHT-50_genMET-80_TuneCP5_13p6TeV_madgraphMLM-pythia8", true, 200.},
    {"SMS-TSlepSlep_Bin-genHT-50-genMET-80_TuneCP5_13p6TeV_madgraphMLM-pythia8", true, 200.},
    {"SMS-T2tt_mStop-400to1200_TuneCP5_13TeV-madgraphMLM-pythia8", false, 600.},
    {"SMS-T1tttt_TuneCP5_13TeV-madgraphMLM-pythia8", false, 1500.},
  };
  for(const Case& c : cases){
    const double first = tool.GetXsec_SMS(c.dataset, c.mass, c.run3);
    CHECK(std::isfinite(first) && first > 0., "GetXsec_SMS(%s, %.0f, run3=%d) = %g", c.dataset, c.mass, c.run3, first);
    for(int i = 0; i < 3; i++)
      CHECK(tool.GetXsec_SMS(c.dataset, c.mass, c.run3) == first, "GetXsec_SMS(%s, %.0f) not reproducible", c.dataset, c.mass);
  }
  for(unsigned int code : {111u, 211u, 121u, 221u, 112u, 212u, 122u, 222u, 113u, 213u, 123u, 223u}){
    const double xs = tool.GetXsec_SMS_code("SlepSnu_Cascade_test", 300., code, true);
    CHECK(std::isfinite(xs) && xs > 0., "GetXsec_SMS_code(Cascade, 300, code %u, run3) = %g", code, xs);
  }

  // --- Phase 3A (E1/E2/E3) checks ---

  // 1. Log-log midpoint interpolation check (C1C1_wino_Run3 at 125 GeV between 100 and 150 GeV)
  {
    const auto& m = XsecTool::m_Label2Mass_SMS.at("C1C1_wino_Run3");
    const auto& x = XsecTool::m_Label2Xsec_SMS.at("C1C1_wino_Run3");
    const double mp = 125.0;
    size_t bi = 0;
    while (bi + 1 < m.size() && mp > m[bi + 1]) ++bi;
    const double x1 = m[bi], x2 = m[bi + 1], y1 = x[bi], y2 = x[bi + 1];
    const double t = std::log(mp / x1) / std::log(x2 / x1);
    const double expected_loglog = std::exp((1.0 - t) * std::log(y1) + t * std::log(y2));
    const double got = tool.GetXsec_SMS("C1C1_wino", mp, true);
    CHECK(std::fabs(got - expected_loglog) / expected_loglog < 1e-9,
          "Log-log interpolation at 125 GeV: got=%g expected=%g", got, expected_loglog);
  }

  // 2. else-if routing: T5 substring must not overwrite TChiWZ
  {
    const double ref = tool.GetXsec_SMS("C1N2_wino", 200., true);
    const double got = tool.GetXsec_SMS("SMS-TChiWZ_Bin-genHT-50-genMET-80_T5_test", 200., true);
    CHECK(ref > 0. && std::fabs(got - ref) < 1e-12,
          "Routing collision TChiWZ+T5: got=%g expected=%g", got, ref);
  }

  // 3. Run 3 Higgsino tables & extended StopStop (1750 GeV)
  {
    const double c1n2_r3 = tool.GetXsec_SMS("C1N2_hino", 200., true);
    const double n1n2_r3 = tool.GetXsec_SMS("N1N2_hino", 200., true);
    const double stop_1750 = tool.GetXsec_SMS("SMS-T2tt_test", 1750., false);
    CHECK(c1n2_r3 > 0., "C1N2_hino_Run3(200) = %g (expected > 0)", c1n2_r3);
    CHECK(n1n2_r3 > 0., "N1N2_hino_Run3(200) = %g (expected > 0)", n1n2_r3);
    CHECK(stop_1750 > 0., "StopStop(1750) = %g (expected > 0)", stop_1750);
  }

  // 4. 526/576 -> 525/575 GeV fallback & C1C1_higgsino in GetXsec_Higgsino
  {
    XsecTool htool;
    htool.m_Label2Xsec_Higgsino["C1N2_higgsino"][{50000, 52500}] = 1.234;
    htool.m_Label2Xsec_Higgsino["C1N2_higgsino"][{50000, 57500}] = 0.567;
    htool.m_Label2Xsec_Higgsino["C1C1_higgsino"][{50000, 52500}] = 0.888;
    const double x526 = htool.GetXsec_Higgsino("Higgsino-N2C1", 50000, 52600, false);
    const double x576 = htool.GetXsec_Higgsino("Higgsino-N2C1", 50000, 57600, false);
    const double xc1c1 = htool.GetXsec_Higgsino("Higgsino-C1C1", 50000, 52500, false);
    CHECK(std::fabs(x526 - 1.234) < 1e-12, "Higgsino 526->525 fallback: got=%g expected=1.234", x526);
    CHECK(std::fabs(x576 - 0.567) < 1e-12, "Higgsino 576->575 fallback: got=%g expected=0.567", x576);
    CHECK(std::fabs(xc1c1 - 0.888) < 1e-12, "Higgsino C1C1 routing: got=%g expected=0.888", xc1c1);
  }

  // 5. XSDB ResolveXsecConflict: NNLO > unknown, and Summer22EE vs Summer22 MCM match (RAII mkdtemp)
  {
    TempDirGuard tmp("/tmp/test_xsdb_XXXXXX");
    CHECK(!tmp.path.empty(), "mkdtemp failed");
    const std::string jpath = tmp.path + "/xsdb_test.json";
    {
      std::ofstream out(jpath);
      out << R"([
        {"process_name":"TestAccProc_P3A","cross_section":"99.0","accuracy":"unknown","MCM":"SMP-Run3Summer22MiniAODv4-00001","total_uncertainty":"0.01"},
        {"process_name":"TestAccProc_P3A","cross_section":"12.5","accuracy":"NNLO","MCM":"SMP-Run3Summer22MiniAODv4-00002","total_uncertainty":"0.50"},
        {"process_name":"TestEraProc_P3A","cross_section":"10.0","accuracy":"NLO","MCM":"SMP-Run3Summer22MiniAODv4-00003","total_uncertainty":"0.01"},
        {"process_name":"TestEraProc_P3A","cross_section":"20.0","accuracy":"NLO","MCM":"SMP-Run3Summer22EEMiniAODv4-00004","total_uncertainty":"0.50"}
      ])";
    }
    XsecTool xee;
    xee.SetFileTag("Summer22EE_130X");
    xee.UpdateXsecFromJSON(jpath);
    const double acc_xs = xee.GetXsec_BKG("TestAccProc_P3A");
    const double era_ee = xee.GetXsec_BKG("TestEraProc_P3A");
    CHECK(std::fabs(acc_xs - 12500.0) < 1e-6, "XSDB accuracy NNLO > unknown: got=%g expected=12500.0 (fb)", acc_xs);
    CHECK(std::fabs(era_ee - 20000.0) < 1e-6, "XSDB MCM match Summer22EE: got=%g expected=20000.0 (fb)", era_ee);

    XsecTool::m_Label2Xsec_BKG.erase("TestEraProc_P3A");
    XsecTool x22;
    x22.SetFileTag("Summer22_130X");
    x22.UpdateXsecFromJSON(jpath);
    const double era_22 = x22.GetXsec_BKG("TestEraProc_P3A");
    CHECK(std::fabs(era_22 - 10000.0) < 1e-6, "XSDB MCM match Summer22 (no EE prefix collision): got=%g expected=10000.0 (fb)", era_22);

    XsecTool::m_Label2Xsec_BKG.erase("TestAccProc_P3A");
    XsecTool::m_Label2Xsec_BKG.erase("TestEraProc_P3A");
  }

  // 6. CRITICAL ZACH GUARD: all 3 SlepSnuCascade_* entries must remain 56.26
  {
    const char* c1 = "SlepSnuCascade_MN1-220_MN2-260_MC1-240_TuneCP5_13p6TeV_madgraphMLM-pythia8";
    const char* c2 = "SlepSnuCascade_MN1-260_MN2-280_MC1-270_TuneCP5_13p6TeV_madgraphMLM-pythia8";
    const char* c3 = "SlepSnuCascade_MN1-270_MN2-280_MC1-275_TuneCP5_13p6TeV_madgraphMLM-pythia8";
    CHECK(std::fabs(tool.GetXsec_Cascades(c1, 260., true) - 56.26) < 1e-12, "Zach guard c1=%g != 56.26", tool.GetXsec_Cascades(c1, 260., true));
    CHECK(std::fabs(tool.GetXsec_Cascades(c2, 280., true) - 56.26) < 1e-12, "Zach guard c2=%g != 56.26", tool.GetXsec_Cascades(c2, 280., true));
    CHECK(std::fabs(tool.GetXsec_Cascades(c3, 280., true) - 56.26) < 1e-12, "Zach guard c3=%g != 56.26", tool.GetXsec_Cascades(c3, 280., true));
  }

  // 7. Background override spot checks (E3; GetXsec_BKG returns fb = 1000 * pb)
  {
    const double stw = tool.GetXsec_BKG("ST_tW_top_5f_NoFullyHadronicDecays_TuneCP5_13TeV-powheg-pythia8");
    const double vhgg = tool.GetXsec_BKG("VHtoGG_M-125_TuneCP5_13p6TeV_amcatnloFXFX-madspin-pythia8");
    const double tt3j = tool.GetXsec_BKG("TTto2L2Nu-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8");
    CHECK(std::fabs(stw - 19560.0) < 1e-6, "BKG ST_tW_top_NoFullyHad=%g expected=19560.0 (fb)", stw);
    CHECK(std::fabs(vhgg - 5.450) < 1e-6, "BKG VHtoGG=%g expected=5.450 (fb)", vhgg);
    CHECK(std::fabs(tt3j - 98100.0) < 1e-6, "BKG TTto2L2Nu-3Jets=%g expected=98100.0 (fb)", tt3j);
  }

  if(failures == 0) std::printf("test_xsec_tables: PASS\n");
  else std::printf("test_xsec_tables: %d FAILURES\n", failures);
  return failures != 0;
}
