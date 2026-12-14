// Signal cross-section tables: for every label the declared number of points must equal the
// number of masses and the number of cross sections, the masses must increase, and a lookup
// at any mass must not read outside the tables.
// SOURCES: src/XsecTool.cc
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

// The tables are private static members. Everything XsecTool.hh includes is included above,
// so the define reaches only the class itself.
#define private public
#include "XsecTool.hh"
#undef private

static int failures = 0;
#define CHECK(cond, ...) do { if(!(cond)){ std::printf("FAIL "); std::printf(__VA_ARGS__); std::printf("\n"); failures++; } } while(0)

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

  if(failures == 0) std::printf("test_xsec_tables: PASS\n");
  else std::printf("test_xsec_tables: %d FAILURES\n", failures);
  return failures != 0;
}
