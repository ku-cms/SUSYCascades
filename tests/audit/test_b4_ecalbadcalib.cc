#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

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

static std::string extract_function_body(const std::string& src, const std::string& sig) {
  const std::size_t pos = src.find(sig);
  if (pos == std::string::npos) return "";
  const std::size_t open = src.find('{', pos);
  if (open == std::string::npos) return "";
  int depth = 0;
  for (std::size_t i = open; i < src.size(); ++i) {
    if (src[i] == '{') ++depth;
    else if (src[i] == '}') {
      --depth;
      if (depth == 0) return src.substr(open, i - open + 1);
    }
  }
  return "";
}

int main() {
  const std::string abHdr = read_file_str("include/AnalysisBase.hh");
  const std::string abSrc = read_file_str("src/AnalysisBase.cc");
  const std::string rnHdr = read_file_str("include/ReducedNtuple.hh");
  const std::string rnSrc = read_file_str("src/ReducedNtuple.cc");

  // 1. Flag_ecalBadCalibFilter removed from PassEventFilter() in both NANOULBase and NANORun3
  const std::string ulFilter = extract_function_body(abSrc, "AnalysisBase<NANOULBase>::PassEventFilter()");
  const std::string r3Filter = extract_function_body(abSrc, "AnalysisBase<NANORun3>::PassEventFilter()");
  CHECK(!ulFilter.empty(), "Found NANOULBase::PassEventFilter()");
  CHECK(!r3Filter.empty(), "Found NANORun3::PassEventFilter()");
  CHECK(ulFilter.find("Flag_ecalBadCalibFilter") == std::string::npos,
        "Flag_ecalBadCalibFilter removed from NANOULBase::PassEventFilter()");
  CHECK(r3Filter.find("Flag_ecalBadCalibFilter") == std::string::npos,
        "Flag_ecalBadCalibFilter removed from NANORun3::PassEventFilter()");

  // 2. PassEcalBadCalibFilter() declared & specialized for NANOULBase and NANORun3
  CHECK(abHdr.find("PassEcalBadCalibFilter()") != std::string::npos,
        "AnalysisBase.hh declares PassEcalBadCalibFilter()");
  const std::string ulEcal = extract_function_body(abSrc, "AnalysisBase<NANOULBase>::PassEcalBadCalibFilter()");
  const std::string r3Ecal = extract_function_body(abSrc, "AnalysisBase<NANORun3>::PassEcalBadCalibFilter()");
  CHECK(ulEcal.find("Flag_ecalBadCalibFilter") != std::string::npos,
        "NANOULBase::PassEcalBadCalibFilter() returns Flag_ecalBadCalibFilter");
  CHECK(r3Ecal.find("Flag_ecalBadCalibFilter") != std::string::npos,
        "NANORun3::PassEcalBadCalibFilter() returns Flag_ecalBadCalibFilter");

  // 3. Unconditionally branched as Flag_ecalBadCalibFilter in ReducedNtuple
  CHECK(rnHdr.find("bool m_Flag_ecalBadCalibFilter;") != std::string::npos,
        "ReducedNtuple.hh declares m_Flag_ecalBadCalibFilter");
  CHECK(rnSrc.find("tree->Branch(\"Flag_ecalBadCalibFilter\", &m_Flag_ecalBadCalibFilter);") != std::string::npos,
        "ReducedNtuple.cc unconditionally branches Flag_ecalBadCalibFilter");
  CHECK(rnSrc.find("m_Flag_ecalBadCalibFilter = AnalysisBase<Base>::PassEcalBadCalibFilter();") != std::string::npos,
        "ReducedNtuple.cc fills m_Flag_ecalBadCalibFilter");

  // 4. A3 x B7 HEM_Veto guard: id > 0 on Run 2 UL JVM jet veto
  CHECK(abSrc.find("if (id > 0 && m_year < 2019 && m_IsUL && !CurrentSystematic().IsNoJVM() && m_JMETool.IsJVMEnabled())") != std::string::npos,
        "A3 Run 2 UL JVM jet veto guarded by id > 0 so Jets_noID / HEM_Veto is not masked");

  if (g_fail == 0) {
    std::cout << "test_b4_ecalbadcalib: PASS\n";
    return 0;
  }
  std::cerr << "test_b4_ecalbadcalib: FAILED (" << g_fail << " checks)\n";
  return 1;
}
