// SOURCES: src/JSONTool.cc
// Audit harness (F1): JSONTool::BuildMap must parse multi-line RFC-8259 JSON
// (including 2026 golden JSON) and merged GRLs with exact certified lumi counts,
// and fail loudly (std::runtime_error) on missing, malformed, or empty GRLs.
#include "JSONTool.hh"
#include <nlohmann/json.hpp>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

struct TempDir {
  std::string path;
  std::vector<std::string> files;

  TempDir() {
    char tmpl[] = "/tmp/test_f1_grl_json_XXXXXX";
    char* d = mkdtemp(tmpl);
    if (!d) throw std::runtime_error("mkdtemp failed");
    path = d;
  }

  std::string make_file(const std::string& name) {
    std::string full = path + "/" + name;
    files.push_back(full);
    return full;
  }

  ~TempDir() {
    for (const auto& f : files) std::remove(f.c_str());
    if (!path.empty()) rmdir(path.c_str());
  }
};

static std::string repo_root() {
  std::string f = __FILE__;
  const std::string suffix = "tests/audit/test_f1_grl_json.cc";
  if (f.size() >= suffix.size() && f.compare(f.size() - suffix.size(), suffix.size(), suffix) == 0) {
    return f.substr(0, f.size() - suffix.size());
  }
  return "./";
}

static size_t verify_grl(const std::string& json_path, const nlohmann::json& expected, int& fail, const char* label) {
  JSONTool jt;
  jt.BuildMap(json_path);

  std::map<int, std::set<int>> good_lumis;
  for (const auto& [srun, ranges] : expected.items()) {
    int run = std::stoi(srun);
    for (const auto& rng : ranges) {
      int beg = rng[0].get<int>();
      int end = rng[1].get<int>();
      for (int l = beg; l <= end; ++l) good_lumis[run].insert(l);
    }
  }

  size_t total_checked = 0;
  for (const auto& [run, lumis] : good_lumis) {
    for (int l : lumis) {
      if (!jt.IsGood(run, l)) {
        if (fail < 10) std::printf("FAIL [%s] missed certified run=%d lumi=%d\n", label, run, l);
        fail++;
      }
      total_checked++;
    }
    // Check boundary lumis just outside certified ranges
    int min_l = *lumis.begin();
    int max_l = *lumis.rbegin();
    if (min_l > 0 && lumis.count(min_l - 1) == 0 && jt.IsGood(run, min_l - 1)) {
      if (fail < 10) std::printf("FAIL [%s] false positive run=%d lumi=%d\n", label, run, min_l - 1);
      fail++;
    }
    if (jt.IsGood(run, max_l + 1)) {
      if (fail < 10) std::printf("FAIL [%s] false positive run=%d lumi=%d\n", label, run, max_l + 1);
      fail++;
    }
  }
  // Check an uncertified run
  if (jt.IsGood(999999, 1)) {
    std::printf("FAIL [%s] false positive on uncertified run 999999\n", label);
    fail++;
  }
  return total_checked;
}

static void expect_runtime_error(const std::string& json_path, const char* label, int& fail) {
  JSONTool jt;
  bool threw = false;
  try {
    jt.BuildMap(json_path);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  if (!threw) {
    std::printf("FAIL [%s] expected std::runtime_error for %s\n", label, json_path.c_str());
    fail++;
  }
}

int main() {
  int fail = 0;
  TempDir tmp;
  const std::string grl_dir = repo_root() + "json/GoodRunList/";

  const std::vector<std::string> txt_files = {
    "Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt",
    "Cert_294927-306462_13TeV_UL2017_Collisions17_GoldenJSON.txt",
    "Cert_314472-325175_13TeV_Legacy2018_Collisions18_JSON.txt",
    "Cert_Collisions2022_355100_362760_Golden.txt",
    "Cert_Collisions2023_366442_370790_Golden.txt",
    "Cert_Collisions2024_378981_386951_Golden.txt",
    "Cert_Collisions2025_391658_398903_Golden.txt",
  };
  const std::string json_2026_path = grl_dir + "Cert_Collisions2026_401624_403937_golden.json";

  // 1. Parse multi-line 2026 golden JSON directly
  nlohmann::json j2026;
  {
    std::ifstream f(json_2026_path);
    j2026 = nlohmann::json::parse(f);
  }
  size_t lumis_2026 = verify_grl(json_2026_path, j2026, fail, "2026-multiline");
  if (lumis_2026 != 64150) {
    std::printf("FAIL 2026 lumi count=%zu (expected 64150)\n", lumis_2026);
    fail++;
  }

  // 2. Merge <=2025 (*.txt) and verify exact count = 1,443,218
  nlohmann::json j2025 = nlohmann::json::object();
  for (const auto& fn : txt_files) {
    std::ifstream f(grl_dir + fn);
    nlohmann::json part = nlohmann::json::parse(f);
    for (const auto& [k, v] : part.items()) {
      if (j2025.contains(k)) {
        std::printf("FAIL duplicate run %s across <=2025 GRL files\n", k.c_str());
        fail++;
      }
      j2025[k] = v;
    }
  }
  const std::string tmp_2025 = tmp.make_file("test_f1_grl_upto2025.json");
  {
    std::ofstream out(tmp_2025);
    out << j2025.dump();
  }
  size_t lumis_2025 = verify_grl(tmp_2025, j2025, fail, "upto-2025");
  if (lumis_2025 != 1443218) {
    std::printf("FAIL <=2025 lumi count=%zu (expected 1443218)\n", lumis_2025);
    fail++;
  }

  // 3. Merge all (*.txt + 2026 *.json) and verify grand total = 1,507,368
  nlohmann::json jall = j2025;
  for (const auto& [k, v] : j2026.items()) {
    if (jall.contains(k)) {
      std::printf("FAIL duplicate run %s between <=2025 and 2026 GRL files\n", k.c_str());
      fail++;
    }
    jall[k] = v;
  }
  const std::string tmp_all = tmp.make_file("test_f1_grl_all.json");
  {
    std::ofstream out(tmp_all);
    out << jall.dump(2);  // pretty-printed multi-line
  }
  size_t lumis_all = verify_grl(tmp_all, jall, fail, "merged-all");
  if (lumis_all != 1507368) {
    std::printf("FAIL merged lumi count=%zu (expected 1507368)\n", lumis_all);
    fail++;
  }

  // 4. Error handling: old-style concatenated multi-object GRL, missing file, empty {}, non-object []
  const std::string tmp_old = tmp.make_file("old_style_GRL_JSON.txt");
  {
    std::ofstream out(tmp_old);
    out << R"({"355100": [[1, 10]]}{"401624": [[1, 5]]})" << "\n";
  }
  expect_runtime_error(tmp_old, "old-style-multi-object", fail);

  expect_runtime_error(tmp.path + "/nonexistent_grl.json", "missing-file", fail);

  const std::string tmp_empty = tmp.make_file("empty_grl.json");
  {
    std::ofstream out(tmp_empty);
    out << "{}\n";
  }
  expect_runtime_error(tmp_empty, "empty-object", fail);

  const std::string tmp_array = tmp.make_file("non_object_grl.json");
  {
    std::ofstream out(tmp_array);
    out << "[]\n";
  }
  expect_runtime_error(tmp_array, "non-object", fail);

  std::printf("test_f1_grl_json: lumis_2025=%zu lumis_2026=%zu lumis_all=%zu\n",
              lumis_2025, lumis_2026, lumis_all);
  std::printf(fail ? "test_f1_grl_json: %d FAILURES\n" : "test_f1_grl_json: PASS\n", fail);
  return fail ? 1 : 0;
}
