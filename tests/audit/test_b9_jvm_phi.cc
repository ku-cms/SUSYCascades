// NEEDS: correctionlib
// Audit harness (B9): JvmApplication::VetoChecker must clamp phi into
// [-kMaxPhiInMap, kMaxPhiInMap] ([-3.1415926, 3.1415926]) instead of
// rejecting jets with |phi| in (3.1415926, pi] as outside the veto map.
#include "JvmApplication.hh"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

namespace {

struct TempDir {
  std::string path;
  std::vector<std::string> files;

  TempDir() {
    char tmpl[] = "/tmp/test_b9_jvm_phi_XXXXXX";
    char* d = mkdtemp(tmpl);
    if (!d) throw std::runtime_error("mkdtemp failed");
    path = d;
  }

  std::string write_file(const std::string& name, const std::string& content) {
    std::string full = path + "/" + name;
    std::ofstream out(full);
    if (!out) throw std::runtime_error("Failed to write " + full);
    out << content;
    out.close();
    files.push_back(full);
    return full;
  }

  ~TempDir() {
    for (const auto& f : files) std::remove(f.c_str());
    if (!path.empty()) rmdir(path.c_str());
  }
};

// Minimal correctionlib v2 jetvetomaps JSON with flow="error" at +/-3.1415926
// and veto regions near +/-pi: [-3.1415926, -3.0] and [3.0, 3.1415926].
std::string make_synthetic_jvm_json() {
  return R"JSON({
  "schema_version": 2,
  "corrections": [
    {
      "name": "Test_JVM",
      "version": 1,
      "inputs": [
        {"name": "type", "type": "string"},
        {"name": "eta", "type": "real"},
        {"name": "phi", "type": "real"}
      ],
      "output": {"name": "vetomaps", "type": "real"},
      "data": {
        "nodetype": "category",
        "input": "type",
        "content": [
          {
            "key": "jetvetomap",
            "value": {
              "nodetype": "binning",
              "input": "eta",
              "edges": [-5.191, 5.191],
              "flow": "error",
              "content": [
                {
                  "nodetype": "binning",
                  "input": "phi",
                  "edges": [-3.1415926, -3.0, 3.0, 3.1415926],
                  "flow": "error",
                  "content": [100.0, 0.0, 100.0]
                }
              ]
            }
          }
        ]
      }
    }
  ]
})JSON";
}

} // namespace

int main() {
  int fail = 0;
  TempDir tmp;
  const std::string jvm_path = tmp.write_file("jetvetomaps.json", make_synthetic_jvm_json());

  auto cs = correction::CorrectionSet::from_file(jvm_path);
  JvmApplication::VetoChecker checker(cs->at("Test_JVM"), "jetvetomap");

  // 1. Jets with |phi| slightly exceeding kMaxPhiInMap (3.1415926) up to pi:
  //    must clamp and evaluate inside veto (true), NOT return false or throw.
  for (double phi : {3.14159265, -3.14159265}) {
    bool in_veto = false;
    try {
      in_veto = checker.checkJetInVetoRegion(/*eta=*/0.5, phi, /*pt=*/30.0,
                                             /*jetId=*/6, /*chEmEF=*/0.1, /*neEmEF=*/0.1);
    } catch (const std::exception& e) {
      std::printf("FAIL [B9] phi=%.8f threw exception: %s\n", phi, e.what());
      fail++;
      continue;
    }
    if (!in_veto) {
      std::printf("FAIL [B9] phi=%.8f returned false, want true (clamped into veto bin)\n", phi);
      fail++;
    }
  }

  // 2. Normal in-range checks
  if (!checker.checkJetInVetoRegion(0.5, 3.05, 30.0, 6, 0.1, 0.1)) {
    std::printf("FAIL [B9] phi=3.05 inside veto returned false\n");
    fail++;
  }
  if (checker.checkJetInVetoRegion(0.5, 0.0, 30.0, 6, 0.1, 0.1)) {
    std::printf("FAIL [B9] phi=0.0 outside veto returned true\n");
    fail++;
  }

  // 3. Minimal selection cuts must still gate veto check
  if (checker.checkJetInVetoRegion(5.5, 3.05, 30.0, 6, 0.1, 0.1)) {
    std::printf("FAIL [B9] |eta|>5.191 should not veto\n");
    fail++;
  }
  if (checker.checkJetInVetoRegion(0.5, 3.05, 10.0, 6, 0.1, 0.1)) {
    std::printf("FAIL [B9] pt<15 should not veto\n");
    fail++;
  }
  if (checker.checkJetInVetoRegion(0.5, 3.05, 30.0, 2, 0.1, 0.1)) {
    std::printf("FAIL [B9] jetId<6 should not veto\n");
    fail++;
  }
  if (checker.checkJetInVetoRegion(0.5, 3.05, 30.0, 6, 0.5, 0.45)) {
    std::printf("FAIL [B9] chEmEF+neEmEF>=0.9 should not veto\n");
    fail++;
  }

  std::printf(fail ? "test_b9_jvm_phi: %d FAILURES\n" : "test_b9_jvm_phi: PASS\n", fail);
  return fail ? 1 : 0;
}
