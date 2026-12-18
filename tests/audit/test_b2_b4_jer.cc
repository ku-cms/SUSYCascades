// SOURCES: src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// Audit harness (B2, B3, B4, B6):
//   - B2: JER ScaleFactor lookup uses 2-arg {eta, pt} directly with additive
//         SFUncertainty (sf + sfUnc, std::max(0.0, sf - sfUnc)) and throws on
//         missing sfUncertainty when up/down is requested.
//   - B3: Applier::correctedMet reuses precomputed JetForMet::jerFactor (> 0).
//   - B4: EE horn rule returns 1.0 for unmatched jets with pt < 50 and 2.5 < |eta| < 3.0.
//   - B6: 64-bit EventID > INT_MAX is deterministic and UBSan-clean.
#include "JecApplication.hh"
#include "JecConfigReader.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unistd.h>
#include <vector>

namespace {

struct TempDir {
  std::string path;
  std::vector<std::string> files;

  TempDir() {
    char tmpl[] = "/tmp/test_b2_b4_jer_XXXXXX";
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

std::string repo_root() {
  std::string f = __FILE__;
  const std::string suffix = "tests/audit/test_b2_b4_jer.cc";
  if (f.size() >= suffix.size() &&
      f.compare(f.size() - suffix.size(), suffix.size(), suffix) == 0) {
    return f.substr(0, f.size() - suffix.size());
  }
  return "./";
}

std::string make_synthetic_jerc_json() {
  return R"JSON({
  "schema_version": 2,
  "corrections": [
    {
      "name": "Test_L1FastJet",
      "version": 1,
      "inputs": [
        {"name": "JetA", "type": "real"},
        {"name": "JetEta", "type": "real"},
        {"name": "JetPt", "type": "real"},
        {"name": "Rho", "type": "real"}
      ],
      "output": {"name": "correction", "type": "real"},
      "data": 1.0
    },
    {
      "name": "Test_L2Relative",
      "version": 1,
      "inputs": [
        {"name": "JetEta", "type": "real"},
        {"name": "JetPt", "type": "real"}
      ],
      "output": {"name": "correction", "type": "real"},
      "data": 1.0
    },
    {
      "name": "Test_PtResolution",
      "version": 1,
      "inputs": [
        {"name": "JetEta", "type": "real"},
        {"name": "JetPt", "type": "real"},
        {"name": "Rho", "type": "real"}
      ],
      "output": {"name": "resolution", "type": "real"},
      "data": 0.20
    },
    {
      "name": "Test_ScaleFactor",
      "version": 1,
      "inputs": [
        {"name": "JetEta", "type": "real"},
        {"name": "JetPt", "type": "real"}
      ],
      "output": {"name": "sf", "type": "real"},
      "data": 1.20
    },
    {
      "name": "Test_SFUncertainty",
      "version": 1,
      "inputs": [
        {"name": "JetEta", "type": "real"},
        {"name": "JetPt", "type": "real"}
      ],
      "output": {"name": "unc", "type": "real"},
      "data": {
        "nodetype": "binning",
        "input": "JetPt",
        "edges": [0.0, 100.0, 10000.0],
        "content": [0.30, 1.50],
        "flow": "clamp"
      }
    }
  ]
})JSON";
}

std::string make_jec_config_json(const std::string& jerc_path) {
  return std::string(R"JSON({
  "2022Pre": {
    "jercJsonPath": ")JSON") + jerc_path + R"JSON(",
    "ApplyOnMC": {
      "JesNominal": {
        "tagNameL1FastJet": "Test_L1FastJet",
        "tagNameL2Relative": "Test_L2Relative"
      },
      "JerNominal": {
        "tagNamePtResolution": "Test_PtResolution",
        "tagNameJerScaleFactor": "Test_ScaleFactor",
        "tagNameJerSFUncertainty": "Test_SFUncertainty"
      }
    }
  },
  "2022Post": {
    "jercJsonPath": ")JSON" + jerc_path + R"JSON(",
    "ApplyOnMC": {
      "JesNominal": {
        "tagNameL1FastJet": "Test_L1FastJet",
        "tagNameL2Relative": "Test_L2Relative"
      },
      "JerNominal": {
        "tagNamePtResolution": "Test_PtResolution",
        "tagNameJerScaleFactor": "Test_ScaleFactor"
      }
    }
  }
})JSON";
}

template <class T, class = void>
struct has_jer_factor : std::false_type {};

template <class T>
struct has_jer_factor<T, std::void_t<decltype(std::declval<T&>().jerFactor)>> : std::true_type {};

bool approx(double a, double b, double tol = 1e-9) {
  return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b));
}

} // namespace

int main() {
  int fail = 0;
  TempDir tmp;

  const std::string jerc_path = tmp.write_file("jerc.json", make_synthetic_jerc_json());
  const std::string cfg_path  = tmp.write_file("JecConfigAK4.json", make_jec_config_json(jerc_path));
  const std::string smear_path = repo_root() + "data/JME/jer_smear.json.gz";

  JecConfigReader::ConfigPaths paths{cfg_path, cfg_path};
  JecConfigReader::JecConfig cfg(paths, smear_path);

  auto applier = JecApplication::Applier::McAK4(cfg, "2022Pre", false);

  // 1. B2: Additive SFUncertainty (nom, up, down, down floor at 0.0)
  {
    JecApplication::JesInputs j{40.0, 0.5, 0.0, 0.5, 20.0, 0.0};
    JecApplication::JerInputs jer{true, 30.0, 0.5, 0.0, 20.0, 12345ULL, 0.2};

    JecApplication::SystematicOptions sNom; sNom.jerVar = "nom";
    JecApplication::SystematicOptions sUp;  sUp.jerVar  = "up";
    JecApplication::SystematicOptions sDn;  sDn.jerVar  = "down";

    const double cNom = applier.jerFactor(j, jer, sNom);
    const double cUp  = applier.jerFactor(j, jer, sUp);
    const double cDn  = applier.jerFactor(j, jer, sDn);

    if (!approx(cNom, 1.05)) {
      std::printf("FAIL [B2] nom factor = %.9f, want 1.05\n", cNom);
      fail++;
    }
    if (!approx(cUp, 1.125)) {
      std::printf("FAIL [B2] up factor = %.9f, want 1.125 (additive sf+sfUnc)\n", cUp);
      fail++;
    }
    if (!approx(cDn, 0.975)) {
      std::printf("FAIL [B2] down factor = %.9f, want 0.975 (additive sf-sfUnc)\n", cDn);
      fail++;
    }

    JecApplication::JesInputs jHi{120.0, 0.5, 0.0, 0.5, 20.0, 0.0};
    JecApplication::JerInputs jerHi{true, 100.0, 0.5, 0.0, 20.0, 12345ULL, 0.2};
    const double cDnFloor = applier.jerFactor(jHi, jerHi, sDn);
    if (!approx(cDnFloor, 5.0 / 6.0)) {
      std::printf("FAIL [B2] down floor factor = %.9f, want %.9f\n", cDnFloor, 5.0 / 6.0);
      fail++;
    }

    auto applierNoUnc = JecApplication::Applier::McAK4(cfg, "2022Post", false);
    const double cNomNoUnc = applierNoUnc.jerFactor(j, jer, sNom);
    if (!approx(cNomNoUnc, 1.05)) {
      std::printf("FAIL [B2] missing-unc nom = %.9f, want 1.05\n", cNomNoUnc);
      fail++;
    }
    bool threwUp = false;
    try {
      (void)applierNoUnc.jerFactor(j, jer, sUp);
    } catch (const std::runtime_error&) {
      threwUp = true;
    }
    if (!threwUp) {
      std::printf("FAIL [B2] expected std::runtime_error when sfUncertainty missing on up\n");
      fail++;
    }
  }

  // 2. B3: correctedMet reuses JetForMet::jerFactor when > 0
  auto check_b3 = [&](auto jet) {
    if constexpr (has_jer_factor<decltype(jet)>::value) {
      JecApplication::MetInputs met{100.0, 0.0};
      jet.phi = 0.0;
      jet.eta = 0.5;
      jet.area = 0.5;
      jet.rawPt = 50.0;
      jet.muonSubtrFactor = 0.0;
      jet.chEmEf = 0.1;
      jet.neEmEf = 0.1;
      jet.jerFactor = 1.123;

      JecApplication::JerInputs jerUnmatched{false, 0.0, 0.0, 0.0, 20.0, 999ULL, 0.2};
      const TLorentzVector p4 = applier.correctedMet(met, {jet}, {jerUnmatched}, 20.0, {});
      const double wantMet = 100.0 - (50.0 * 1.123 - 50.0);
      if (!approx(p4.Pt(), wantMet, 1e-6)) {
        std::printf("FAIL [B3] correctedMet pt = %.9f, want %.9f (reuse JetForMet::jerFactor)\n",
                    p4.Pt(), wantMet);
        fail++;
      }
    } else {
      std::printf("FAIL [B3] JetForMet::jerFactor member is missing\n");
      fail++;
    }
  };
  check_b3(JecApplication::JetForMet{});

  // 3. B4: EE horn rule (!matched && pt < 50 && 2.5 < |eta| < 3.0 => 1.0)
  {
    JecApplication::SystematicOptions sNom; sNom.jerVar = "nom";

    for (double eta : {2.75, -2.75}) {
      for (unsigned long long evt = 1; evt <= 20; ++evt) {
        JecApplication::JesInputs j{30.0, eta, 0.4, 0.5, 20.0, 0.0};
        JecApplication::JerInputs jer{false, 0.0, 0.0, 0.0, 20.0, evt, 0.2};
        const double c = applier.jerFactor(j, jer, sNom);
        if (!approx(c, 1.0)) {
          std::printf("FAIL [B4] unmatched horn jet (eta=%.2f, pt=30, evt=%llu) = %.9f, want 1.0\n",
                      eta, evt, c);
          fail++;
          break;
        }
      }
    }

    {
      JecApplication::JesInputs j{30.0, 2.75, 0.4, 0.5, 20.0, 0.0};
      JecApplication::JerInputs jer{true, 25.0, 2.75, 0.4, 20.0, 42ULL, 0.2};
      const double c = applier.jerFactor(j, jer, sNom);
      if (!approx(c, 1.0 + 0.20 * (5.0 / 30.0))) {
        std::printf("FAIL [B4] matched horn jet = %.9f, want %.9f\n", c, 1.0 + 0.20 * (5.0 / 30.0));
        fail++;
      }
    }

    auto check_smears = [&](const char* label, double pt, double eta) {
      bool any_smeared = false;
      for (unsigned long long evt = 1; evt <= 20; ++evt) {
        JecApplication::JesInputs j{pt, eta, 0.4, 0.5, 20.0, 0.0};
        JecApplication::JerInputs jer{false, 0.0, 0.0, 0.0, 20.0, evt, 0.2};
        if (std::fabs(applier.jerFactor(j, jer, sNom) - 1.0) > 1e-9) {
          any_smeared = true;
          break;
        }
      }
      if (!any_smeared) {
        std::printf("FAIL [B4] %s (pt=%.1f, eta=%.2f) was never smeared\n", label, pt, eta);
        fail++;
      }
    };
    check_smears("horn pt>=50", 60.0, 2.75);
    check_smears("barrel pt<50", 30.0, 1.0);
    check_smears("HF pt<50", 30.0, 3.5);
  }

  // 4. B6: 64-bit EventID > INT_MAX is finite, deterministic, and UBSan-clean
  {
    const unsigned long long bigEvt = 0x123456789ULL;
    JecApplication::JesInputs j{45.0, 0.8, -1.2, 0.5, 25.0, 0.0};
    JecApplication::JerInputs jer1{false, 0.0, 0.0, 0.0, 25.0, bigEvt, 0.2};
    JecApplication::JerInputs jer2{false, 0.0, 0.0, 0.0, 25.0, bigEvt, 0.2};
    const double c1 = applier.jerFactor(j, jer1, {});
    const double c2 = applier.jerFactor(j, jer2, {});
    if (!std::isfinite(c1) || c1 <= 0.0 || !approx(c1, c2, 1e-15)) {
      std::printf("FAIL [B6] big EventID c1=%.12f c2=%.12f\n", c1, c2);
      fail++;
    }
  }

  std::printf(fail ? "test_b2_b4_jer: %d FAILURES\n" : "test_b2_b4_jer: PASS\n", fail);
  return fail ? 1 : 0;
}
