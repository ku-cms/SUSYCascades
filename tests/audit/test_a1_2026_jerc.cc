// SOURCES: src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// Audit harness (A1.1 — 2026 JES + JER for Data & MC):
//   - Verifies 2026 Data JES (Era2026All) across Run2026A (401733), Run2026B (402000),
//     and Run2026D (403500), asserting exact IOV equality for 2026A == 2026B and
//     distinct IOV for 2026D, plus 2025 Data parity Run2025B (391825) == Run2025C (393111).
//   - Verifies 2026 MC JES + JER (Summer24Prompt26_V1_MC + Summer24Prompt26_RunBD_JRV1_MC),
//     all 27 Full + 11 Reduced + 1 Total JES uncertainty sources, JER nom/up/down
//     (matched, stochastic, and EE-horn rule), and all 6 Full + 1 Total JER uncertainty bins.
#include "JecApplication.hh"
#include "JecConfigReader.hh"

#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <utility>

namespace {

std::string repo_root() {
  std::string f = __FILE__;
  const std::string suffix = "tests/audit/test_a1_2026_jerc.cc";
  if (f.size() >= suffix.size() &&
      f.compare(f.size() - suffix.size(), suffix.size(), suffix) == 0) {
    return f.substr(0, f.size() - suffix.size());
  }
  return "./";
}

bool ends_with(const std::string& s, const std::string& suf) {
  return s.size() >= suf.size() &&
         s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

struct DataJesResult {
  double totalJes{0.0};
  double l2l3Res{0.0};
};

DataJesResult eval_data_jes(JecConfigReader::JecConfig& cfg,
                            const std::string& year,
                            const std::string& era,
                            double run,
                            const JecApplication::JesInputs& j) {
  auto applier = JecApplication::Applier::DataAK4(cfg, year, era, false, run);
  const auto& ctx = applier.context();
  const double ptRaw = j.pt * (1.0 - j.rawFactor);
  const double c1 = ctx.jes.l1FastJet->evaluate({j.area, j.eta, ptRaw, j.rho});
  const double ptAfterL1 = ptRaw * c1;
  const double c2 = JecApplication::hasPhiDependentL2(year)
      ? ctx.jes.l2Relative->evaluate({j.eta, j.phi, ptAfterL1})
      : ctx.jes.l2Relative->evaluate({j.eta, ptAfterL1});
  const double ptAfterL2 = ptAfterL1 * c2;
  const double cRes = (*ctx.jes.l2l3Residual)->evaluate({run, j.eta, ptAfterL2});
  const double total = applier.jesFactorNominal(j);
  return DataJesResult{total, cRes};
}

} // namespace

int main() {
  int fail = 0;

  const std::string root = repo_root();
  const std::string ak4_cfg = root + "data/JME/JecConfigAK4.json";
  const std::string smear_path = root + "data/JME/jer_smear.json.gz";

  JecConfigReader::ConfigPaths paths{ak4_cfg, ""};
  JecConfigReader::JecConfig cfg(paths, smear_path);

  const JecApplication::JesInputs testJet{50.0, 0.5, 0.0, 0.5, 25.0, 0.0};

  // ------------------------------------------------------------------
  // 1. 2026 Data JES & IOV checks (Run2026A, Run2026B, Run2026D)
  // ------------------------------------------------------------------
  try {
    const auto r26A = eval_data_jes(cfg, "2026", "Era2026All", 401733.0, testJet);
    const auto r26B = eval_data_jes(cfg, "2026", "Era2026All", 402000.0, testJet);
    const auto r26D = eval_data_jes(cfg, "2026", "Era2026All", 403500.0, testJet);

    std::printf("test_a1_2026_jerc: Data2026 Run2026A(401733) JES=%.12f L2L3Res=%.12f\n",
                r26A.totalJes, r26A.l2l3Res);
    std::printf("test_a1_2026_jerc: Data2026 Run2026B(402000) JES=%.12f L2L3Res=%.12f\n",
                r26B.totalJes, r26B.l2l3Res);
    std::printf("test_a1_2026_jerc: Data2026 Run2026D(403500) JES=%.12f L2L3Res=%.12f\n",
                r26D.totalJes, r26D.l2l3Res);

    for (const auto& r : {r26A, r26B, r26D}) {
      if (!std::isfinite(r.totalJes) || r.totalJes <= 0.0 ||
          !std::isfinite(r.l2l3Res)  || r.l2l3Res  <= 0.0) {
        std::printf("FAIL [Data-2026] non-finite or non-positive JES=%.12f L2L3Res=%.12f\n",
                    r.totalJes, r.l2l3Res);
        fail++;
      }
    }
    if (r26A.l2l3Res != r26B.l2l3Res || r26A.totalJes != r26B.totalJes) {
      std::printf("FAIL [Data-2026] expected exact equality 2026A==2026B (IOV [401600,402514))\n");
      fail++;
    }
    if (r26A.l2l3Res == r26D.l2l3Res || r26A.totalJes == r26D.totalJes) {
      std::printf("FAIL [Data-2026] expected distinct IOV for 2026D(403500) vs 2026A/B\n");
      fail++;
    }
  } catch (const std::exception& e) {
    std::printf("FAIL [Data-2026] exception: %s\n", e.what());
    fail++;
  }

  // ------------------------------------------------------------------
  // 2. 2025 Data JES IOV parity check (Run2025B == Run2025C)
  // ------------------------------------------------------------------
  try {
    const auto r25B = eval_data_jes(cfg, "2025", "Era2025All", 391825.0, testJet);
    const auto r25C = eval_data_jes(cfg, "2025", "Era2025All", 393111.0, testJet);

    std::printf("test_a1_2026_jerc: Data2025 Run2025B(391825) JES=%.12f L2L3Res=%.12f\n",
                r25B.totalJes, r25B.l2l3Res);
    std::printf("test_a1_2026_jerc: Data2025 Run2025C(393111) JES=%.12f L2L3Res=%.12f\n",
                r25C.totalJes, r25C.l2l3Res);

    if (!std::isfinite(r25B.totalJes) || r25B.totalJes <= 0.0 ||
        !std::isfinite(r25C.totalJes) || r25C.totalJes <= 0.0) {
      std::printf("FAIL [Data-2025] non-finite or non-positive JES\n");
      fail++;
    }
    if (r25B.l2l3Res != r25C.l2l3Res || r25B.totalJes != r25C.totalJes) {
      std::printf("FAIL [Data-2025] expected exact equality 2025B==2025C (IOV [391531,394286))\n");
      fail++;
    }
  } catch (const std::exception& e) {
    std::printf("FAIL [Data-2025] exception: %s\n", e.what());
    fail++;
  }

  // ------------------------------------------------------------------
  // 3. 2026 MC JES + JER + Uncertainties
  // ------------------------------------------------------------------
  try {
    auto mc = JecApplication::Applier::McAK4(cfg, "2026", false);
    const auto& ctx = mc.context();

    auto check_name = [&](const char* label, const std::string& got, const std::string& want) {
      if (got != want) {
        std::printf("FAIL [MC-2026] %s tag = '%s', want '%s'\n", label, got.c_str(), want.c_str());
        fail++;
      }
    };

    check_name("L1FastJet", ctx.jes.l1FastJet->name(),
               "Summer24Prompt26_V1_MC_L1FastJet_AK4PFPuppi");
    check_name("L2Relative", ctx.jes.l2Relative->name(),
               "Summer24Prompt26_V1_MC_L2Relative_AK4PFPuppi");

    if (!ctx.jer.ptResolution.has_value() || !ctx.jer.scaleFactor.has_value() ||
        !ctx.jer.sfUncertainty.has_value()) {
      std::printf("FAIL [MC-2026] missing JER handles (ptRes=%d sf=%d sfUnc=%d)\n",
                  (int)ctx.jer.ptResolution.has_value(),
                  (int)ctx.jer.scaleFactor.has_value(),
                  (int)ctx.jer.sfUncertainty.has_value());
      fail++;
    } else {
      check_name("PtResolution", (*ctx.jer.ptResolution)->name(),
                 "Summer24Prompt26_RunBD_JRV1_MC_PtResolution_AK4PFPuppi");
      check_name("ScaleFactor", (*ctx.jer.scaleFactor)->name(),
                 "Summer24Prompt26_RunBD_JRV1_MC_ScaleFactor_AK4PFPuppi");
      check_name("SFUncertainty", (*ctx.jer.sfUncertainty)->name(),
                 "Summer24Prompt26_RunBD_JRV1_MC_SFUncertainty_AK4PFPuppi");
    }

    // Nominal MC JES
    const double jesNom = mc.jesFactorNominal(testJet);
    if (!std::isfinite(jesNom) || jesNom <= 0.0) {
      std::printf("FAIL [MC-2026] nominal JES = %.12f\n", jesNom);
      fail++;
    }
    const double ptAfterJes = testJet.pt * jesNom;

    // JES uncertainty sets: Total (1), Full (27), Reduced (11)
    const auto jesUnc = cfg.getJesUncSetsMcAK4Ref("2026");
    if (jesUnc.total.size() != 1) {
      std::printf("FAIL [MC-2026] JesUncertaintySetTotal size = %zu, want 1\n", jesUnc.total.size());
      fail++;
    }
    if (jesUnc.full.size() != 27) {
      std::printf("FAIL [MC-2026] JesUncertaintySetFull size = %zu, want 27\n", jesUnc.full.size());
      fail++;
    }
    if (jesUnc.reduced.size() != 11) {
      std::printf("FAIL [MC-2026] JesUncertaintySetReduced size = %zu, want 11\n", jesUnc.reduced.size());
      fail++;
    }

    auto check_jes_set = [&](const char* setName,
                             const std::map<std::string, correction::Correction::Ref>& m,
                             bool requireStrictTotal) {
      for (const auto& [k, ref] : m) {
        const double up = JecApplication::Applier::jesComponentSyst(ref, "Up", testJet.eta, ptAfterJes);
        const double dn = JecApplication::Applier::jesComponentSyst(ref, "Down", testJet.eta, ptAfterJes);
        if (!std::isfinite(up) || !std::isfinite(dn) || up <= 0.0 || dn <= 0.0) {
          std::printf("FAIL [MC-2026] %s[%s] up=%.9f dn=%.9f\n", setName, k.c_str(), up, dn);
          fail++;
        }
        if (std::fabs((up + dn) - 2.0) > 1e-12) {
          std::printf("FAIL [MC-2026] %s[%s] asymmetric up=%.12f dn=%.12f\n", setName, k.c_str(), up, dn);
          fail++;
        }
        if (requireStrictTotal && !(up > 1.0 && dn < 1.0)) {
          std::printf("FAIL [MC-2026] %s[%s] expected strict up>1>dn, got up=%.9f dn=%.9f\n",
                      setName, k.c_str(), up, dn);
          fail++;
        }
      }
    };
    check_jes_set("Total", jesUnc.total, true);
    check_jes_set("Full", jesUnc.full, false);
    check_jes_set("Reduced", jesUnc.reduced, false);

    // JER matched nom / up / down
    JecApplication::JesInputs jPost = testJet;
    jPost.pt = ptAfterJes;
    JecApplication::JerInputs jerMatched{true, ptAfterJes * 0.90, testJet.eta, testJet.phi,
                                         testJet.rho, 12345ULL, 0.2};
    JecApplication::SystematicOptions sNom; sNom.jerVar = "nom";
    JecApplication::SystematicOptions sUp;  sUp.jerVar  = "up";
    JecApplication::SystematicOptions sDn;  sDn.jerVar  = "down";

    const double cNom = mc.jerFactor(jPost, jerMatched, sNom);
    const double cUp  = mc.jerFactor(jPost, jerMatched, sUp);
    const double cDn  = mc.jerFactor(jPost, jerMatched, sDn);
    if (!std::isfinite(cNom) || !std::isfinite(cUp) || !std::isfinite(cDn) ||
        cNom <= 0.0 || cUp <= 0.0 || cDn <= 0.0 || !(cUp > cNom && cNom > cDn)) {
      std::printf("FAIL [MC-2026] matched JER nom=%.9f up=%.9f dn=%.9f\n", cNom, cUp, cDn);
      fail++;
    }

    // JER stochastic nom / up / down
    bool stochasticVaried = false;
    for (unsigned long long evt = 1; evt <= 20; ++evt) {
      JecApplication::JerInputs jerStoch{false, 0.0, 0.0, 0.0, testJet.rho, evt, 0.2};
      const double scNom = mc.jerFactor(jPost, jerStoch, sNom);
      const double scUp  = mc.jerFactor(jPost, jerStoch, sUp);
      const double scDn  = mc.jerFactor(jPost, jerStoch, sDn);
      if (!std::isfinite(scNom) || !std::isfinite(scUp) || !std::isfinite(scDn) ||
          scNom <= 0.0 || scUp <= 0.0 || scDn <= 0.0) {
        std::printf("FAIL [MC-2026] stochastic JER evt=%llu nom=%.9f up=%.9f dn=%.9f\n",
                    evt, scNom, scUp, scDn);
        fail++;
        break;
      }
      if (scUp != scDn) stochasticVaried = true;
    }
    if (!stochasticVaried) {
      std::printf("FAIL [MC-2026] stochastic JER never differed between up and down\n");
      fail++;
    }

    // EE-horn rule: unmatched jet with |eta|=2.8, pt=35 => 1.0 for nom/up/down
    for (double eta : {2.8, -2.8}) {
      JecApplication::JesInputs jHorn{35.0, eta, 0.3, 0.5, 25.0, 0.0};
      for (unsigned long long evt = 1; evt <= 10; ++evt) {
        JecApplication::JerInputs jerHorn{false, 0.0, 0.0, 0.0, 25.0, evt, 0.2};
        for (const auto* opt : {&sNom, &sUp, &sDn}) {
          const double ch = mc.jerFactor(jHorn, jerHorn, *opt);
          if (std::fabs(ch - 1.0) > 1e-12) {
            std::printf("FAIL [MC-2026] EE-horn (eta=%.1f, pt=35, var=%s) = %.12f, want 1.0\n",
                        eta, opt->jerVar.c_str(), ch);
            fail++;
            break;
          }
        }
      }
    }

    // JER uncertainty sets: 6 Full + 1 Total, all with _2026 suffix
    const auto jerUnc = cfg.getJerUncSetsMcAK4("2026");
    if (jerUnc.full.size() != 6) {
      std::printf("FAIL [MC-2026] JerUncertaintySetFull size = %zu, want 6\n", jerUnc.full.size());
      fail++;
    }
    if (jerUnc.total.size() != 1 || jerUnc.total.count("CMS_res_j_2026") != 1) {
      std::printf("FAIL [MC-2026] JerUncertaintySetTotal size = %zu (has CMS_res_j_2026=%zu)\n",
                  jerUnc.total.size(), jerUnc.total.count("CMS_res_j_2026"));
      fail++;
    }
    for (const auto& [k, b] : jerUnc.full) {
      (void)b;
      if (!ends_with(k, "_2026")) {
        std::printf("FAIL [MC-2026] JerUncertaintySetFull key '%s' missing _2026 suffix\n", k.c_str());
        fail++;
      }
    }

    std::printf("test_a1_2026_jerc: MC2026 jesNom=%.12f jerMatched(nom=%.9f up=%.9f dn=%.9f)\n",
                jesNom, cNom, cUp, cDn);
  } catch (const std::exception& e) {
    std::printf("FAIL [MC-2026] exception: %s\n", e.what());
    fail++;
  }

  std::printf(fail ? "test_a1_2026_jerc: %d FAILURES\n" : "test_a1_2026_jerc: PASS\n", fail);
  return fail ? 1 : 0;
}
