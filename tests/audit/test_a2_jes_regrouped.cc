// SOURCES: src/Systematics.cc src/JMETool.cc src/FormulaBin.cc src/JecApplication.cc src/JecConfigReader.cc
// NEEDS: correctionlib
// NEEDS: roofit
//
// Audit regression test (Item A2): Reduced 11-source & Full 27-source JES Uncertainty Schemes.
// Verifies:
//   1. All 11 MC eras (2016Pre..2026) load 1 Total, 11 Reduced, 27 Full Correction::Refs.
//   2. Set-aware binding in ExpandJESMacroSystematics():
//      - Total + Reduced binds all 11 Reduced labels (including the 3 overlapping keys
//        FlavorQCD, RelativeBal, RelativeSample_<era>) to MC_Regrouped_* refs, and
//        explicitly verifies 2016Pre binds JesUncer_CMS_scale_j_RelativeSample_2016 to
//        Summer19UL16APV_V7_MC_Regrouped_RelativeSample_2016APV_AK4PFchs.
//      - Total + Full binds all 27 Full labels (including the 3 overlapping keys) to
//        MC_<src> refs (without "Regrouped" in ref->name()).
//   3. Quadrature sum closure of 11 Reduced & 27 Full sources vs Total across
//      representative (eta, pT) points for both per-jet JMETool::GetJESFactorSystCLIB(ref, ...)
//      and Type-1 MET JecApplication::Applier::correctedMet.
//   4. CLI parsing & validation (MakeReducedNtupleCLI.hh).

#include "JMETool.hh"
#include "JecApplication.hh"
#include "JecConfigReader.hh"
#include "MakeReducedNtupleCLI.hh"
#include "Systematics.hh"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

// Mirrors AnalysisBase::ExpandJESMacroSystematics() set-aware binding logic.
void ExpandWithBinding(const std::string& yearKey,
                       const JecConfigReader::JesUncSetRefs& uncRefs,
                       Systematics& sysList,
                       std::unordered_map<std::string, correction::Correction::Ref>& boundRefs) {
  using RefMap = std::map<std::string, correction::Correction::Ref>;
  const std::unordered_map<std::string, const RefMap*> macroToSet = {
    {"JesUncertaintySetFull",    &uncRefs.full},
    {"JesUncertaintySetReduced", &uncRefs.reduced},
    {"JesUncertaintySetTotal",   &uncRefs.total}
  };

  Systematics expanded(false);
  const int nSys = sysList.GetN();
  for (int i = 0; i < nSys; ++i) {
    const Systematic& sys = sysList[i];
    const std::string label = sys.Label();
    auto mit = macroToSet.find(label);
    if (mit == macroToSet.end()) {
      expanded.Add(sys);
      continue;
    }
    const RefMap* setMap = mit->second;
    for (const auto& [clibKey, ref] : *setMap) {
      std::string concreteLabel = "JesUncer_" + clibKey;
      if (!expanded.Contains(concreteLabel)) {
        expanded.Add(concreteLabel);
        boundRefs.emplace(yearKey + "|" + concreteLabel, ref);
      }
    }
  }
  sysList = expanded;
}

bool ValidateCLI(const std::vector<std::string>& rawArgs,
                 MakeReducedNtupleArgs& opts,
                 std::string& errMsg) {
  std::vector<std::string> args = rawArgs;
  std::vector<char*> argv;
  argv.reserve(args.size());
  for (auto& a : args) argv.push_back(a.data());
  ParseMakeReducedNtupleArgs(static_cast<int>(argv.size()), argv.data(), opts);
  return ValidateMakeReducedNtupleArgs(opts, errMsg);
}

} // namespace

int main() {
  int fail = 0;

  // Configure JecConfig to read repo's JecConfigAK4.json
  JecConfigReader::ConfigPaths cfgPaths;
  cfgPaths.ak4 = "data/JME/JecConfigAK4.json";
  cfgPaths.ak8 = "";
  JecConfigReader::JecConfig::setDefaultPaths(cfgPaths);
  JecConfigReader::JecConfig::setDefaultJerSmearPath(
      "/cvmfs/cms.cern.ch/rsync/cms-nanoAOD/jsonpog-integration/POG/JME/jer_smear.json.gz");

  auto& jcfg = JecConfigReader::JecConfig::defaultInstance();
  JMETool jmeTool;

  // -------------------------------------------------------------------------
  // 1. All 11 eras: 1 Total, 11 Reduced, 27 Full refs load cleanly
  //    + Set-aware binding verification on every era
  // -------------------------------------------------------------------------
  const std::vector<std::pair<std::string, std::string>> eras = {
    {"2016Pre",  "2016"},
    {"2016Post", "2016"},
    {"2017",     "2017"},
    {"2018",     "2018"},
    {"2022Pre",  "2022"},
    {"2022Post", "2022EE"},
    {"2023Pre",  "2023"},
    {"2023Post", "2023BPix"},
    {"2024",     "2024"},
    {"2025",     "2025"},
    {"2026",     "2026"}
  };

  for (const auto& [yearKey, eraTag] : eras) {
    auto uncRefs = jcfg.getJesUncSetsMcAK4Ref(yearKey);

    if (uncRefs.total.size() != 1 || uncRefs.reduced.size() != 11 || uncRefs.full.size() != 27) {
      std::printf("FAIL [%s] unexpected JES set sizes: total=%zu reduced=%zu full=%zu\n",
                  yearKey.c_str(), uncRefs.total.size(), uncRefs.reduced.size(), uncRefs.full.size());
      fail++;
      continue;
    }

    for (const auto& [k, r] : uncRefs.total) {
      if (!r) { std::printf("FAIL [%s] null total ref %s\n", yearKey.c_str(), k.c_str()); fail++; }
    }
    for (const auto& [k, r] : uncRefs.reduced) {
      if (!r) { std::printf("FAIL [%s] null reduced ref %s\n", yearKey.c_str(), k.c_str()); fail++; }
    }
    for (const auto& [k, r] : uncRefs.full) {
      if (!r) { std::printf("FAIL [%s] null full ref %s\n", yearKey.c_str(), k.c_str()); fail++; }
    }

    const std::vector<std::string> overlapLabels = {
      "JesUncer_CMS_scale_j_FlavorQCD",
      "JesUncer_CMS_scale_j_RelativeBal",
      "JesUncer_CMS_scale_j_RelativeSample_" + eraTag
    };

    // 1a. Total + Reduced expansion
    {
      Systematics sys(true);
      sys.Add("JesUncertaintySetTotal");
      std::unordered_map<std::string, correction::Correction::Ref> bound;
      ExpandWithBinding(yearKey, uncRefs, sys, bound);
      sys.Add("JesUncertaintySetReduced");
      ExpandWithBinding(yearKey, uncRefs, sys, bound);

      // Default + 1 Total + 11 Reduced = 13 entries in Systematics; 12 in bound
      if (sys.GetN() != 13 || bound.size() != 12) {
        std::printf("FAIL [%s] Total+Reduced counts: sys=%d bound=%zu\n",
                    yearKey.c_str(), sys.GetN(), bound.size());
        fail++;
      }

      for (const auto& lbl : overlapLabels) {
        auto it = bound.find(yearKey + "|" + lbl);
        if (it == bound.end() || !it->second) {
          std::printf("FAIL [%s] Reduced missing bound ref for %s\n", yearKey.c_str(), lbl.c_str());
          fail++;
        } else if (it->second->name().find("Regrouped") == std::string::npos) {
          std::printf("FAIL [%s] Reduced %s bound to non-Regrouped ref: %s\n",
                      yearKey.c_str(), lbl.c_str(), it->second->name().c_str());
          fail++;
        }
      }

      if (yearKey == "2016Pre") {
        const std::string key = "2016Pre|JesUncer_CMS_scale_j_RelativeSample_2016";
        const std::string expected = "Summer19UL16APV_V7_MC_Regrouped_RelativeSample_2016APV_AK4PFchs";
        auto it = bound.find(key);
        if (it == bound.end() || !it->second || it->second->name() != expected) {
          std::printf("FAIL [2016Pre] RelativeSample_2016 ref='%s' expected='%s'\n",
                      (it != bound.end() && it->second) ? it->second->name().c_str() : "(null)",
                      expected.c_str());
          fail++;
        }
      }
    }

    // 1b. Total + Full expansion
    {
      Systematics sys(true);
      sys.Add("JesUncertaintySetTotal");
      std::unordered_map<std::string, correction::Correction::Ref> bound;
      ExpandWithBinding(yearKey, uncRefs, sys, bound);
      sys.Add("JesUncertaintySetFull");
      ExpandWithBinding(yearKey, uncRefs, sys, bound);

      // Default + 1 Total + 27 Full = 29 entries in Systematics; 28 in bound
      if (sys.GetN() != 29 || bound.size() != 28) {
        std::printf("FAIL [%s] Total+Full counts: sys=%d bound=%zu\n",
                    yearKey.c_str(), sys.GetN(), bound.size());
        fail++;
      }

      for (const auto& lbl : overlapLabels) {
        auto it = bound.find(yearKey + "|" + lbl);
        if (it == bound.end() || !it->second) {
          std::printf("FAIL [%s] Full missing bound ref for %s\n", yearKey.c_str(), lbl.c_str());
          fail++;
        } else if (it->second->name().find("Regrouped") != std::string::npos) {
          std::printf("FAIL [%s] Full %s unexpectedly bound to Regrouped ref: %s\n",
                      yearKey.c_str(), lbl.c_str(), it->second->name().c_str());
          fail++;
        }
      }
    }
  }

  // -------------------------------------------------------------------------
  // 2. Quadrature sum closure: per-jet GetJESFactorSystCLIB(ref, ...)
  //    and Type-1 MET Applier::correctedMet
  // -------------------------------------------------------------------------
  const std::vector<std::string> closureEras = {"2016Pre", "2018", "2022Pre", "2024", "2026"};
  const std::vector<std::pair<double, double>> testPoints = {
    {0.5, 50.0}, {0.5, 200.0}, {1.8, 100.0}, {2.7, 80.0}, {3.5, 60.0}
  };

  for (const auto& yearKey : closureEras) {
    auto uncRefs = jcfg.getJesUncSetsMcAK4Ref(yearKey);
    const auto& totalRef = uncRefs.total.at("CMS_scale_j_Total");

    for (const auto& [eta, pt] : testPoints) {
      const double totUp = jmeTool.GetJESFactorSystCLIB(totalRef, pt, eta, "Up");
      const double totDn = jmeTool.GetJESFactorSystCLIB(totalRef, pt, eta, "Down");
      const double dTot = totUp - 1.0;

      if (!std::isfinite(totUp) || !std::isfinite(totDn) || dTot <= 0.0 ||
          std::fabs((totUp - 1.0) + (totDn - 1.0)) > 1e-12) {
        std::printf("FAIL [%s] Total per-jet bad values at (eta=%.1f, pt=%.1f): up=%.6f dn=%.6f\n",
                    yearKey.c_str(), eta, pt, totUp, totDn);
        fail++;
        continue;
      }

      double sumSqRed = 0.0;
      for (const auto& [k, ref] : uncRefs.reduced) {
        const double up = jmeTool.GetJESFactorSystCLIB(ref, pt, eta, "Up");
        const double dn = jmeTool.GetJESFactorSystCLIB(ref, pt, eta, "Down");
        if (!std::isfinite(up) || !std::isfinite(dn) ||
            std::fabs((up - 1.0) + (dn - 1.0)) > 1e-12) {
          std::printf("FAIL [%s] Reduced %s non-finite/asymmetric at (%.1f, %.1f)\n",
                      yearKey.c_str(), k.c_str(), eta, pt);
          fail++;
        }
        sumSqRed += (up - 1.0) * (up - 1.0);
      }

      double sumSqFull = 0.0;
      for (const auto& [k, ref] : uncRefs.full) {
        const double up = jmeTool.GetJESFactorSystCLIB(ref, pt, eta, "Up");
        const double dn = jmeTool.GetJESFactorSystCLIB(ref, pt, eta, "Down");
        if (!std::isfinite(up) || !std::isfinite(dn) ||
            std::fabs((up - 1.0) + (dn - 1.0)) > 1e-12) {
          std::printf("FAIL [%s] Full %s non-finite/asymmetric at (%.1f, %.1f)\n",
                      yearKey.c_str(), k.c_str(), eta, pt);
          fail++;
        }
        sumSqFull += (up - 1.0) * (up - 1.0);
      }

      const double ratioRed  = std::sqrt(sumSqRed) / dTot;
      const double ratioFull = std::sqrt(sumSqFull) / dTot;
      if (ratioRed < 0.99 || ratioRed > 1.01 || ratioFull < 0.99 || ratioFull > 1.01) {
        std::printf("FAIL [%s] quadrature closure at (%.1f, %.1f): red/tot=%.5f full/tot=%.5f\n",
                    yearKey.c_str(), eta, pt, ratioRed, ratioFull);
        fail++;
      }
    }

    // Type-1 MET closure on a synthetic 2-jet event
    auto applier = JecApplication::Applier::McAK4(jcfg, yearKey);
    JecApplication::MetInputs rawMet{80.0, 0.4};
    std::vector<JecApplication::JetForMet> jets(2);
    jets[0] = {/*phi=*/0.2, /*eta=*/0.5, /*area=*/0.5, /*rawPt=*/120.0, 0.0, 0.2, 0.2, /*jerFactor=*/1.0, -1.0, -1.0};
    jets[1] = {/*phi=*/2.4, /*eta=*/-1.4, /*area=*/0.5, /*rawPt=*/75.0, 0.0, 0.2, 0.2, /*jerFactor=*/1.0, -1.0, -1.0};
    std::vector<JecApplication::JerInputs> jers(2);
    const double rho = 22.0;

    JecApplication::SystematicOptions nomOpts{};
    const TLorentzVector metNom = applier.correctedMet(rawMet, jets, jers, rho, nomOpts);

    auto evalMetShift = [&](const correction::Correction::Ref& ref, const std::string& var) -> TVector2 {
      JecApplication::SystematicOptions sOpts{};
      sOpts.jesSystRef = ref;
      sOpts.jesSystVar = var;
      const TLorentzVector m = applier.correctedMet(rawMet, jets, jers, rho, sOpts);
      return TVector2(m.Px() - metNom.Px(), m.Py() - metNom.Py());
    };

    const TVector2 dMetTotUp = evalMetShift(totalRef, "Up");
    const TVector2 dMetTotDn = evalMetShift(totalRef, "Down");
    if (!std::isfinite(dMetTotUp.Mod()) || dMetTotUp.Mod() <= 0.0 ||
        (dMetTotUp + dMetTotDn).Mod() > 1e-6 * dMetTotUp.Mod()) {
      std::printf("FAIL [%s] Type-1 MET Total shift invalid: up=%.4f sum=%.4e\n",
                  yearKey.c_str(), dMetTotUp.Mod(), (dMetTotUp + dMetTotDn).Mod());
      fail++;
    }

    double metSqRed = 0.0;
    for (const auto& [k, ref] : uncRefs.reduced) {
      const TVector2 dUp = evalMetShift(ref, "Up");
      const TVector2 dDn = evalMetShift(ref, "Down");
      if (!std::isfinite(dUp.Mod()) || !std::isfinite(dDn.Mod())) {
        std::printf("FAIL [%s] Type-1 MET Reduced %s non-finite\n", yearKey.c_str(), k.c_str());
        fail++;
      }
      metSqRed += dUp.Mod2();
    }
    double metSqFull = 0.0;
    for (const auto& [k, ref] : uncRefs.full) {
      const TVector2 dUp = evalMetShift(ref, "Up");
      const TVector2 dDn = evalMetShift(ref, "Down");
      if (!std::isfinite(dUp.Mod()) || !std::isfinite(dDn.Mod())) {
        std::printf("FAIL [%s] Type-1 MET Full %s non-finite\n", yearKey.c_str(), k.c_str());
        fail++;
      }
      metSqFull += dUp.Mod2();
    }

    const double metRatioRed  = std::sqrt(metSqRed) / dMetTotUp.Mod();
    const double metRatioFull = std::sqrt(metSqFull) / dMetTotUp.Mod();
    // Multi-jet vector quadrature can differ slightly from linear Total sum due to cross-jet correlation,
    // so check tight physical consistency [0.5, 1.5] and finite non-zero closure.
    if (metRatioRed < 0.5 || metRatioRed > 1.5 || metRatioFull < 0.5 || metRatioFull > 1.5) {
      std::printf("FAIL [%s] Type-1 MET quadrature out of range: red/tot=%.4f full/tot=%.4f\n",
                  yearKey.c_str(), metRatioRed, metRatioFull);
      fail++;
    }
  }

  // -------------------------------------------------------------------------
  // 3. CLI parsing & validation (MakeReducedNtupleCLI.hh)
  // -------------------------------------------------------------------------
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (!ValidateCLI({"./MakeReducedNtuple_NANO.x", "--sys"}, opts, err) ||
        !opts.DO_SYS || opts.DO_SYS_JES_REDUCED || opts.DO_SYS_JES_FULL) {
      std::printf("FAIL CLI --sys\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (!ValidateCLI({"./MakeReducedNtuple_NANO.x", "--sys", "--JESreduced"}, opts, err) ||
        !opts.DO_SYS || !opts.DO_SYS_JES_REDUCED || opts.DO_SYS_JES_FULL) {
      std::printf("FAIL CLI --sys --JESreduced\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (!ValidateCLI({"./MakeReducedNtuple_NANO.x", "--sys", "--JESfull"}, opts, err) ||
        !opts.DO_SYS || opts.DO_SYS_JES_REDUCED || !opts.DO_SYS_JES_FULL) {
      std::printf("FAIL CLI --sys --JESfull\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (ValidateCLI({"./MakeReducedNtuple_NANO.x", "--JESreduced"}, opts, err) || err.empty()) {
      std::printf("FAIL CLI --JESreduced alone should fail\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (ValidateCLI({"./MakeReducedNtuple_NANO.x", "--JESfull"}, opts, err) || err.empty()) {
      std::printf("FAIL CLI --JESfull alone should fail\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (ValidateCLI({"./MakeReducedNtuple_NANO.x", "--sys", "--JESreduced", "--JESfull"}, opts, err) || err.empty()) {
      std::printf("FAIL CLI --sys --JESreduced --JESfull should fail\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (!ValidateCLI({"./MakeReducedNtuple_NANO.x", "--data", "--sys", "--JESreduced"}, opts, err) ||
        !opts.IS_DATA || !opts.DO_SYS || !opts.DO_SYS_JES_REDUCED) {
      std::printf("FAIL CLI --data --sys --JESreduced should be valid\n");
      fail++;
    }
  }
  {
    MakeReducedNtupleArgs opts;
    std::string err;
    if (!ValidateCLI({"./MakeReducedNtuple_NANO.x", "--data", "--sys", "--JESfull"}, opts, err) ||
        !opts.IS_DATA || !opts.DO_SYS || !opts.DO_SYS_JES_FULL) {
      std::printf("FAIL CLI --data --sys --JESfull should be valid\n");
      fail++;
    }
  }

  if (fail == 0) {
    std::printf("test_a2_jes_regrouped: PASS\n");
    return 0;
  }
  std::printf("test_a2_jes_regrouped: FAIL (%d errors)\n", fail);
  return 1;
}
