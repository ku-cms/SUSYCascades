#ifndef PuidHelper_hh
#define PuidHelper_hh

#include <algorithm>
#include <cmath>
#include <string>

namespace PuidHelper {

// Run 2 UL NanoAODv9 Jet_puId bitmask encoding (empirically verified on UL16/17/18):
//   - 2016 (UL16APV & UL16, unique values [0,1,3,7]): bit 0 = Loose, bit 1 = Medium, bit 2 = Tight
//   - 2017 & 2018 (UL17 & UL18, unique values [0,4,6,7]): bit 2 = Loose, bit 1 = Medium, bit 0 = Tight
// Jets with pT >= 50.0 GeV always pass PU Jet ID.
inline bool PassesRun2ULPuId(int year, int puId, double pt, char wp = 'L') {
  if (pt >= 50.0) return true;
  int bit = -1;
  if (year == 2016) {
    if (wp == 'L') bit = 0;
    else if (wp == 'M') bit = 1;
    else if (wp == 'T') bit = 2;
  } else if (year == 2017 || year == 2018) {
    if (wp == 'L') bit = 2;
    else if (wp == 'M') bit = 1;
    else if (wp == 'T') bit = 0;
  } else {
    return true;
  }
  if (bit < 0) return true;
  return (puId & (1 << bit)) != 0;
}

// Method 1a per-jet multiplicative factor for PU Jet ID efficiency SF:
//   - Passing jet: SF
//   - Failing jet: max(0.0, 1.0 - SF * mcEff) / (1.0 - mcEff), or 1.0 if (1.0 - mcEff) <= 1e-9
inline double Method1aJetFactor(bool passes, double sf, double mcEff) {
  if (!std::isfinite(sf) || !std::isfinite(mcEff)) return 1.0;
  if (passes) return sf;
  const double denom = 1.0 - mcEff;
  if (denom <= 1e-9) return 1.0;
  const double num = std::max(0.0, 1.0 - sf * mcEff);
  return num / denom;
}

// Resolve CVMFS jmar.json.gz path for Run 2 UL eras.
inline std::string JmarJsonPathForYear(const std::string& jmeFolder, int year, bool isAPV) {
  std::string base = jmeFolder.empty()
      ? std::string("/cvmfs/cms-griddata.cern.ch/cat/metadata/JME")
      : jmeFolder;
  while (!base.empty() && base.back() == '/') {
    base.pop_back();
  }
  if (year == 2016) {
    return base + (isAPV ? "/Run2-2016preVFP-UL-NanoAODv9/latest/jmar.json.gz"
                         : "/Run2-2016postVFP-UL-NanoAODv9/latest/jmar.json.gz");
  }
  if (year == 2017) {
    return base + "/Run2-2017-UL-NanoAODv9/latest/jmar.json.gz";
  }
  if (year == 2018) {
    return base + "/Run2-2018-UL-NanoAODv9/latest/jmar.json.gz";
  }
  return "";
}

}  // namespace PuidHelper

#endif
