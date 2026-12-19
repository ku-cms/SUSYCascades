#ifndef ELECTRON_VID_HELPER_HH
#define ELECTRON_VID_HELPER_HH

#include <functional>

namespace ElectronVIDHelper {

inline bool minus_iso_hoe(bool isRun3, bool isUL, int WPBitMap, int threshold,
                          const std::function<bool(int, int)>& comp) {
  if (!isRun3 && !isUL) return true; // pre-UL only

  // 10-cut Electron_vidNestedWPBitmap layout (3 bits per cut, NanoAODv9 UL & Run 3):
  //   0: MinPtCut
  //   3: GsfEleSCEtaMultiRangeCut
  //   6: GsfEleDEtaInSeedCut
  //   9: GsfEleDPhiInCut
  //  12: GsfEleFull5x5SigmaIEtaIEtaCut
  //  15: GsfEleHadronicOverEMEnergyScaledCut  (skipped: H/E)
  //  18: GsfEleEInverseMinusPInverseCut
  //  21: GsfEleRelPFIsoScaledCut              (skipped: Iso)
  //  24: GsfEleConversionVetoCut
  //  27: GsfEleMissingHitsCut
  constexpr int kCutShifts[8] = {0, 3, 6, 9, 12, 18, 24, 27};

  for (int shift : kCutShifts) {
    const int value = (WPBitMap >> shift) & 0b111;
    if (!comp(value, threshold))
      return false;
  }
  return true;
}

} // namespace ElectronVIDHelper

#endif // ELECTRON_VID_HELPER_HH
