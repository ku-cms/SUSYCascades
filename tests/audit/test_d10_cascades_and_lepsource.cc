// SOURCES: src/CascadesTreeEncoder.cc src/Leptonic.cc src/Criteria.cc src/Hadronic.cc src/Generic.cc
// Audit regression test (D10):
// 1) CascadesTreeEncoder::Decode must be the exact inverse of Encode over all 2592
//    valid (A,B,C,D,E) tuples (A:1-8, B:1-3, C:1-3, D:0-5, E:0-5).
// 2) GetLepSource must classify Higgs (25) as kSignal, tau (15) as kTau,
//    c/b hadrons as kHFC/kHFB, and non-prompt photon (22, default) as kLF
//    (NOT kSignal; prompt photons use statusFlags isPrompt).
#include "CascadesTreeEncoder.hh"
#include "Leptonic.hh"

#include <iostream>
#include <tuple>

int main() {
  int fail = 0;

  // 1. Exhaustive round-trip over all 8 * 3 * 3 * 6 * 6 = 2592 valid cascade codes
  int checked = 0;
  int mismatches = 0;
  for (int A = 1; A <= 8; ++A) {
    for (int B = 1; B <= 3; ++B) {
      for (int C = 1; C <= 3; ++C) {
        for (int D = 0; D <= 5; ++D) {
          for (int E = 0; E <= 5; ++E) {
            const uint16_t packed = CascadesTreeEncoder::Encode(A, B, C, D, E);
            const auto [dA, dB, dC, dD, dE] = CascadesTreeEncoder::Decode(packed);
            ++checked;
            if (dA != A || dB != B || dC != C || dD != D || dE != E) {
              if (mismatches < 5) {
                std::cout << "FAIL CascadesTreeEncoder round-trip ("
                          << A << "," << B << "," << C << "," << D << "," << E
                          << ") -> packed=" << packed << " -> ("
                          << dA << "," << dB << "," << dC << "," << dD << "," << dE << ")\n";
              }
              ++mismatches;
            }
          }
        }
      }
    }
  }
  if (checked != 2592 || mismatches > 0) {
    std::cout << "FAIL CascadesTreeEncoder total mismatches=" << mismatches
              << " out of " << checked << "\n";
    ++fail;
  }

  // 2. GetLepSource checks
  if (GetLepSource(11, 11, 25) != kSignal) {
    std::cout << "FAIL GetLepSource(11, 11, 25 [Higgs]) expected kSignal, got "
              << GetLepSource(11, 11, 25) << "\n";
    ++fail;
  }
  if (GetLepSource(-13, -13, 25) != kSignal) {
    std::cout << "FAIL GetLepSource(-13, -13, 25 [Higgs]) expected kSignal, got "
              << GetLepSource(-13, -13, 25) << "\n";
    ++fail;
  }
  // Raw photon mother (without prompt statusFlag) must NOT be classified as kSignal
  if (GetLepSource(11, 11, 22) != kLF) {
    std::cout << "FAIL GetLepSource(11, 11, 22 [non-prompt photon]) expected kLF, got "
              << GetLepSource(11, 11, 22) << "\n";
    ++fail;
  }
  if (GetLepSource(11, 11, 23) != kSignal || GetLepSource(13, 13, 24) != kSignal ||
      GetLepSource(11, 11, 1000024) != kSignal || GetLepSource(11, 11, -1000024) != kSignal) {
    std::cout << "FAIL GetLepSource prompt Z/W/SUSY check failed\n";
    ++fail;
  }
  if (GetLepSource(11, 11, 15) != kTau) {
    std::cout << "FAIL GetLepSource tau check failed\n";
    ++fail;
  }
  if (GetLepSource(11, 11, 521) != kHFB || GetLepSource(11, 11, 411) != kHFC) {
    std::cout << "FAIL GetLepSource HF B/C check failed\n";
    ++fail;
  }
  if (GetLepSource(11, 13, 23) != kFake) {
    std::cout << "FAIL GetLepSource wrong-flavor fake check failed\n";
    ++fail;
  }

  if (fail == 0) {
    std::cout << "test_d10_cascades_and_lepsource: PASS\n";
    return 0;
  }
  return 1;
}
