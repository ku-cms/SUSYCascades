// SOURCES: src/LHETool.cc
// Audit regression test (D9): LHETool::GetWeight must compute Hessian PDF uncertainty
// via quadrature relative to PDFWeights[0] (excluding alpha_s entries 101 & 102 in
// 103-entry arrays), floor down-variations at 0.0, guard mean <= 0, and handle
// replica sets cleanly.
#include "LHETool.hh"

#include <cmath>
#include <iostream>
#include <vector>

int main() {
  int fail = 0;
  LHETool lhe;

  // 1. Hessian 103-entry array: PDFWeights[0] = 1.0, eigenvectors 1..100 have
  //    first 4 shifted by +0.03 (so quadrature = sqrt(4 * 0.03^2) = 0.06),
  //    remaining 96 at 1.0, and alpha_s entries 101 & 102 set to huge values (5.0, 0.1)
  //    which MUST be excluded from the PDF quadrature sum.
  {
    std::vector<float> w(103, 1.0f);
    w[1] = 1.03f;
    w[2] = 1.03f;
    w[3] = 1.03f;
    w[4] = 1.03f;
    w[101] = 5.0f; // alpha_s up — must be excluded
    w[102] = 0.1f; // alpha_s down — must be excluded

    const double w_nom = lhe.GetWeight(103, w.data(), 0, 0, 0.f, 0.f, 0.f, 2024, 0);
    const double w_up  = lhe.GetWeight(103, w.data(), 0, 0, 0.f, 0.f, 0.f, 2024, 1);
    const double w_dn  = lhe.GetWeight(103, w.data(), 0, 0, 0.f, 0.f, 0.f, 2024, -1);

    if (std::fabs(w_nom - 1.0) > 1e-6) {
      std::cout << "FAIL Hessian nominal expected 1.0, got " << w_nom << "\n";
      ++fail;
    }
    // Quadrature err = sqrt(4 * 0.03^2) = 0.06 -> up = 1.06, down = 0.94
    if (std::fabs(w_up - 1.06) > 1e-4) {
      std::cout << "FAIL Hessian 103-entry up expected 1.06 (quadrature, excl alpha_s), got "
                << w_up << "\n";
      ++fail;
    }
    if (std::fabs(w_dn - 0.94) > 1e-4) {
      std::cout << "FAIL Hessian 103-entry down expected 0.94 (quadrature, excl alpha_s), got "
                << w_dn << "\n";
      ++fail;
    }
  }

  // 2. Down-variation floor at 0.0 when err > mean
  {
    std::vector<float> w(33, 1.0f);
    w[1] = 2.5f; // d = 1.5 -> err = 1.5 > mean=1.0 -> 1 - 1.5 = -0.5 -> must floor at 0.0
    const double w_dn = lhe.GetWeight(33, w.data(), 0, 0, 0.f, 0.f, 0.f, 2024, -1);
    if (w_dn < 0.0 || std::fabs(w_dn - 0.0) > 1e-6) {
      std::cout << "FAIL Hessian down-variation floor expected 0.0, got " << w_dn << "\n";
      ++fail;
    }
  }

  // 3. Guard mean <= 0.0 -> must return 1.0 (not NaN/Inf)
  {
    std::vector<float> w(33, 0.0f);
    const double w_up = lhe.GetWeight(33, w.data(), 0, 0, 0.f, 0.f, 0.f, 2024, 1);
    const double w_dn = lhe.GetWeight(33, w.data(), 0, 0, 0.f, 0.f, 0.f, 2024, -1);
    if (!std::isfinite(w_up) || std::fabs(w_up - 1.0) > 1e-6 ||
        !std::isfinite(w_dn) || std::fabs(w_dn - 1.0) > 1e-6) {
      std::cout << "FAIL mean<=0 guard expected (1.0, 1.0), got ("
                << w_up << ", " << w_dn << ")\n";
      ++fail;
    }
  }

  if (fail == 0) {
    std::cout << "test_d9_lhe_weights: PASS\n";
    return 0;
  }
  return 1;
}
