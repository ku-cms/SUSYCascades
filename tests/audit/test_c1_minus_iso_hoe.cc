#include <functional>
#include <iostream>

#include "ElectronVIDHelper.hh"

namespace {

int make_bitmap(int base_val, int hoe_val, int iso_val,
                int override_shift = -1, int override_val = 0) {
  constexpr int kEnforcedShifts[8] = {0, 3, 6, 9, 12, 18, 24, 27};
  int bm = 0;
  for (int s : kEnforcedShifts) {
    const int v = (s == override_shift) ? override_val : base_val;
    bm |= ((v & 0b111) << s);
  }
  bm |= ((hoe_val & 0b111) << 15);
  bm |= ((iso_val & 0b111) << 21);
  return bm;
}

} // namespace

int main() {
  int failures = 0;
  const auto ge = std::greater_equal<int>();
  constexpr int kEnforcedShifts[8] = {0, 3, 6, 9, 12, 18, 24, 27};

  // 1. Pre-UL (isRun3=false, isUL=false): bypassed, bitmap 0 returns true
  if (!ElectronVIDHelper::minus_iso_hoe(false, false, 0, 2, ge)) {
    std::cerr << "FAIL [pre-UL bitmap=0 thr=2]: expected true, got false\n";
    ++failures;
  }
  if (!ElectronVIDHelper::minus_iso_hoe(false, false, 0, 4, ge)) {
    std::cerr << "FAIL [pre-UL bitmap=0 thr=4]: expected true, got false\n";
    ++failures;
  }

  // 2. Run 2 UL (isRun3=false, isUL=true): 8 non-Iso/non-H/E cuts enforced,
  //    H/E (shift 15) and RelPFIso (shift 21) ignored
  const int all_pass_4_zero_hoe_iso = make_bitmap(4, 0, 0);
  if (!ElectronVIDHelper::minus_iso_hoe(false, true, all_pass_4_zero_hoe_iso, 2, ge)) {
    std::cerr << "FAIL [UL all=4 hoe=0 iso=0 thr=2]: expected true, got false\n";
    ++failures;
  }
  if (!ElectronVIDHelper::minus_iso_hoe(false, true, all_pass_4_zero_hoe_iso, 4, ge)) {
    std::cerr << "FAIL [UL all=4 hoe=0 iso=0 thr=4]: expected true, got false\n";
    ++failures;
  }

  const int all_pass_2_zero_hoe_iso = make_bitmap(2, 0, 0);
  if (!ElectronVIDHelper::minus_iso_hoe(false, true, all_pass_2_zero_hoe_iso, 2, ge)) {
    std::cerr << "FAIL [UL all=2 hoe=0 iso=0 thr=2]: expected true, got false\n";
    ++failures;
  }
  if (ElectronVIDHelper::minus_iso_hoe(false, true, all_pass_2_zero_hoe_iso, 4, ge)) {
    std::cerr << "FAIL [UL all=2 hoe=0 iso=0 thr=4]: expected false, got true\n";
    ++failures;
  }

  if (ElectronVIDHelper::minus_iso_hoe(false, true, 0, 2, ge)) {
    std::cerr << "FAIL [UL bitmap=0 thr=2]: expected false, got true\n";
    ++failures;
  }
  if (ElectronVIDHelper::minus_iso_hoe(false, true, 0, 4, ge)) {
    std::cerr << "FAIL [UL bitmap=0 thr=4]: expected false, got true\n";
    ++failures;
  }

  for (int shift : kEnforcedShifts) {
    const int bm_fail_2 = make_bitmap(4, 0, 0, shift, 1);
    if (ElectronVIDHelper::minus_iso_hoe(false, true, bm_fail_2, 2, ge)) {
      std::cerr << "FAIL [UL shift=" << shift << " val=1 thr=2]: expected false, got true\n";
      ++failures;
    }
    const int bm_fail_4 = make_bitmap(4, 0, 0, shift, 3);
    if (ElectronVIDHelper::minus_iso_hoe(false, true, bm_fail_4, 4, ge)) {
      std::cerr << "FAIL [UL shift=" << shift << " val=3 thr=4]: expected false, got true\n";
      ++failures;
    }
  }

  // 3. Run 3 (isRun3=true, isUL=false): same 8 cuts enforced, H/E (15) & Iso (21) ignored
  if (!ElectronVIDHelper::minus_iso_hoe(true, false, all_pass_4_zero_hoe_iso, 2, ge)) {
    std::cerr << "FAIL [Run3 all=4 hoe=0 iso=0 thr=2]: expected true, got false\n";
    ++failures;
  }
  if (!ElectronVIDHelper::minus_iso_hoe(true, false, all_pass_4_zero_hoe_iso, 4, ge)) {
    std::cerr << "FAIL [Run3 all=4 hoe=0 iso=0 thr=4]: expected true, got false\n";
    ++failures;
  }
  for (int shift : kEnforcedShifts) {
    const int bm_fail_2 = make_bitmap(4, 0, 0, shift, 1);
    if (ElectronVIDHelper::minus_iso_hoe(true, false, bm_fail_2, 2, ge)) {
      std::cerr << "FAIL [Run3 shift=" << shift << " val=1 thr=2]: expected false, got true\n";
      ++failures;
    }
    const int bm_fail_4 = make_bitmap(4, 0, 0, shift, 3);
    if (ElectronVIDHelper::minus_iso_hoe(true, false, bm_fail_4, 4, ge)) {
      std::cerr << "FAIL [Run3 shift=" << shift << " val=3 thr=4]: expected false, got true\n";
      ++failures;
    }
  }

  if (failures > 0) {
    std::cout << "test_c1_minus_iso_hoe: FAIL (" << failures << " failures)\n";
    return 1;
  }
  std::cout << "test_c1_minus_iso_hoe: PASS\n";
  return 0;
}
