#ifndef SMSFlagTool_HH
#define SMSFlagTool_HH

#include <cstdint>
#include <string>
#include <unordered_map>

// Per-(run, lumi) bitmask flags for CMS RandomizedParameters SMS diagnostics.
// Keep ALL events during skimming and store this integer in the `SMSFlag` branch.
namespace SMSFlagBits {
  constexpr int OK            = 0;       // Clean lumi (default if no flag file loaded)
  constexpr int MISSING_DECAY = 1 << 0;  // 1: N2 -> C1 W* closed (0% in this lumi)
  constexpr int WRONG_MASS    = 1 << 1;  // 2: |median(m_gen(C1_from_N2) - mC1_nom)| > 1 GeV
  constexpr int LOW_MASS_TAIL = 1 << 2;  // 4: wider window below (min < -1 GeV or >2% < -0.5 GeV)
  constexpr int UNDECAYED     = 1 << 3;  // 8: >5% of N2 or C1 have status == 1
}

class SMSFlagTool {
public:
  SMSFlagTool() = default;
  virtual ~SMSFlagTool() = default;

  // Load a `run lumi flag` text file produced by extract_sms_lumi_flags.py.
  // Lines beginning with '#' and blank lines are ignored.
  void BuildMap(const std::string& flagfile);

  // O(1) lookup. Returns SMSFlagBits::OK (0) if no file was loaded or lumi is clean.
  int GetFlag(int run, int lumi) const;

  bool IsLoaded() const { return !m_flags.empty(); }

  static inline bool IsOK(int flag)           { return flag == SMSFlagBits::OK; }
  static inline bool IsMissingDecay(int flag) { return (flag & SMSFlagBits::MISSING_DECAY) != 0; }
  static inline bool IsWrongMass(int flag)    { return (flag & SMSFlagBits::WRONG_MASS) != 0; }
  static inline bool HasLowMassTail(int flag) { return (flag & SMSFlagBits::LOW_MASS_TAIL) != 0; }
  static inline bool IsUndecayed(int flag)    { return (flag & SMSFlagBits::UNDECAYED) != 0; }

private:
  static inline uint64_t MakeKey(int run, int lumi) {
    return (static_cast<uint64_t>(static_cast<uint32_t>(run)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(lumi));
  }

  std::unordered_map<uint64_t, int> m_flags;
};

#endif
