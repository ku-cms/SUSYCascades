#pragma once

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace FastSimJec {

struct L1Bin {
  double etaMin{0.0};
  double etaMax{0.0};
  double rhoMin{0.0};
  double rhoMax{0.0};
  double ptMin{0.0};
  double ptMax{0.0};
  double areaMin{0.0};
  double areaMax{0.0};
  double p[3]{0.0, 0.0, 0.0};
};

struct L2Bin {
  double etaMin{0.0};
  double etaMax{0.0};
  double ptMin{0.0};
  double ptMax{0.0};
  double p[11]{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

inline std::string eraTagForYear(int year) {
  if (year == 2016) return "Summer20FastSimUL16_V1_MC";
  if (year == 2017) return "Summer20FastSimUL17_V1_MC";
  if (year == 2018) return "Summer20FastSimUL18_V1_MC";
  return "";
}

class EraCorrector {
public:
  bool load(const std::string& l1Path, const std::string& l2Path) {
    std::vector<L1Bin> l1;
    std::vector<L2Bin> l2;
    if (!parseL1(l1Path, l1)) return false;
    if (!parseL2(l2Path, l2)) return false;
    std::sort(l1.begin(), l1.end(), [](const L1Bin& a, const L1Bin& b) {
      return a.etaMin < b.etaMin;
    });
    std::sort(l2.begin(), l2.end(), [](const L2Bin& a, const L2Bin& b) {
      return a.etaMin < b.etaMin;
    });
    l1Bins_ = std::move(l1);
    l2Bins_ = std::move(l2);
    return isLoaded();
  }

  bool isLoaded() const {
    return !l1Bins_.empty() && !l2Bins_.empty();
  }

  double evalL1(double eta, double rawPt, double area, double rho) const {
    if (!isLoaded() || rawPt <= 0.0) return 1.0;
    const L1Bin* b = findBin(l1Bins_, eta);
    if (!b) return 1.0;
    const double x = std::clamp(rho, b->rhoMin, b->rhoMax);
    const double y = std::clamp(rawPt, b->ptMin, b->ptMax);
    const double z = std::clamp(area, b->areaMin, b->areaMax);
    const double val =
        1.0 - (z / y) * (b->p[1] * (x - b->p[0]) * (1.0 + b->p[2] * std::log(y / 15.0)));
    return std::max(0.0001, val);
  }

  double evalL2(double eta, double ptL1) const {
    if (!isLoaded() || ptL1 <= 0.0) return 1.0;
    const L2Bin* b = findBin(l2Bins_, eta);
    if (!b) return 1.0;
    const double x = std::clamp(ptL1, b->ptMin, b->ptMax);
    double val = 1.0;
    if (x < b->p[10]) {
      val = b->p[9];
    } else {
      const double lx = std::log10(x);
      const double d5 = lx - b->p[5];
      const double d8 = lx - b->p[8];
      val = b->p[0]
          + b->p[1] / (lx * lx + b->p[2])
          + b->p[3] * std::exp(-(b->p[4] * d5 * d5))
          + b->p[6] * std::exp(-(b->p[7] * d8 * d8));
    }
    return std::max(0.0001, val);
  }

  double evalTotal(double eta, double rawPt, double area, double rho) const {
    if (!isLoaded() || rawPt <= 0.0) return 1.0;
    const double c1 = evalL1(eta, rawPt, area, rho);
    const double c2 = evalL2(eta, rawPt * c1);
    return c1 * c2;
  }

private:
  template <typename BinT>
  static const BinT* findBin(const std::vector<BinT>& bins, double eta) {
    for (const auto& b : bins) {
      if (eta >= b.etaMin && eta < b.etaMax) return &b;
    }
    return nullptr;
  }

  static bool parseL1(const std::string& path, std::vector<L1Bin>& out) {
    std::ifstream in(path);
    if (!in.is_open()) return false;
    std::string line;
    bool sawHeader = false;
    while (std::getline(in, line)) {
      if (line.find('{') != std::string::npos) {
        if (line.find("L1FastJet") == std::string::npos) return false;
        sawHeader = true;
        continue;
      }
      std::istringstream iss(line);
      L1Bin b;
      int nPar = 0;
      if (!(iss >> b.etaMin >> b.etaMax >> nPar
                >> b.rhoMin >> b.rhoMax >> b.ptMin >> b.ptMax
                >> b.areaMin >> b.areaMax
                >> b.p[0] >> b.p[1] >> b.p[2])) {
        continue;
      }
      if (nPar != 9) return false;
      out.push_back(b);
    }
    return sawHeader && !out.empty();
  }

  static bool parseL2(const std::string& path, std::vector<L2Bin>& out) {
    std::ifstream in(path);
    if (!in.is_open()) return false;
    std::string line;
    bool sawHeader = false;
    while (std::getline(in, line)) {
      if (line.find('{') != std::string::npos) {
        if (line.find("L2Relative") == std::string::npos) return false;
        sawHeader = true;
        continue;
      }
      std::istringstream iss(line);
      L2Bin b;
      int nPar = 0;
      if (!(iss >> b.etaMin >> b.etaMax >> nPar >> b.ptMin >> b.ptMax)) {
        continue;
      }
      if (nPar != 13) return false;
      for (int i = 0; i < 11; ++i) {
        if (!(iss >> b.p[i])) return false;
      }
      out.push_back(b);
    }
    return sawHeader && !out.empty();
  }

  std::vector<L1Bin> l1Bins_;
  std::vector<L2Bin> l2Bins_;
};

}  // namespace FastSimJec
