// SOURCES: src/BtagSFTool.cc src/FormulaBin.cc
// NEEDS: roofit
// Audit regression test (D3): BtagSFTool::EFF must clamp pT/eta to valid bin range
// (preventing >1000 GeV overflow -> EFF=0), preserve signed eta [-2.4, 2.4],
// and SetEfficiencies must throw std::runtime_error on missing files, cache m_effKey,
// and detach histograms (SetDirectory(nullptr)) so deleting the TFile on disk causes no leak/UB.
#include "BtagSFTool.hh"

#include <TFile.h>
#include <TH2D.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

struct TempDir {
  std::string path;
  std::vector<std::string> files;

  TempDir() {
    char tmpl[] = "/tmp/test_d3_btagsftool_XXXXXX";
    char* d = mkdtemp(tmpl);
    if (!d) throw std::runtime_error("mkdtemp failed");
    path = d;
  }

  std::string make_file(const std::string& name) {
    std::string full = path + "/" + name;
    files.push_back(full);
    return full;
  }

  ~TempDir() {
    for (const auto& f : files) std::remove(f.c_str());
    if (!path.empty()) rmdir(path.c_str());
  }
};

static void write_synthetic_btag_file(const std::string& filename, const std::string& tag) {
  const double ptBins[]  = {20., 30., 50., 70., 100., 140., 200., 300., 600., 1000.};
  const double etaBins[] = {-2.4, -1.305, 0., 1.305, 2.4};
  const int nPt = 9;
  const int nEta = 4;

  TFile f(filename.c_str(), "RECREATE");
  TDirectory* dir = f.mkdir("Histograms");
  dir->cd();

  for (int flav = 0; flav < 3; ++flav) {
    std::string base = "hist_btag__" + tag + "_flavor" + std::to_string(flav);
    TH2D h_den((base + "_den").c_str(), "", nPt, ptBins, nEta, etaBins);
    TH2D h_num((base + "_num").c_str(), "", nPt, ptBins, nEta, etaBins);

    for (int ix = 1; ix <= nPt; ++ix) {
      for (int iy = 1; iy <= nEta; ++iy) {
        const double total = 100.0;
        double pass = (iy <= 2) ? 60.0 : 80.0;
        if (flav == 1) pass = (iy <= 2) ? 20.0 : 30.0;
        if (flav == 2) pass = (iy <= 2) ? 2.0  : 4.0;
        h_den.SetBinContent(ix, iy, total);
        h_num.SetBinContent(ix, iy, pass);
      }
    }
    h_den.Write();
    h_num.Write();
  }
  f.Close();
}

int main() {
  int fail = 0;
  TempDir tmp;

  // 1. Missing file must throw std::runtime_error (fail loudly, not silently return)
  {
    BtagSFTool tool;
    bool threw = false;
    try {
      tool.SetEfficiencies(tmp.path + "/does_not_exist.root", "test_ds");
    } catch (const std::runtime_error&) {
      threw = true;
    }
    if (!threw) {
      std::cout << "FAIL missing-file SetEfficiencies did not throw std::runtime_error\n";
      ++fail;
    }
  }

  // 2. Load valid synthetic 2D BtagEff file
  const std::string rootfile = tmp.make_file("BtagEff_test.root");
  const std::string tag = "TTJets_Summer24_130X";
  write_synthetic_btag_file(rootfile, tag);

  BtagSFTool tool;
  tool.SetEfficiencies(rootfile, tag);

  // 3. Signed eta must be preserved: -eta efficiency (0.60) != +eta efficiency (0.80)
  const double eff_neg = tool.EFF(150.0, -1.8, 0, false);
  const double eff_pos = tool.EFF(150.0, +1.8, 0, false);
  if (std::fabs(eff_neg - 0.60) > 1e-6 || std::fabs(eff_pos - 0.80) > 1e-6) {
    std::cout << "FAIL signed-eta EFF expected (0.60, 0.80), got ("
              << eff_neg << ", " << eff_pos << ")\n";
    ++fail;
  }

  // 4. High-pT (>1000 GeV) jet must clamp to last pT bin [600, 1000], NOT return 0.0 overflow
  const double eff_high_pt = tool.EFF(1500.0, +0.5, 0, false);
  if (std::fabs(eff_high_pt - 0.80) > 1e-6) {
    std::cout << "FAIL pT>1000 overflow clamping expected 0.80, got " << eff_high_pt << "\n";
    ++fail;
  }

  // 5. Low-pT (<20 GeV) underflow must clamp to first pT bin [20, 30]
  const double eff_low_pt = tool.EFF(10.0, -0.5, 0, false);
  if (std::fabs(eff_low_pt - 0.60) > 1e-6) {
    std::cout << "FAIL pT<20 underflow clamping expected 0.60, got " << eff_low_pt << "\n";
    ++fail;
  }

  // 6. Caching & detachment: delete the ROOT file on disk; repeated SetEfficiencies with
  //    the same (file, tag) must hit the cache (no throw!) and EFF must still work cleanly.
  std::remove(rootfile.c_str());
  try {
    tool.SetEfficiencies(rootfile, tag);
  } catch (const std::exception& e) {
    std::cout << "FAIL SetEfficiencies cache miss after file deletion: " << e.what() << "\n";
    ++fail;
  }
  const double eff_after_rm = tool.EFF(1200.0, +1.5, 1, false);
  if (std::fabs(eff_after_rm - 0.30) > 1e-6) {
    std::cout << "FAIL EFF after TFile deletion expected 0.30, got " << eff_after_rm << "\n";
    ++fail;
  }

  if (fail == 0) {
    std::cout << "test_d3_btagsftool: PASS\n";
    return 0;
  }
  return 1;
}
