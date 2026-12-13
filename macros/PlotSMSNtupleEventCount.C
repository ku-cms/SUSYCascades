// Plot event counts from SMS_<parent>_<LSP> trees in the two TChiWW ntuples.
// Run from the repository root:
//   root -n -l -b -q 'macros/PlotSMSNtupleEventCount.C()'
// Optionally pass an output directory as the macro's first argument.

#include <iostream>
#include <memory>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH2D.h"
#include "TKey.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

namespace {

struct SMSInput {
  const char* label;
  const char* path;
};

const SMSInput inputs[] = {
  {"TChiWW_Summer20UL17",
   "/local-scratch/zflowers/NTUPLES/HADD/Summer20UL17_106X_SMS_FastSim_TChiWW/"
   "SMS-TChiWW_genHT-50_genMET-80_TuneCP5_13TeV-madgraphMLM-pythia8_Summer20UL17_106X.root"},
  {"TChiWW_Summer24",
   "/local-scratch/zflowers/NTUPLES/HADD/Summer24_130X_SMS_FastSim_TChiWW/"
   "SMS-TChiWW_Bin-genHT-50-genMET-80_TuneCP5_13p6TeV_madgraphMLM-pythia8_Summer24_130X.root"}
};

void FormatSMSHistogram(TH2D& hist, const char* yTitle)
{
  hist.GetXaxis()->SetTitle("M_{NLSP} [GeV]");
  hist.GetYaxis()->SetTitle(yTitle);
  hist.GetZaxis()->SetTitle("N_{events}");
  hist.GetXaxis()->CenterTitle();
  hist.GetYaxis()->CenterTitle();
  hist.GetZaxis()->CenterTitle();
  hist.GetXaxis()->SetTitleSize(0.06);
  hist.GetYaxis()->SetTitleSize(0.06);
  hist.GetZaxis()->SetTitleSize(0.05);
  hist.GetXaxis()->SetTitleOffset(1.06);
  hist.GetYaxis()->SetTitleOffset(1.12);
  hist.GetZaxis()->SetTitleOffset(1.15);
  if (hist.GetMaximum() > 0)
    hist.GetZaxis()->SetRangeUser(0.9 * hist.GetMinimum(0.0), 1.1 * hist.GetMaximum());
}

void DrawSMSHistogram(TH2D& hist, const std::string& label,
                      const std::string& outDir, TFile& output)
{
  const std::string canvasName = std::string(hist.GetName()) + "_canvas";
  TCanvas canvas(canvasName.c_str(), canvasName.c_str(), 700, 600);
  canvas.SetLeftMargin(0.15);
  canvas.SetRightMargin(0.18);
  canvas.SetBottomMargin(0.15);
  canvas.SetGridx();
  canvas.SetGridy();
  canvas.SetLogz();
  hist.Draw("COLZ");

  TLatex text;
  text.SetNDC();
  text.SetTextFont(42);
  text.SetTextSize(0.04);
  text.DrawLatex(0.01, 0.943, "#bf{CMS} Simulation Preliminary");
  text.SetTextSize(0.04);
  text.DrawLatex(0.65, 0.04, label.c_str());

  canvas.SaveAs((outDir + "/" + hist.GetName() + ".pdf").c_str());
  output.cd();
  hist.Write();
  canvas.Write();
}

void PlotSMSInput(const SMSInput& input, const std::string& outDir, TFile& output)
{
  std::unique_ptr<TFile> file(TFile::Open(input.path, "READ"));
  if (!file || file->IsZombie())
    throw std::runtime_error(std::string("Cannot open input: ") + input.path);

  const std::string label = input.label;
  TH2D hist((label + "_EventCount").c_str(), "", 60, 100., 500., 40, 0., 500.);
  TH2D histDM((label + "_dm_EventCount").c_str(), "", 60, 100., 500., 40, 0., 150.);
  hist.SetDirectory(nullptr);
  histDM.SetDirectory(nullptr);

  const std::regex pattern("^SMS_([0-9]+)_([0-9]+)$");
  std::set<std::string> seen;
  Long64_t total = 0;
  TIter next(file->GetListOfKeys());
  while (auto* key = static_cast<TKey*>(next())) {
    const std::string name = key->GetName();
    std::smatch match;
    if (!std::regex_match(name, match, pattern) || !seen.insert(name).second)
      continue;

    TTree* tree = nullptr;
    file->GetObject(name.c_str(), tree);
    if (!tree)
      throw std::runtime_error("Expected a TTree named " + name + " in " + input.path);

    const double parent = std::stod(match[1].str()) / 100.;
    const double lsp = std::stod(match[2].str()) / 100.;
    const Long64_t events = tree->GetEntries();
    total += events;
    hist.Fill(parent, lsp, events);
    histDM.Fill(parent, parent - lsp, events);
  }
  if (seen.empty())
    throw std::runtime_error(std::string("No nominal SMS_X_Y trees in ") + input.path);

  std::cout << label << ": " << seen.size() << " trees, " << total << " entries"
            << " (in plot ranges: " << hist.Integral() << ", "
            << histDM.Integral() << ")" << std::endl;

  FormatSMSHistogram(hist, "M_{LSP} [GeV]");
  FormatSMSHistogram(histDM, "M_{NLSP} - M_{LSP} [GeV]");
  DrawSMSHistogram(hist, label, outDir, output);
  DrawSMSHistogram(histDM, label, outDir, output);
}

} // namespace

void PlotSMSNtupleEventCount(const char* outputDir = "plots/SMS_TChiWW")
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  if (gSystem->mkdir(outputDir, true) != 0 && gSystem->AccessPathName(outputDir))
    throw std::runtime_error(std::string("Cannot create output directory: ") + outputDir);

  const std::string outDir = outputDir;
  TFile output((outDir + "/SMSNtupleEventCount.root").c_str(), "RECREATE");
  if (output.IsZombie())
    throw std::runtime_error("Cannot create output ROOT file in " + outDir);

  for (const auto& input : inputs)
    PlotSMSInput(input, outDir, output);
  output.Close();
}
