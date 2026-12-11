#include "../include/XsecTool.hh"
#include <math.h>

XsecTool::XsecTool(){

}

XsecTool::~XsecTool(){

}

void XsecTool::SetFileTag(const std::string& filetag){
  m_FileTag = filetag;
}

double XsecTool::GetXsec_BKG(const std::string& dataset) const {
  std::string normalized = dataset;
  if (normalized.find("Bin") != std::string::npos && 
     (normalized.find("WtoLNu") != std::string::npos ||
      normalized.find("DY") != std::string::npos)
     )
       normalized = NormalizeProcessName(dataset);
  if(m_Label2Xsec_BKG.count(normalized) == 0){
    return 0.;
  }

  return m_Label2Xsec_BKG[normalized]*1000.;
}

double XsecTool::GetXsec_SMS(const std::string& dataset, double MP, bool Run3) const {
  std::string label = "";
  double BR = 1.;
  if(m_N_SMS.count(dataset) > 0 || (Run3 && m_N_SMS.count(dataset + "_Run3") > 0))
    label = dataset;
  else {
    // Mutually exclusive routing (else-if) prevents substring collisions such as "T5" or "T1"
    // overwriting earlier electroweakino/slepton matches.
    if((dataset.find("Higgsino-N2N1")!=std::string::npos) ||
       (dataset.find("N2N1-higgsino")!=std::string::npos)){
      label = "N1N2_hino";
      if(dataset.find("ZToLL")!= std::string::npos ||
         dataset.find("ZTo2L")!= std::string::npos)
        BR = 0.10099;
    }
    else if((dataset.find("TChiWH")!=std::string::npos) ||
            (dataset.find("N2C1")!=std::string::npos)){
      label = "C1N2_hino";
      if(dataset.find("HToGG")!= std::string::npos)
        BR *= 0.00227;
      if(dataset.find("HToBB")!= std::string::npos)
        BR *= 0.584;
      if(dataset.find("WToLNu")!= std::string::npos)
        BR *= 0.322;
      if(dataset.find("ZToLL")!= std::string::npos ||
         dataset.find("ZTo2L")!= std::string::npos)
        BR *= 0.10099;
    }
    else if((dataset.find("C1N1")!=std::string::npos)){
      label = "CN_hino";
    }
    else if((dataset.find("C1C1")!=std::string::npos) ||
            (dataset.find("TChipmWW")!=std::string::npos) ||
            (dataset.find("TChiWW")!=std::string::npos) ||
            (dataset.find("TChipmSlepSnu")!=std::string::npos)){
      label = "C1C1_wino";
      if(dataset.find("WWTo2LNu")!= std::string::npos)
        BR = (3.*0.1086)*(3.*0.1086);
    }
    else if((dataset.find("TChiZZ")!=std::string::npos)){
      label = "N1N2_hino";
      if(dataset.find("ZToLL_ZToLL")!= std::string::npos)
        BR = 0.10099*0.10099;
      else if(dataset.find("ZToLL")!= std::string::npos ||
              dataset.find("ZTo2L")!= std::string::npos)
        BR = 0.10099;
    }
    else if((dataset.find("TChiWZ")!=std::string::npos) ||
            (dataset.find("TChiWG")!=std::string::npos)){
      label = "C1N2_wino";
      if(dataset.find("ZToLL")!= std::string::npos ||
         dataset.find("ZTo2L")!= std::string::npos)
        BR = 0.10099;
    }
    else if((dataset.find("T2tt")!=std::string::npos) ||
            (dataset.find("T2cc")!=std::string::npos) ||
            (dataset.find("T2bW")!=std::string::npos) ||
            (dataset.find("T2bt")!=std::string::npos) ||
            (dataset.find("T2tb")!=std::string::npos) ||
            (dataset.find("mStop")!=std::string::npos) ||
            (dataset.find("T2-4bd")!=std::string::npos) ||
            (dataset.find("T2bb")!=std::string::npos)){
      label = "StopStop";
    }
    else if((dataset.find("TSlepSlep")!=std::string::npos) ||
            // default to slepton xsec if for some reason end up here
            (dataset.find("Cascade")!=std::string::npos)){
      label = "SlepSlep_left";
    }
    else if((dataset.find("T1")!=std::string::npos) ||
            (dataset.find("T5")!=std::string::npos)){
      label = "GluinoGluino";
    }
  }

  // Avoid double "_Run3" suffix if caller already passed an explicit *_Run3 key
  if(Run3 && (label.size() < 5 || label.compare(label.size()-5, 5, "_Run3") != 0))
    label += "_Run3";

  if(m_N_SMS.count(label) == 0 ||
     m_Label2Mass_SMS.count(label) == 0 ||
     m_Label2Xsec_SMS.count(label) == 0)
    return 0.;

  const auto& masses = m_Label2Mass_SMS.at(label);
  const auto& xsecs  = m_Label2Xsec_SMS.at(label);
  const size_t N = std::min(static_cast<size_t>(m_N_SMS.at(label)),
                            std::min(masses.size(), xsecs.size()));
  if(N < 2)
    return 0.;

  if(MP < masses[0] || MP > masses[N-1])
    return 0.;

  // Piecewise log-log interpolation: ln(sigma) linear in ln(m).
  // Matches tabulated grid points identically and reduces 50 GeV Run 3 midpoint
  // interpolation bias from +7-8% (log-linear) down to <0.5% at 125 GeV.
  for(size_t i = 0; i < N-1; i++){
    if(MP <= masses[i+1]){
      double x1 = masses[i];
      double x2 = masses[i+1];
      double y1 = xsecs[i];
      double y2 = xsecs[i+1];
      if(MP == x1) return BR*y1;
      if(MP == x2) return BR*y2;
      double t = log(MP/x1)/log(x2/x1);
      return BR*exp((1.0 - t)*log(y1) + t*log(y2));
    }
  }

  return 0.;
}

double XsecTool::GetXsec_SMS_code(const std::string& dataset, double MP, unsigned int code, bool Run3) const {
  if(code < 10) code += 10;
  std::string label = "";
  if(m_N_SMS.count(dataset) > 0)
    label = dataset;
  else {
    if(dataset.find("Cascade")!=std::string::npos){
      label = "Cascade";
      if (code % 10 == 1)      label += "_SlepSlep";
      else if (code % 10 == 2) label += "_SlepSnu";
      else if (code % 10 == 3) label += "_SnuSnu";
      else label += "_SlepSlep";
      if ((code / 10) % 10 == 1) label += "_left";
      else if ((code / 10) % 10 == 2) label += "_right";
      else label += "_left";
      if (code >= 100){
        if ((code / 100) % 10 == 1) label += "_plus";
        else if ((code / 100) % 10 == 2) label += "_minus";
      }
    }
  }
  if(Run3 && (label.size() < 5 || label.compare(label.size()-5, 5, "_Run3") != 0))
    label += "_Run3";

  if(m_N_SMS.count(label) == 0 ||
     m_Label2Mass_SMS.count(label) == 0 ||
     m_Label2Xsec_SMS.count(label) == 0)
    return 0.;

  const auto& masses = m_Label2Mass_SMS.at(label);
  const auto& xsecs  = m_Label2Xsec_SMS.at(label);
  const size_t N = std::min(static_cast<size_t>(m_N_SMS.at(label)),
                            std::min(masses.size(), xsecs.size()));
  if(N < 2)
    return 0.;

  if(MP < masses[0] || MP > masses[N-1])
    return 0.;

  double BR = 1.;
  for(size_t i = 0; i < N-1; i++){
    if(MP <= masses[i+1]){
      double x1 = masses[i];
      double x2 = masses[i+1];
      double y1 = xsecs[i];
      double y2 = xsecs[i+1];
      if(MP == x1) return BR*y1;
      if(MP == x2) return BR*y2;
      double t = log(MP/x1)/log(x2/x1);
      return BR*exp((1.0 - t)*log(y1) + t*log(y2));
    }
  }

  return 0.;
}

double XsecTool::GetXsec_Cascades(const std::string& dataset, double MP, bool Run3) const {
  std::string label = dataset;
  if(Run3) label += "_Run3";

  if(m_Label2Xsec_Cascades.count(label) == 0) // catch: sum SlepSnu+ (112) + SlepSnu- (212) + SlepSlep (211) + SnuSnu (113)
    return GetXsec_SMS_code(dataset, MP, 112, Run3)
            + GetXsec_SMS_code(dataset, MP, 212, Run3)
            + GetXsec_SMS_code(dataset, MP, 211, Run3)
            + GetXsec_SMS_code(dataset, MP, 113, Run3);
  else
    return m_Label2Xsec_Cascades[label];
  
  return 0.;
}

void XsecTool::LoadHiggsinoXsecCSV(const std::string& filepath){
  std::ifstream in(filepath);
  if(!in.is_open()){
    std::cerr << "XsecTool::LoadHiggsinoXsecCSV: could not open " << filepath << std::endl;
    return;
  }

  std::string line;
  std::getline(in, line); // skip header

  // model,id,MC1,MN1,MN2,point_id,run_key,runtime_s,returncode,
  // xsec_pb,xsec_err_pb,order,xsec_NNLO_NNLL_pb,xsec_NNLO_NNLL_err_pb,status,log
  constexpr int kCol_Model      = 0;
  constexpr int kCol_MN1        = 3;
  constexpr int kCol_MN2        = 4;
  constexpr int kCol_XsecNNLOPb = 12;
  constexpr int kCol_Status     = 14;
  constexpr double kPbToFb = 1000.;

  std::map<std::string, std::map<std::pair<int,int>, double>> tempPlus, tempMinus;

  while(std::getline(in, line)){
    if(line.empty()) continue;

    std::vector<std::string> tok;
    std::stringstream ss(line);
    std::string field;
    while(std::getline(ss, field, ',')) tok.push_back(field);
    if(tok.size() <= (size_t)kCol_Status) continue;

    const std::string& model  = tok[kCol_Model];
    const std::string& status = tok[kCol_Status];
    if(status != "ok") continue;

    double MN1_gev = std::stod(tok[kCol_MN1]);
    double MN2_gev = std::stod(tok[kCol_MN2]);
    double xsec_fb = std::stod(tok[kCol_XsecNNLOPb]) * kPbToFb;

    // split off energy tag
    bool Run3 = false;
    std::string base = model;
    if(base.size() > 5 && base.compare(base.size()-5, 5, "_13p6") == 0){
      Run3 = true;
      base = base.substr(0, base.size()-5);
    } else if(base.size() > 3 && base.compare(base.size()-3, 3, "_13") == 0){
      Run3 = false;
      base = base.substr(0, base.size()-3);
    } else {
      continue; // unrecognized energy tag
    }

    const std::string prefix = "higgsino_";
    if(base.compare(0, prefix.size(), prefix) != 0) continue;
    std::string channel = base.substr(prefix.size()); // N2C1plus, N2C1minus, N2N1, C1C1

    int MN1_q = static_cast<int>(std::lround(MN1_gev * kMassQuantumPerGeV));
    int MN2_q = static_cast<int>(std::lround(MN2_gev * kMassQuantumPerGeV));
    auto key = std::make_pair(MN1_q, MN2_q);

    std::string label;
    if(channel == "N2C1plus"){
      label = "C1N2_higgsino";
      if(Run3) label += "_Run3";
      tempPlus[label][key] = xsec_fb;
    }
    else if(channel == "N2C1minus"){
      label = "C1N2_higgsino";
      if(Run3) label += "_Run3";
      tempMinus[label][key] = xsec_fb;
    }
    else if(channel == "N2N1"){
      label = "N1N2_higgsino";
      if(Run3) label += "_Run3";
      m_Label2Xsec_Higgsino[label][key] = xsec_fb;
    }
    else if(channel == "C1C1"){
      label = "C1C1_higgsino";
      if(Run3) label += "_Run3";
      m_Label2Xsec_Higgsino[label][key] = xsec_fb;
    }
    // else: unrecognized channel, skip
  }

  // N2C1 = sum of plus and minus at each (MN1,MN2); grids match exactly
  for(const auto& labelGrid : tempPlus)
    for(const auto& pt : labelGrid.second)
      m_Label2Xsec_Higgsino[labelGrid.first][pt.first] += pt.second;

  for(const auto& labelGrid : tempMinus)
    for(const auto& pt : labelGrid.second)
      m_Label2Xsec_Higgsino[labelGrid.first][pt.first] += pt.second;
}

double XsecTool::GetXsec_Higgsino(const std::string& dataset, int MN1_q, int MN2_q, bool Run3) const {
  std::string label = "";
  double BR = 1.;

  if(dataset.find("N2C1") != std::string::npos || dataset.find("C1N2") != std::string::npos)
    label = "C1N2_higgsino";
  else if(dataset.find("N2N1") != std::string::npos || dataset.find("N1N2") != std::string::npos)
    label = "N1N2_higgsino";
  else if(dataset.find("C1C1") != std::string::npos)
    label = "C1C1_higgsino";
  else
    return 0.;

  if(dataset.find("ZToLL") != std::string::npos || dataset.find("ZTo2L") != std::string::npos)
    BR = 0.10099;

  if(Run3) label += "_Run3";

  if(m_Label2Xsec_Higgsino.count(label) == 0)
    return 0.;

  const auto& grid = m_Label2Xsec_Higgsino.at(label);
  auto it = grid.find({MN1_q, MN2_q});
  if(it == grid.end() && MN1_q > 0 && MN2_q > MN1_q){
    // Fallback for CMS NanoAOD GenModel +1 GeV rounding on MN2 (e.g. 526->525, 576->575 GeV)
    it = grid.find({MN1_q, MN2_q - kMassQuantumPerGeV});
  }
  if(it == grid.end())
    return 0.;

  return BR * it->second;
}

std::map<std::string,double> XsecTool::InitMap_Xsec_BKG(){
// NOTE: SIGNAL XSECS SHOULD BE STORED IN fb   BKG XSECS SHOULD BE STORED IN pb (CONVERTED TO fb ABOVE IN GetXsec_BKG())
  std::map<std::string,double> Label2Xsec;

  Label2Xsec["GJets_DR-0p4_HT-100To200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 5391.;
  Label2Xsec["GJets_DR-0p4_HT-200To400_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1168.;
  Label2Xsec["GJets_DR-0p4_HT-400To600_TuneCP5_13TeV-madgraphMLM-pythia8"] = 132.5;
  Label2Xsec["GJets_DR-0p4_HT-600ToInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 44.05;
  
  // DYjets NLO k-factors from https://twiki.cern.ch/twiki/bin/viewauth/CMS/SummaryTable1G25ns
  // HT "stitching" factors for DYjets 2017/2018 from
  // https://indico.cern.ch/event/781231/contributions/3263952/subcontributions/274982/attachments/1795600/2926947/190213_mc_discrep_ppd.pdf
  
  Label2Xsec["DYJetsToLL_M-50_HT-70to100_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 169.9 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-100to200_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 161.1 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-200to400_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 48.66 * 1.23 * 0.999;
  Label2Xsec["DYJetsToLL_M-50_HT-400to600_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 6.968 * 1.23 * 0.990;
  Label2Xsec["DYJetsToLL_M-50_HT-600to800_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 1.743 * 1.23 * 0.975;
  Label2Xsec["DYJetsToLL_M-50_HT-800to1200_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 0.6304 * 1.23 * 1.195;
  Label2Xsec["DYJetsToLL_M-50_HT-1200to2500_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 0.1933 * 1.23 * 0.9;
  Label2Xsec["DYJetsToLL_M-50_HT-2500toInf_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 0.003468 * 1.23 * 1.1;
  
  Label2Xsec["DYJetsToLL_M-50_HT-70to100_TuneCP5_13TeV-madgraphMLM-pythia8"] = 169.9 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-100to200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 161.1 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-200to400_TuneCP5_13TeV-madgraphMLM-pythia8"] = 48.66 * 1.23 * 0.999;
  Label2Xsec["DYJetsToLL_M-50_HT-400to600_TuneCP5_13TeV-madgraphMLM-pythia8"] = 6.968 * 1.23 * 0.990;
  Label2Xsec["DYJetsToLL_M-50_HT-600to800_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1.743 * 1.23 * 0.975;
  Label2Xsec["DYJetsToLL_M-50_HT-800to1200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.6304 * 1.23 * 1.195;
  Label2Xsec["DYJetsToLL_M-50_HT-1200to2500_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.1933 * 1.23 * 0.9;
  Label2Xsec["DYJetsToLL_M-50_HT-2500toInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.003468 * 1.23 * 1.1;
  
  Label2Xsec["DYJetsToLL_M-50_HT-70to100_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 169.9 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-100to200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 147.40 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-200to400_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 40.99 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-400to600_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 5.678 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-600to800_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1.367 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-800to1200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.6304 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-1200to2500_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.1514 * 1.23;
  Label2Xsec["DYJetsToLL_M-50_HT-2500toInf_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.003565 * 1.23;

  Label2Xsec["DYJetsToLL_M-4to50_HT-100to200_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 204.;
  Label2Xsec["DYJetsToLL_M-4to50_HT-200to400_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 54.39;
  Label2Xsec["DYJetsToLL_M-4to50_HT-400to600_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 5.697;
  Label2Xsec["DYJetsToLL_M-4to50_HT-600toInf_TuneCP5_PSWeights_13TeV-madgraphMLM-pythia8"] = 1.85;
  Label2Xsec["DYJetsToLL_M-4to50_HT-70to100_TuneCP5_PSweights_13TeV-madgraphMLM-pythia8"] = 145.5;
  
  Label2Xsec["DYJetsToLL_M-4to50_HT-100to200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 204.;
  Label2Xsec["DYJetsToLL_M-4to50_HT-200to400_TuneCP5_13TeV-madgraphMLM-pythia8"] = 54.39;
  Label2Xsec["DYJetsToLL_M-4to50_HT-400to600_TuneCP5_13TeV-madgraphMLM-pythia8"] = 5.697;
  Label2Xsec["DYJetsToLL_M-4to50_HT-600toInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1.85;
  
  Label2Xsec["DYJetsToLL_M-5to50_HT-100to200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 224.2;
  Label2Xsec["DYJetsToLL_M-5to50_HT-200to400_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 37.2;
  Label2Xsec["DYJetsToLL_M-5to50_HT-400to600_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 3.581;
  Label2Xsec["DYJetsToLL_M-5to50_HT-600toInf_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] =1.1241;
  Label2Xsec["DYJetsToLL_M-5to50_HT-70to100_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 301.2;
  Label2Xsec["DYJetsToLL_M-5to50_TuneCP5_13TeV-madgraphMLM-pythia8"] = 71310;
  Label2Xsec["DYJetsToLL_M-50_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 4963; // LO
  Label2Xsec["DYJetsToLL_M-50_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 6435.; // NLO EWK? QCD?
  Label2Xsec["DYJetsToLL_M-50_TuneCP5_13TeV-madgraphMLM-pythia8"] = 5343; // LO

  Label2Xsec["QCD_Pt_1000to1400_TuneCUETP8M1_13TeV_pythia8"] =  9.365;
  Label2Xsec["QCD_Pt_120to170_TuneCUETP8M1_13TeV_pythia8"] = 467500.0;
  Label2Xsec["QCD_Pt_1400to1800_TuneCUETP8M1_13TeV_pythia8"] = 0.8398;
  Label2Xsec["QCD_Pt_15to30_TuneCUETP8M1_13TeV_pythia8"] = 1820000000.0;
  Label2Xsec["QCD_Pt_170to300_TuneCUETP8M1_13TeV_pythia8"] = 117400.0;
  Label2Xsec["QCD_Pt_1800to2400_TuneCUETP8M1_13TeV_pythia8"] = 0.1124;
  Label2Xsec["QCD_Pt_2400to3200_TuneCUETP8M1_13TeV_pythia8"] = 0.006752;
  Label2Xsec["QCD_Pt_300to470_TuneCUETP8M1_13TeV_pythia8"] = 7753.0;
  Label2Xsec["QCD_Pt_30to50_TuneCUETP8M1_13TeV_pythia8"] = 138900000.0;
  Label2Xsec["QCD_Pt_3200toInf_TuneCUETP8M1_13TeV_pythia8"] = 0.0001626;
  Label2Xsec["QCD_Pt_470to600_TuneCUETP8M1_13TeV_pythia8"] = 642.1;
  Label2Xsec["QCD_Pt_50to80_TuneCUETP8M1_13TeV_pythia8"] = 19100000.0;
  Label2Xsec["QCD_Pt_600to800_TuneCUETP8M1_13TeV_pythia8"] = 185.9;
  Label2Xsec["QCD_Pt_800to1000_TuneCUETP8M1_13TeV_pythia8"] = 32.05;
  Label2Xsec["QCD_Pt_80to120_TuneCUETP8M1_13TeV_pythia8"] = 2735000.0; 
  Label2Xsec["QCD_Pt_1000to1400_TuneCP5_13TeV_pythia8"] = 7.47;
  Label2Xsec["QCD_Pt_120to170_TuneCP5_13TeV_pythia8"] = 407300.0;
  Label2Xsec["QCD_Pt_1400to1800_TuneCP5_13TeV_pythia8"] =0.6484;
  Label2Xsec["QCD_Pt_15to30_TuneCP5_13TeV_pythia8"] = 1246000000.0;
  Label2Xsec["QCD_Pt_170to300_TuneCP5_13TeV_pythia8"] = 103500.0;
  Label2Xsec["QCD_Pt_1800to2400_TuneCP5_13TeV_pythia8"] = 0.08743;
  Label2Xsec["QCD_Pt_2400to3200_TuneCP5_13TeV_pythia8"] = 0.005236;
  Label2Xsec["QCD_Pt_300to470_TuneCP5_13TeV_pythia8"] = 6830.0;
  Label2Xsec["QCD_Pt_30to50_TuneCP5_13TeV_pythia8"] = 106900000.0;;
  Label2Xsec["QCD_Pt_3200toInf_TuneCP5_13TeV_pythia8"] = 0.0001357;
  Label2Xsec["QCD_Pt_470to600_TuneCP5_13TeV_pythia8"] = 552.1;
  Label2Xsec["QCD_Pt_50to80_TuneCP5_13TeV_pythia8"] = 15710000.0;
  Label2Xsec["QCD_Pt_600to800_TuneCP5_13TeV_pythia8"] = 156.5;
  Label2Xsec["QCD_Pt_800to1000_TuneCP5_13TeV_pythia8"] = 26.28;
  Label2Xsec["QCD_Pt_80to120_TuneCP5_13TeV_pythia8"] = 2336000.0;
  Label2Xsec["QCD_Pt-15to7000_TuneCUETP8M1_FlatP6_13TeV_pythia8"] = 1973000000.0;

  Label2Xsec["QCD_HT100to200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 28060000.0;
  Label2Xsec["QCD_HT200to300_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1710000.0;
  Label2Xsec["QCD_HT300to500_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 347500.0;
  Label2Xsec["QCD_HT500to700_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 32060.0;
  Label2Xsec["QCD_HT700to1000_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 6829.0;
  Label2Xsec["QCD_HT1000to1500_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1207.0;
  Label2Xsec["QCD_HT1500to2000_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 120.0;
  Label2Xsec["QCD_HT2000toInf_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 25.25;
  
  Label2Xsec["QCD_HT100to200_TuneCP5_13TeV-madgraph-pythia8"] = 23700000.0;
  Label2Xsec["QCD_HT200to300_TuneCP5_13TeV-madgraph-pythia8"] = 1547000.0;
  Label2Xsec["QCD_HT300to500_TuneCP5_13TeV-madgraph-pythia8"] = 322600.0;
  Label2Xsec["QCD_HT500to700_TuneCP5_13TeV-madgraph-pythia8"] = 29980.0;
  Label2Xsec["QCD_HT700to1000_TuneCP5_13TeV-madgraph-pythia8"] = 6310.0;
  Label2Xsec["QCD_HT1000to1500_TuneCP5_13TeV-madgraph-pythia8"] = 1088.0;
  Label2Xsec["QCD_HT1500to2000_TuneCP5_13TeV-madgraph-pythia8"] = 99.11;
  Label2Xsec["QCD_HT2000toInf_TuneCP5_13TeV-madgraph-pythia8"] = 20.23;

  Label2Xsec["QCD_HT100to200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 23590000.0;
  Label2Xsec["QCD_HT200to300_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1551000.0;
  Label2Xsec["QCD_HT300to500_TuneCP5_13TeV-madgraphMLM-pythia8"] = 323400.0;
  Label2Xsec["QCD_HT500to700_TuneCP5_13TeV-madgraphMLM-pythia8"] = 30140.0;
  Label2Xsec["QCD_HT700to1000_TuneCP5_13TeV-madgraphMLM-pythia8"] = 6344.0;
  Label2Xsec["QCD_HT1000to1500_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1092.0;
  Label2Xsec["QCD_HT1500to2000_TuneCP5_13TeV-madgraphMLM-pythia8"] = 99.76;
  Label2Xsec["QCD_HT2000toInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 20.35;
  
  Label2Xsec["ST_s-channel_4f_leptonDecays_TuneCP5_13TeV-madgraph-pythia8"] = 3.74;
  Label2Xsec["ST_s-channel_4f_hadronicDecays_TuneCP5_13TeV-madgraph-pythia8"] = 11.24;
  Label2Xsec["ST_t-channel_antitop_4f_InclusiveDecays_TuneCP5_13TeV-powheg-madspin-pythia8"] = 71.74;
  // CMS TOP WG 13 TeV NNLO+NNLL tW (71.7/2 = 35.85 pb each) * (1 - BR(W->qq)^2 = 0.54559)
  Label2Xsec["ST_tW_antitop_5f_NoFullyHadronicDecays_TuneCP5_13TeV-powheg-pythia8"] = 19.56;
  Label2Xsec["ST_tW_top_5f_NoFullyHadronicDecays_TuneCP5_13TeV-powheg-pythia8"] = 19.56;
  Label2Xsec["ST_tW_top_5f_inclusiveDecays_TuneCP5_13TeV-powheg-pythia8"] = 34.91;
  Label2Xsec["ST_tWll_5f_LO_TuneCP5_PSweights_13TeV-madgraph-pythia8"] = 0.01103;  
  Label2Xsec["ST_s-channel_4f_leptonDecays_TuneCP5_13TeV-amcatnlo-pythia8"] = 3.36;;
  Label2Xsec["ST_s-channel_4f_leptonDecays_TuneCP5_PSweights_13TeV-amcatnlo-pythia8"] = 3.36;;
  Label2Xsec["ST_t-channel_antitop_4f_inclusiveDecays_TuneCP5_13TeV-powhegV2-madspin-pythia8"] = 71.74;
  Label2Xsec["ST_t-channel_top_4f_inclusiveDecays_TuneCP5_13TeV-powhegV2-madspin-pythia8"] = 119.7;
  Label2Xsec["ST_tW_antitop_5f_NoFullyHadronicDecays_TuneCP5_PSweights_13TeV-powheg-pythia8"] = 35.85; /////////////////
  Label2Xsec["ST_tW_antitop_5f_inclusiveDecays_TuneCP5_PSweights_13TeV-powheg-pythia8"] = 35.85;
  Label2Xsec["ST_tW_top_5f_NoFullyHadronicDecays_TuneCP5_PSweights_13TeV-powheg-pythia8"] = 35.85; //////////////
  Label2Xsec["ST_tW_top_5f_inclusiveDecays_TuneCP5_PSweights_13TeV-powheg-pythia8"] = 35.85;
  Label2Xsec["ST_s-channel_4f_leptonDecays_13TeV-amcatnlo-pythia8_TuneCUETP8M1"] = 3.36;;
  Label2Xsec["ST_t-channel_antitop_4f_inclusiveDecays_13TeV-powhegV2-madspin-pythia8_TuneCUETP8M1"] = 71.74;
  Label2Xsec["ST_t-channel_top_4f_inclusiveDecays_13TeV-powhegV2-madspin-pythia8_TuneCUETP8M1"] = 119.7;
  Label2Xsec["ST_tW_antitop_5f_NoFullyHadronicDecays_13TeV-powheg_TuneCUETP8M1"] = 35.85; ////////////////////
  Label2Xsec["ST_tW_antitop_5f_inclusiveDecays_13TeV-powheg-pythia8_TuneCUETP8M1"] = 35.85;
  Label2Xsec["ST_tW_top_5f_NoFullyHadronicDecays_13TeV-powheg_TuneCUETP8M1"] = 35.85; //////////////////////
  Label2Xsec["ST_tW_top_5f_inclusiveDecays_13TeV-powheg-pythia8_TuneCUETP8M1"] = 35.85;
  Label2Xsec["ST_tWll_5f_LO_13TeV-MadGraph-pythia8"] = 0.01104;
  Label2Xsec["ST_tWnunu_5f_LO_13TeV-MadGraph-pythia8"] = 0.02122;
  Label2Xsec["ST_t-channel_antitop_5f_TuneCP5_PSweights_13TeV-powheg-pythia8"] = 71.74;
  Label2Xsec["ST_t-channel_top_5f_TuneCP5_13TeV-powheg-pythia8"] = 119.7;
  Label2Xsec["ST_tW_antitop_5f_inclusiveDecays_13TeV-powheg-pythia8_TuneCUETP8M2T4"] = 35.85;
  Label2Xsec["ST_tW_top_5f_inclusiveDecays_13TeV-powheg-pythia8_TuneCUETP8M2T4"] = 35.85;
  Label2Xsec["ST_t-channel_top_4f_InclusiveDecays_TuneCP5_13TeV-powheg-madspin-pythia8"] = 119.7;
  Label2Xsec["ST_tW_antitop_5f_inclusiveDecays_TuneCP5_13TeV-powheg-pythia8"] = 34.97;
  Label2Xsec["ST_tWnunu_5f_LO_TuneCP5_PSweights_13TeV-madgraph-pythia8"] = 0.02099;

  // Wjets NLO k-factors from https://twiki.cern.ch/twiki/bin/viewauth/CMS/SummaryTable1G25ns
  // HT "stitching" factors for Wjets 2017/2018 from
  // https://indico.cern.ch/event/781231/contributions/3263952/subcontributions/274982/attachments/1795600/2926947/190213_mc_discrep_ppd.pdf
  
  Label2Xsec["WJetsToLNu_HT-70To100_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1353.0 * 1.21;
  Label2Xsec["WJetsToLNu_HT-100To200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1346.0 * 1.21;
  Label2Xsec["WJetsToLNu_HT-200To400_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 360.1 * 1.21;
  Label2Xsec["WJetsToLNu_HT-400To600_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 48.8 * 1.21;
  Label2Xsec["WJetsToLNu_HT-600To800_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 12.07 * 1.21;
  Label2Xsec["WJetsToLNu_HT-800To1200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 5.497 * 1.21;
  Label2Xsec["WJetsToLNu_HT-1200To2500_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1.329 * 1.21;
  Label2Xsec["WJetsToLNu_HT-2500ToInf_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.03209 * 1.21;
  Label2Xsec["WJetsToLNu_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 61526.7;

  Label2Xsec["WJetsToLNu_HT-70To100_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1292.0 * 1.21;
  Label2Xsec["WJetsToLNu_HT-100To200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1395.0 * 1.21 * 0.993;
  Label2Xsec["WJetsToLNu_HT-200To400_TuneCP5_13TeV-madgraphMLM-pythia8"] = 407.9 * 1.21 * 1.002;
  Label2Xsec["WJetsToLNu_HT-400To600_TuneCP5_13TeV-madgraphMLM-pythia8"] = 57.48 * 1.21 * 1.009;
  Label2Xsec["WJetsToLNu_HT-600To800_TuneCP5_13TeV-madgraphMLM-pythia8"] = 12.87 * 1.21 * 1.120;
  Label2Xsec["WJetsToLNu_HT-800To1200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 5.366 * 1.21 * 1.21;
  Label2Xsec["WJetsToLNu_HT-1200To2500_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1.074 * 1.21 * 1.45;
  Label2Xsec["WJetsToLNu_HT-2500ToInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.008001 * 1.21 * 4.42;

  // Wjets Pt binned, xsec should be NLO (from generator via XsecDB https://cms-gen-dev.cern.ch/xsdb
  Label2Xsec["WJetsToLNu_Pt-50To100_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 3570.0;
  Label2Xsec["WJetsToLNu_Pt-100To250_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 779.1;
  Label2Xsec["WJetsToLNu_Pt-250To400_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 27.98;
  Label2Xsec["WJetsToLNu_Pt-400To600_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 3.604;
  Label2Xsec["WJetsToLNu_Pt-600ToInf_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 0.5545;
 
  Label2Xsec["WJetsToLNu_Pt-100To250_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 627.1;
  Label2Xsec["WJetsToLNu_Pt-250To400_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 21.83;
  Label2Xsec["WJetsToLNu_Pt-400To600_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 2.635;
  Label2Xsec["WJetsToLNu_Pt-50To100_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 3046.0;
  Label2Xsec["WJetsToLNu_Pt-600ToInf_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 0.4102;

  Label2Xsec["WW_TuneCP5_13TeV-pythia8"] = 118.8;
  Label2Xsec["WWTo2L2Nu_NNPDF31_TuneCP5_13TeV-powheg-pythia8"] = 12.719;
  Label2Xsec["WWTo2L2Nu_NNPDF31_TuneCP5_PSweights_13TeV-powheg-pythia8"] = 12.719;
  Label2Xsec["WWTo2L2Nu_13TeV-powheg"] = 10.48;
  Label2Xsec["WWToLNuQQ_13TeV-powheg"] = 43.53;
  Label2Xsec["WWToLNuQQ_NNPDF31_TuneCP5_13TeV-powheg-pythia8"] = 45.99;
  Label2Xsec["WWTo4Q_NNPDF31_TuneCP5_13TeV-powheg-pythia8"] = 47.73;
  Label2Xsec["WWTo4Q_13TeV-powheg"] = 53.98;

  Label2Xsec["WZ_TuneCUETP8M1_13TeV-pythia8"] = 50.7;
  Label2Xsec["WZ_TuneCP5_13TeV-pythia8"] = 50.7;
  Label2Xsec["WZTo1L1Nu2Q_13TeV_amcatnloFXFX_madspin_pythia8"] = 11.598;
  Label2Xsec["WZTo1L1Nu2Q_13TeV_TuneCP5_amcatnloFXFX_madspin_pythia8"] = 11.598;
  Label2Xsec["WZTo1L3Nu_13TeV_amcatnloFXFX_madspin_pythia8_v2"] = 3.312;
  Label2Xsec["WZTo1L3Nu_13TeV_amcatnloFXFX_madspin_pythia8"] = 3.312;
  Label2Xsec["WZTo2L2Q_13TeV_amcatnloFXFX_madspin_pythia8"] = 3.452;
  Label2Xsec["WZTo2L2Q_13TeV_amcatnloFXFX_madspin_pythia8"] = 3.452;
  Label2Xsec["WZTo3LNu_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 1.675;
  Label2Xsec["WZTo3LNu_TuneCUETP8M1_13TeV-powheg-pythia8"] = 1.675;
  // CMS UL16/17 XSDB SMP-RunIISummer20UL16MiniAOD-00054 (includes off-shell Z*/gamma* mll>4 GeV)
  Label2Xsec["WZTo3LNu_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 5.213;
  Label2Xsec["WZTo3LNu_TuneCP5_13TeV-powheg-pythia8"] = 1.675;
  Label2Xsec["ZW_Test"] = 50.7;

  Label2Xsec["ZZ_TuneCP5_13TeV-pythia8"] = 16.91;
  // CMS UL XSDB SUS-RunIISummer20UL16MiniAOD-00027 / UL17 (3-flavor e,mu,tau + gamma*, matches Run 3 1.031 pb)
  Label2Xsec["ZZTo2L2Nu_TuneCP5_13TeV_powheg_pythia8"] = 0.9738;
  Label2Xsec["ZZTo2L2Nu_13TeV_powheg_pythia8"] = 0.3415;
  Label2Xsec["ZZTo2L2Nu_13TeV_powheg_pythia8_ext1"] = 0.3415;
  Label2Xsec["ZZTo2L2Q_13TeV_powheg_pythia8"] = 1.194;
  Label2Xsec["ZZTo2L2Q_13TeV_amcatnloFXFX_madspin_pythia8"] = 1.194;
  Label2Xsec["ZZTo2Q2Nu_TuneCP5_13TeV_amcatnloFXFX_madspin_pythia8"] = 2.364;
  Label2Xsec["ZZTo2Q2Nu_13TeV_amcatnloFXFX_madspin_pythia8"] = 2.364;
  Label2Xsec["ZZTo4L_TuneCP5_13TeV_powheg_pythia8"] = 1.256;
  Label2Xsec["ZZTo4L_13TeV_powheg_pythia8"] = 1.325;
  Label2Xsec["ZZTo4Q_13TeV_amcatnloFXFX_madspin_pythia8"] = 8.265;

  Label2Xsec["WWW_4F_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.2086 ;
  Label2Xsec["WWW_4F_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.2158;
  Label2Xsec["WWG_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.2147 ;
  Label2Xsec["WWG_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.2147 ;
  Label2Xsec["WZG_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.04345;
  Label2Xsec["WZG_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.04123 ;
  Label2Xsec["WWZ_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.1676 ;
  Label2Xsec["WWZ_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.1651 ;
  Label2Xsec["WWZ_4F_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.1707 ;
  Label2Xsec["WZZ_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.05709;
  Label2Xsec["WZZ_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.05565;
  Label2Xsec["ZZZ_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.01398 ;
  Label2Xsec["ZZZ_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.01476;

  Label2Xsec["TTJets_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 831.76;
  Label2Xsec["TTJets_TuneCUETP8M2T4_13TeV-amcatnloFXFX-pythia8"] = 831.76;
  Label2Xsec["TTJets_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 831.76;
  Label2Xsec["TTJets_TuneCP5_13TeV-madgraphMLM-pythia8"] = 831.76;
  Label2Xsec["TT_TuneEE5C_13TeV-powheg-herwigpp"] = 831.76;
  
  Label2Xsec["TTJets_HT-1200to2500_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.1194;
  Label2Xsec["TTJets_HT-2500toInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.001445;
  Label2Xsec["TTJets_HT-600to800_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1.65;
  Label2Xsec["TTJets_HT-800to1200_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.6736;
  // CMS TOP WG 13 TeV NNLO+NNLL ttbar (831.76 pb) * BR(W->lnu)*BR(W->qq) = 182.7 pb
  Label2Xsec["TTJets_SingleLeptFromTbar_TuneCP5_13TeV-madgraphMLM-pythia8"] = 182.7;
  Label2Xsec["TTJets_DiLept_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 56.86;
  Label2Xsec["TTJets_HT-1200to2500_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.1194;
  Label2Xsec["TTJets_HT-2500toInf_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.001445;
  Label2Xsec["TTJets_HT-600to800_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1.65;
  Label2Xsec["TTJets_HT-800to1200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 0.6736;
  Label2Xsec["TTJets_SingleLeptFromT_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 114.0;
  Label2Xsec["TTJets_SingleLeptFromT_TuneCUETP8M1_13TeV-madgraphMLM-pythia8_single"] = 114.0;
  Label2Xsec["TTJets_SingleLeptFromTbar_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 114.0;
  Label2Xsec["TTTo2L2Nu_TuneCP5_13TeV-powheg-pythia8"] = 87.31 ;
  Label2Xsec["TTToHadronic_TuneCP5_13TeV-powheg-pythia8"] = 687.1;
  Label2Xsec["TTToSemiLeptonic_TuneCP5_13TeV-powheg-pythia8"] = 687.1;
  Label2Xsec["TTTo2L2Nu_TuneCUETP8M2_ttHtranche3_13TeV-powheg-pythia8"] = 87.31 ;
  Label2Xsec["TTToSemilepton_TuneCUETP8M2_ttHtranche3_13TeV-powheg-pythia8"] = 320.1;
  // CMS TOP WG 13 TeV NNLO+NNLL ttbar (831.76 pb) * BR(W->lnu)^2 = 88.34 pb; * BR(W->lnu)*BR(W->qq) = 182.7 pb
  Label2Xsec["TTJets_DiLept_TuneCP5_13TeV-madgraphMLM-pythia8"] = 88.34;
  Label2Xsec["TTJets_SingleLeptFromT_TuneCP5_13TeV-madgraphMLM-pythia8"] = 182.7;

  Label2Xsec["TTGJets_TuneCP5_13TeV-amcatnloFXFX-madspin-pythia8"] = 3.757;
  Label2Xsec["TTTT_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.008213;
  Label2Xsec["TTWJetsToLNu_TuneCP5_13TeV-amcatnloFXFX-madspin-pythia8"] = 0.2198;
  Label2Xsec["TTWJetsToQQ_TuneCP5_13TeV-amcatnloFXFX-madspin-pythia8"] = 0.4377;
  Label2Xsec["TTZToLLNuNu_M-10_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.2432;
  Label2Xsec["TTZToQQ_TuneCP5_13TeV-amcatnlo-pythia8"] = 0.5104;
  Label2Xsec["TTTT_TuneCP5_PSweights_13TeV-amcatnlo-pythia8"] = 0.008213;
  Label2Xsec["TTWJetsToLNu_TuneCP5_PSweights_13TeV-amcatnloFXFX-madspin-pythia8"] = 0.2043;
  Label2Xsec["TTGJets_TuneCUETP8M1_13TeV-amcatnloFXFX-madspin-pythia8"] = 3.795;
  Label2Xsec["TTTT_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.009103;
  Label2Xsec["TTWJetsToLNu_TuneCUETP8M1_13TeV-amcatnloFXFX-madspin-pythia8"] = 0.2043;
  Label2Xsec["TTWJetsToQQ_TuneCUETP8M1_13TeV-amcatnloFXFX-madspin-pythia8"] = 0.4062;
  Label2Xsec["TTZToLLNuNu_M-10_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.2529;
  Label2Xsec["TTZToQQ_TuneCUETP8M1_13TeV-amcatnlo-pythia8"] = 0.5297;
  Label2Xsec["TTWW_TuneCUETP8M2T4_13TeV-madgraph-pythia8"] = 0.007834;
  Label2Xsec["TTWW_TuneCP5_13TeV-madgraph-pythia8"] = 0.006992;

  Label2Xsec["TTWH_TuneCP5_13TeV-madgraph-pythia8"] = 0.001141;
  Label2Xsec["TTWW_TuneCP5_13TeV-madgraph-pythia8"] = 0.006979;
  Label2Xsec["TTWZ_TuneCP5_13TeV-madgraph-pythia8"] = 0.002441;
  Label2Xsec["TTZH_TuneCP5_13TeV-madgraph-pythia8"] = 0.00113;
  Label2Xsec["TTZZ_TuneCP5_13TeV-madgraph-pythia8"] = 0.001386;
  
  // Zjets NLO k-factors from https://twiki.cern.ch/twiki/bin/viewauth/CMS/SummaryTable1G25ns
  // HT "stitching" factors for Zjets 2017/2018 from
  // https://indico.cern.ch/event/781231/contributions/3263952/subcontributions/274982/attachments/1795600/2926947/190213_mc_discrep_ppd.pdf
  
  Label2Xsec["ZJetsToNuNu_HT-100To200_13TeV-madgraph"] = 280.35;
  Label2Xsec["ZJetsToNuNu_HT-200To400_13TeV-madgraph"] = 77.67;
  Label2Xsec["ZJetsToNuNu_HT-400To600_13TeV-madgraph"] = 10.73;
  Label2Xsec["ZJetsToNuNu_HT-600To800_13TeV-madgraph"] = 2.559;
  Label2Xsec["ZJetsToNuNu_HT-800To1200_13TeV-madgraph"] = 1.1796;
  Label2Xsec["ZJetsToNuNu_HT-1200To2500_13TeV-madgraph"] = 0.28833;
  Label2Xsec["ZJetsToNuNu_HT-2500ToInf_13TeV-madgraph"] = 0.006945;

  Label2Xsec["tZq_ll_4f_ckm_NLO_TuneCP5_13TeV-madgraph-pythia8"] = 0.07358; 
  // LHCHXSWG YR4 (arXiv:1610.07922) 13 TeV ttH = 0.5071 pb * BR(H->nonbb=0.4176, H->bb=0.5824)
  Label2Xsec["ttHToNonbb_M125_TuneCP5_13TeV-powheg-pythia8"] = 0.2118;
  Label2Xsec["ttHTobb_M125_TuneCP5_13TeV-powheg-pythia8"] = 0.2953;
  Label2Xsec["GJets_DR-0p4_HT-100To200_TuneCP5_13TeV-madgraphMLM-pythia8_v2"] = 5391;
  Label2Xsec["GJets_DR-0p4_HT-200To400_TuneCP5_13TeV-madgraphMLM-pythia8_v2"] = 1168;
  Label2Xsec["GJets_DR-0p4_HT-400To600_TuneCP5_13TeV-madgraphMLM-pythia8_v2"] = 132.5;
  Label2Xsec["VHToGG_M125_13TeV_amcatnloFXFX_madspin_pythia8"] = 2.162;
  Label2Xsec["WJetsToLNu_TuneCP5_13TeV-madgraphMLM-pythia8"] = 61526.7;
  Label2Xsec["tZq_ll_4f_ckm_NLO_TuneCP5_PSweights_13TeV-amcatnlo-pythia8"] = 0.07358;
  Label2Xsec["GJets_DR-0p4_HT-100To200_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 5363.0;
  Label2Xsec["GJets_DR-0p4_HT-200To400_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 1178.0;
  Label2Xsec["GJets_DR-0p4_HT-400To600_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 131.8;
  Label2Xsec["GJets_DR-0p4_HT-40To100_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 17410.0;
  Label2Xsec["GJets_DR-0p4_HT-600ToInf_TuneCUETP8M1_13TeV-madgraphMLM-pythia8"] = 44.27;

  Label2Xsec["GluGluHToZZTo4L_M125_13TeV_powheg2_JHUgenV6_pythia8"] = 0.01309;
  Label2Xsec["GluGluHToZZTo4L_M125_13TeV_powheg2_JHUGenV7011_pythia8"] = 0.01309;
  // LHCHXSWG YR4 13 TeV ggF (48.58 pb) * BR(H->ZZ=0.02619) * 2 * BR(Z->e,mu=0.06729) * BR(Z->nunu=0.2000)
  Label2Xsec["GluGluHToZZTo2L2Nu_M125_TuneCUETP8M1_13TeV_powheg2_JHUGenV735_pythia8"] = 0.03425;
  Label2Xsec["GluGluHToZZTo2L2Nu_M125_TuneCP5_13TeV_powheg2_JHUGenV735_pythia8"] = 0.03425;
  Label2Xsec["GluGluHToWWTo2L2Nu_M125_13TeV_powheg_JHUgenv628_pythia8"] = 1.11994;
  Label2Xsec["GluGluHToWWTo2L2Nu_M125_13TeV_powheg2_JHUGenV714_pythia8"] = 1.11994;
  Label2Xsec["GluGluHToWWToLNuQQ_M125_13TeV_powheg_JHUGenV628_pythia8"] = 2.3073;
  Label2Xsec["GluGluHToWWToLNuQQ_M125_NNPDF31_TuneCP5_PSweights_13TeV_powheg_JHUGen710_pythia8"] = 2.3073;
  Label2Xsec["GluGluHToWWToLNuQQ_M125_13TeV_powheg2_JHUGenV714_pythia8"] = 2.3073;
  Label2Xsec["GluGluHToTauTau_M125_13TeV_powheg_pythia8"] = 3.0410416;

  Label2Xsec["ZH_HToBB_ZToLL_M125_13TeV_powheg_pythia8"] = 0.0516;
  Label2Xsec["ZH_HToBB_ZToNuNu_M125_13TeV_powheg_pythia8"] = 0.10224;
  Label2Xsec["WplusH_HToBB_WToLNu_M125_13TeV_powheg_pythia8"] = 0.1594; // YR4 0.8400 * 0.5824 * 0.3259
  Label2Xsec["WminusH_HToBB_WToLNu_M125_13TeV_powheg_pythia8"] = 0.1002;
  Label2Xsec["VHToNonbb_M125_13TeV_amcatnloFXFX_madspin_pythia8"] = 0.9379;
  
  Label2Xsec["tZq_ll_4f_13TeV-amcatnlo-pythia8"] = 0.0758;
  Label2Xsec["ttHToNonbb_M125_TuneCUETP8M2_ttHtranche3_13TeV-powheg-pythia8"] = 0.5638;
  Label2Xsec["ttHTobb_M125_TuneCUETP8M2_ttHtranche3_13TeV-powheg-pythia8"] = 0.5638;
  
  Label2Xsec["WJetsToQQ_HT-800toInf_qc19_3j_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1;
  Label2Xsec["WJetsToQQ_HT400to600_qc19_3j_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1;
  Label2Xsec["WJetsToQQ_HT600to800_qc19_3j_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1;
 
  Label2Xsec["ZJetsToQQ_HT-800toInf_TuneCP5_13TeV-madgraphMLM-pythia8"] = 0.1051;
  Label2Xsec["ZJetsToQQ_HT400to600_TuneCP5_13TeV-madgraphMLM-pythia8"] = 1270.0;
  Label2Xsec["ZJetsToQQ_HT600to800_3j_TuneCP5_13TeV-madgraphMLM-pythia8"] = 135.0;
  
  Label2Xsec["ttH_M125_TuneCP5_13TeV-powheg-pythia8"] = 0.5269;
  Label2Xsec["ttWJets_TuneCP5_13TeV_madgraphMLM_pythia8"] = 0.4611;
  Label2Xsec["ttZJets_TuneCP5_13TeV_madgraphMLM_pythia8"] = 0.5407;
  
  Label2Xsec["WJetsToLNu_TuneCUETP8M1_13TeV-amcatnloFXFX-pythia8"] = 61526.7;

  // --- Run 2 UL GluGluH & VH overrides (XSDB carries raw pre-BR Powheg/aMC@NLO xsecs) ---
  // LHCHXSWG YR4 (arXiv:1610.07922) 13 TeV mH=125 GeV: ggF=48.58, W+H=0.8400, W-H=0.5328, ZH=0.8839 pb
  // YR4 BRs: H->bb=0.5824, H->nonbb=0.4176, H->WW=0.2137 (0.2152 at 125.09), H->tautau=0.06272, H->ZZ=0.02619, H->gg=0.002270
  Label2Xsec["GluGluHToWWTo2L2Nu_M-125_TuneCP5_13TeV-powheg-jhugen727-pythia8"] = 1.12155; // CMS UL XSDB HIG-RunIISummer20UL17MiniAODv2-12279
  Label2Xsec["GluGluHToTauTau_M-125_TuneCP5_13TeV-amcatnloFXFX-pythia8"] = 3.047;          // 48.58 * 0.06272
  Label2Xsec["GluGluHToWWToLNuQQ_M-125_TuneCP5_13TeV_powheg_jhugen751_pythia8"] = 4.6213;  // 2 * 2.31063 (XSDB omitted combinatorial factor 2; both W charges verified in MC)
  Label2Xsec["VHToNonbb_M125_TuneCP5_13TeV-amcatnloFXFX_madspin_pythia8"] = 0.9425;        // (1.373 + 0.8839) * 0.4176
  Label2Xsec["WminusH_HToBB_WToLNu_M-125_TuneCP5_13TeV-powheg-pythia8"] = 0.1011;          // 0.5328 * 0.5824 * 0.3259
  Label2Xsec["WplusH_HToBB_WToLNu_M-125_TuneCP5_13TeV-powheg-pythia8"] = 0.1594;           // 0.8400 * 0.5824 * 0.3259
  Label2Xsec["ZH_HToBB_ZToLL_M-125_TuneCP5_13TeV-powheg-pythia8"] = 0.05199;               // 0.8839 * 0.5824 * 0.10099
  Label2Xsec["ZH_HToBB_ZToNuNu_M-125_TuneCP5_13TeV-powheg-pythia8"] = 0.1030;              // 0.8839 * 0.5824 * 0.2000

  // --- Run 3 (13.6 TeV) GluGluH overrides ---
  // LHCHWG-2024-001 (arXiv:2402.09955) 13.6 TeV mH=125 GeV: ggF=52.23, W+H=0.8889, W-H=0.5677, ZH=0.9439 pb
  Label2Xsec["GluGluHto2Zto2L2Q_M-125_TuneCP5_13p6TeV_powheg-jhugenv7520-pythia8"] = 0.1931; // 52.23 * 0.02619 * 2 * 0.10099 * 0.6991 (was 1.0537: broken copy of ZZTo2L2Nu missing BR(H->ZZ))
  Label2Xsec["GluGluHtoZZto4L_M-125_TuneCP5_13p6TeV_powheg2-JHUGenV752-pythia8"] = 0.01406;
  Label2Xsec["GluGluHToTauTau_M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 3.264;
  Label2Xsec["GluGluHto2Wto2L2Nu_M-125_TuneCP5_13p6TeV_powheg-jhugen752-pythia8"] = 1.20195;
  Label2Xsec["GluGluHto2WtoLNu2Q_M-125_TuneCP5_13p6TeV_powheg-JHUGenV752-pythia8"] = 4.9526; // 2 * 2.47629 (XSDB omitted combinatorial factor 2; both W charges verified in MC)
  Label2Xsec["GluGluHtoZZto4L_M-125_TuneCP5_13p6TeV_powheg-jhugen-pythia8"] = 0.01406;
  Label2Xsec["GluGluH-HTo2Tau_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 3.264;
  Label2Xsec["GluGluH-Hto2Zto4L_Par-M-125_TuneCP5_13p6TeV_powheg-jhugen-pythia8"] = 0.01406;
  Label2Xsec["GluGluHto2Wto2L2Nu_Par-M-125_TuneCP5_13p6TeV_powheg-jhugen-pythia8"] = 1.20195;
  Label2Xsec["GluGluH-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 30.46728;
  Label2Xsec["GluGluH-Hto2G_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.1184259;
  Label2Xsec["GluGluH-HtoZG_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.0798201;

  // --- Run 3 (13.6 TeV) TTH overrides (arXiv:2503.15043 Table 2: NNLO+EW ttH = 0.5920 pb) ---
  Label2Xsec["TTHto2B_M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.344; // 0.5920 * 0.5824
  Label2Xsec["TTHtoNon2B_M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.248; // 0.5920 * 0.4176
  Label2Xsec["TTH-Hto2B-TTto2L2Nu_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.03662; // 0.5920 * 0.5824 * 0.3259^2
  Label2Xsec["TTH-Hto2B-TTtoLNu2Q_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.1515;  // 0.5920 * 0.5824 * 2 * 0.3259 * 0.6741
  Label2Xsec["TTH-Hto2B-TTto4Q_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.1567;     // 0.5920 * 0.5824 * 0.6741^2
  Label2Xsec["TTH-HtoNon2B_Par-M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.2472;         // 0.5920 * 0.4176

  // --- Run 3 (13.6 TeV) VH overrides (XSDB omits Higgs BRs; arXiv:2402.09955 Tables 3 & 4) ---
  Label2Xsec["VHtoGG_M-125_TuneCP5_13p6TeV_amcatnloFXFX-madspin-pythia8"] = 0.005450;                      // 2.401 * 0.002270 (was 2.556: 469x too high)
  Label2Xsec["VH_HtoNonbb_M-125_TuneCP5_13p6TeV_amcatnloFXFX-madspin-pythia8"] = 1.003;                    // 2.401 * 0.4176
  Label2Xsec["WminusH-HtoNon2B_Par-M-125_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"] = 0.2371;                  // 0.5677 * 0.4176
  Label2Xsec["WplusH-HtoNon2B_Par-M-125_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"] = 0.3712;                   // 0.8889 * 0.4176
  Label2Xsec["ZH-HtoNon2B_Par-M-125_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"] = 0.3942;                       // 0.9439 * 0.4176
  Label2Xsec["WminusH_Hto2B_WtoLNu_M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.1077;                        // 0.5677 * 0.5824 * 0.3259
  Label2Xsec["WminusH-WtoLNu-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.1077;               // 0.5677 * 0.5824 * 0.3259
  Label2Xsec["WminusH-Wto2Q-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.2229;                // 0.5677 * 0.5824 * 0.6741
  Label2Xsec["WplusH_Hto2B_WtoLNu_M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.1687;                         // 0.8889 * 0.5824 * 0.3259
  Label2Xsec["WplusH-WtoLNu-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.1687;                // 0.8889 * 0.5824 * 0.3259
  Label2Xsec["WplusH-Wto2Q-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.3490;                 // 0.8889 * 0.5824 * 0.6741
  Label2Xsec["ZH_Hto2B_Zto2L_M-125_TuneCP5_13p6TeV_powheg-pythia8"] = 0.05552;                             // 0.9439 * 0.5824 * 0.10099
  Label2Xsec["ZH-Zto2L-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.05552;                    // 0.9439 * 0.5824 * 0.10099
  Label2Xsec["ZH_Hto2B_Zto2Nu_M-125_TuneCP5_13p6TeV_powheg-minlo-pythia8"] = 0.1099;                       // 0.9439 * 0.5824 * 0.2000
  Label2Xsec["ZH-Zto2Nu-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.1099;                    // 0.9439 * 0.5824 * 0.2000
  Label2Xsec["ZH-Zto2Q-Hto2B_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-pythia8"] = 0.3843;                     // 0.9439 * 0.5824 * 0.6991

  // --- Run 3 (13.6 TeV) Single-Top tW, t-channel, s-channel overrides (CMS TOP WG / PDG W BRs) ---
  // Inclusive tW at 13.6 TeV = 87.9 pb (43.95 pb each for tW- and tbarW+); XSDB had 10.85 (LNu2Q) and 25.333 (4Q)
  Label2Xsec["TWminustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8"] = 19.31;                                     // 43.95 * 2 * 0.3259 * 0.6741
  Label2Xsec["TbarWplustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8"] = 19.31;                                   // 43.95 * 2 * 0.3259 * 0.6741
  Label2Xsec["TWminusto4Q_TuneCP5_13p6TeV_powheg-pythia8"] = 19.97;                                        // 43.95 * 0.6741^2
  Label2Xsec["TbarWplusto4Q_TuneCP5_13p6TeV_powheg-pythia8"] = 19.97;                                      // 43.95 * 0.6741^2
  // Exclusive Powheg t-channel & s-channel samples whose XSDB entries omit BR(W->lnu)=0.3259 / BR(W->qq)=0.6741
  Label2Xsec["TQbartoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8"] = 42.37;                               // 130.0 * 0.3259
  Label2Xsec["TQbarto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8"] = 87.63;                                // 130.0 * 0.6741
  Label2Xsec["TbarQtoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8"] = 25.60;                               // 78.56 * 0.3259
  Label2Xsec["TbarQto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8"] = 52.96;                                // 78.56 * 0.6741
  Label2Xsec["TBbartoLNu-s-channel_TuneCP5_13p6TeV_powheg-pythia8"] = 1.987;                               // 6.098 * 0.3259
  Label2Xsec["TbarBtoLNu-s-channel_TuneCP5_13p6TeV_powheg-pythia8"] = 1.247;                               // 3.825 * 0.3259

  // --- Run 3 (13.6 TeV) ttbar NNLO+NNLL normalization (LHCtopWG TOP++ 2.0: 923.6 pb) ---
  // Removes the 1.64x era discontinuity between MadGraph LO (2022/22EE/24/25) and aMC@NLO NLO (2023/23BPix)
  Label2Xsec["TTto2L2Nu-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8"] = 98.10;                               // 923.6 * 0.3259^2
  Label2Xsec["TTto2L2Nu-2Jets_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"] = 98.10;                              // 923.6 * 0.3259^2
  Label2Xsec["TTtoLplusNu2Q-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8"] = 202.9;                           // 923.6 * 0.3259 * 0.6741
  Label2Xsec["TTtoLminusNu2Q-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8"] = 202.9;                          // 923.6 * 0.3259 * 0.6741
  Label2Xsec["TTtoLplusNu2Q-2Jets_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"] = 202.9;                          // 923.6 * 0.3259 * 0.6741
  Label2Xsec["TTtoLminusNu2Q-2Jets_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"] = 202.9;                         // 923.6 * 0.3259 * 0.6741
  Label2Xsec["TTto4Q-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8"] = 419.7;                                  // 923.6 * 0.6741^2
  Label2Xsec["TTto4Q_TuneCP5_13p6TeV_powheg-pythia8"] = 419.7;                                             // 923.6 * 0.6741^2

  return Label2Xsec;
}

// Helper to normalize "Bin-" style process names to the canonical ordering
// Remove this once the 2024 "Bin-" style cross sections are available
std::string XsecTool::NormalizeProcessName(const std::string& process_name) const {
  // // WtoLNu: _Bin-HT-<ht>-MLNu-<mlnu>_  (dash-separated bins)
  // static const std::regex wPattern(
  //   R"(^(WtoLNu-4Jets)_Bin-(HT-[^-]+)-(MLNu-[^_]+)_(.+)$)"
  // );
  // // DYto2L: _Bin-HT-<ht>-MLL-<mll>_  (dash-separated bins)  
  // static const std::regex dyPattern(
  //   R"(^(DYto2L-4Jets)_Bin-(HT-[^-]+)-(MLL-[^_]+)_(.+)$)"
  // );

  // std::smatch m;
  // if (std::regex_match(process_name, m, wPattern) ||
  //     std::regex_match(process_name, m, dyPattern)) {
  //   // m[1]=prefix, m[2]=HT-range, m[3]=mass-range, m[4]=suffix
  //   return m[1].str() + "_" + m[3].str() + "_" + m[2].str() + "_" + m[4].str();
  // }
  return process_name;
}

void XsecTool::UpdateXsecFromJSON(const std::string& filename){
  std::ifstream file(filename);
  if (!file.is_open()) {
      std::cout << "Error: Could not open JSON file " << filename << std::endl;
      return;
  }

  file >> m_jsonData;  // Read JSON file

  for (const auto& item : m_jsonData) {
    std::string process_name = NormalizeProcessName(
      item["process_name"].get<std::string>() // remove this when all Bin style 2024 xsecs are available
    );
    //std::string process_name = item["process_name"].get<std::string>();
    if (m_Label2Xsec_BKG.find(process_name) != m_Label2Xsec_BKG.end()) {
        // If process is already in the initial map, keep the existing value and continue.
        continue;
    }

    // Resolve conflicts for the cross-section from the JSON
    ProcessInfo resolvedProcess = ResolveXsecConflict(process_name);

    // Add the resolved process to the map
    m_Label2Xsec_BKG[process_name] = resolvedProcess.cross_section;
  }
}

// Helper function to check if the MCM string matches the filetag era
// Strips CMSSW release suffix (e.g. Summer20UL17_106X -> Summer20UL17, Summer22EE_130X -> Summer22EE)
// and guards against prefix collisions (Summer22 vs Summer22EE, Summer23 vs Summer23BPix, UL16 vs UL16APV).
bool XsecTool::IsMCMMatchFileTag(const std::string& MCM) {
  if (m_FileTag.empty())
    return false;
  std::string era = m_FileTag;
  size_t us = era.find('_');
  if (us != std::string::npos)
    era = era.substr(0, us);
  if (era.empty())
    return false;
  size_t pos = MCM.find(era);
  if (pos == std::string::npos)
    return false;
  std::string tail = MCM.substr(pos + era.size());
  if (tail.rfind("EE", 0) == 0 || tail.rfind("BPix", 0) == 0 || tail.rfind("APV", 0) == 0)
    return false;
  return true;
}

ProcessInfo XsecTool::ResolveXsecConflict(const std::string& process_name){
std::vector<ProcessInfo> conflicts;

  // Gather all conflicting entries for the process
  for (const auto& item : m_jsonData) {
    //if (item["process_name"] == process_name) {
    // remove this when all Bin style 2024 xsecs are available
    if (NormalizeProcessName(item["process_name"].get<std::string>()) == process_name) {
      ProcessInfo conflict = {
        std::stod(item["cross_section"].get<std::string>()),
        item["accuracy"].get<std::string>(),
        item["MCM"].get<std::string>(),
        std::stod(item["total_uncertainty"].get<std::string>())
      };
      conflicts.push_back(conflict);
    }
  }

  if (conflicts.empty())
    return {0.0, "unknown", "", 0.0};
  // If there is only one entry, return it immediately
  if (conflicts.size() == 1)
    return conflicts[0];
  // Define accuracy order: unknown < LO < NLO < NNLO
  static const std::map<std::string, int> accuracy_order = {
    {"unknown", -1}, {"LO", 0}, {"NLO", 1}, {"NNLO", 2}
  };
  auto accRank = [](const std::string& acc) -> int {
    auto it = accuracy_order.find(acc);
    return (it != accuracy_order.end()) ? it->second : -1;
  };

  // Sort conflicts by accuracy, campaign match, and smaller uncertainty
  ProcessInfo resolvedProcess = conflicts[0];
  for (const auto& conflict : conflicts) {
    int c_rank = accRank(conflict.accuracy);
    int r_rank = accRank(resolvedProcess.accuracy);
    if (c_rank > r_rank) {
      resolvedProcess = conflict;
    } else if (c_rank == r_rank) {
      bool c_match = IsMCMMatchFileTag(conflict.MCM);
      bool r_match = IsMCMMatchFileTag(resolvedProcess.MCM);
      if (c_match && !r_match) {
        resolvedProcess = conflict;
      } else if (c_match == r_match && conflict.total_uncertainty < resolvedProcess.total_uncertainty) {
        resolvedProcess = conflict;
      }
    }
  }

  return resolvedProcess;
}

std::map<std::string,int> XsecTool::InitMap_N_SMS(){
  std::map<std::string,int> N_SMS;

  N_SMS["C1C1_hino"] = 57;
  N_SMS["C1C1_wino"] = 57;
  N_SMS["C1N2_hino"] = 57;
  N_SMS["C1N2_wino"] = 57;
  N_SMS["C1mN2_wino"] = 57;
  N_SMS["C1pN2_wino"] = 57;
  N_SMS["CN_hino"] = 28;
  N_SMS["N1N2_hino"] = 28;
  N_SMS["SlepSlep_left"] = 31;
  N_SMS["SlepSlep_right"] = 31;
  N_SMS["StopStop"] = 381;
  N_SMS["GluinoGluino"] = 501;

  // Run3 (13.6 TeV)
  N_SMS["C1C1_wino_Run3"] = 40;
  N_SMS["C1C1_hino_Run3"] = 38;
  N_SMS["C1N2_wino_Run3"] = 40;
  N_SMS["C1N2_hino_Run3"] = 15;
  N_SMS["N1N2_hino_Run3"] = 15;
  N_SMS["SlepSlep_left_Run3"] = 22;
  N_SMS["SlepSlep_right_Run3"] = 22;

  N_SMS["Cascade_SlepSlep_left_plus_Run3"] = 22;
  N_SMS["Cascade_SlepSlep_left_minus_Run3"] = 22;
  N_SMS["Cascade_SlepSlep_right_plus_Run3"] = 22;
  N_SMS["Cascade_SlepSlep_right_minus_Run3"] = 22;
  N_SMS["Cascade_SlepSnu_left_plus_Run3"] = 48;
  N_SMS["Cascade_SlepSnu_left_minus_Run3"] = 48;
  N_SMS["Cascade_SlepSnu_right_plus_Run3"] = 48;
  N_SMS["Cascade_SlepSnu_right_minus_Run3"] = 48;
  N_SMS["Cascade_SnuSnu_left_plus_Run3"] = 48;
  N_SMS["Cascade_SnuSnu_left_minus_Run3"] = 48;
  N_SMS["Cascade_SnuSnu_right_plus_Run3"] = 48;
  N_SMS["Cascade_SnuSnu_right_minus_Run3"] = 48;
  
  return N_SMS;
}

std::map<std::string,std::vector<double> > XsecTool::InitMap_Mass_SMS(){
  std::map<std::string,std::vector<double> > Label2Mass; 

  Label2Mass["C1C1_hino"] = std::vector<double>();
  Label2Mass["C1C1_hino"].push_back(100);
  Label2Mass["C1C1_hino"].push_back(125);
  Label2Mass["C1C1_hino"].push_back(150);
  Label2Mass["C1C1_hino"].push_back(175);
  Label2Mass["C1C1_hino"].push_back(200);
  Label2Mass["C1C1_hino"].push_back(225);
  Label2Mass["C1C1_hino"].push_back(250);
  Label2Mass["C1C1_hino"].push_back(275);
  Label2Mass["C1C1_hino"].push_back(300);
  Label2Mass["C1C1_hino"].push_back(325);
  Label2Mass["C1C1_hino"].push_back(350);
  Label2Mass["C1C1_hino"].push_back(375);
  Label2Mass["C1C1_hino"].push_back(400);
  Label2Mass["C1C1_hino"].push_back(425);
  Label2Mass["C1C1_hino"].push_back(450);
  Label2Mass["C1C1_hino"].push_back(475);
  Label2Mass["C1C1_hino"].push_back(500);
  Label2Mass["C1C1_hino"].push_back(525);
  Label2Mass["C1C1_hino"].push_back(550);
  Label2Mass["C1C1_hino"].push_back(575);
  Label2Mass["C1C1_hino"].push_back(600);
  Label2Mass["C1C1_hino"].push_back(625);
  Label2Mass["C1C1_hino"].push_back(650);
  Label2Mass["C1C1_hino"].push_back(675);
  Label2Mass["C1C1_hino"].push_back(700);
  Label2Mass["C1C1_hino"].push_back(725);
  Label2Mass["C1C1_hino"].push_back(750);
  Label2Mass["C1C1_hino"].push_back(775);
  Label2Mass["C1C1_hino"].push_back(800);
  Label2Mass["C1C1_hino"].push_back(825);
  Label2Mass["C1C1_hino"].push_back(850);
  Label2Mass["C1C1_hino"].push_back(875);
  Label2Mass["C1C1_hino"].push_back(900);
  Label2Mass["C1C1_hino"].push_back(925);
  Label2Mass["C1C1_hino"].push_back(950);
  Label2Mass["C1C1_hino"].push_back(975);
  Label2Mass["C1C1_hino"].push_back(1000);
  Label2Mass["C1C1_hino"].push_back(1025);
  Label2Mass["C1C1_hino"].push_back(1050);
  Label2Mass["C1C1_hino"].push_back(1075);
  Label2Mass["C1C1_hino"].push_back(1100);
  Label2Mass["C1C1_hino"].push_back(1125);
  Label2Mass["C1C1_hino"].push_back(1150);
  Label2Mass["C1C1_hino"].push_back(1175);
  Label2Mass["C1C1_hino"].push_back(1200);
  Label2Mass["C1C1_hino"].push_back(1225);
  Label2Mass["C1C1_hino"].push_back(1250);
  Label2Mass["C1C1_hino"].push_back(1275);
  Label2Mass["C1C1_hino"].push_back(1300);
  Label2Mass["C1C1_hino"].push_back(1325);
  Label2Mass["C1C1_hino"].push_back(1350);
  Label2Mass["C1C1_hino"].push_back(1375);
  Label2Mass["C1C1_hino"].push_back(1400);
  Label2Mass["C1C1_hino"].push_back(1425);
  Label2Mass["C1C1_hino"].push_back(1450);
  Label2Mass["C1C1_hino"].push_back(1475);
  Label2Mass["C1C1_hino"].push_back(1500);

  Label2Mass["C1C1_wino"] = std::vector<double>();
  Label2Mass["C1C1_wino"].push_back(100);
  Label2Mass["C1C1_wino"].push_back(125);
  Label2Mass["C1C1_wino"].push_back(150);
  Label2Mass["C1C1_wino"].push_back(175);
  Label2Mass["C1C1_wino"].push_back(200);
  Label2Mass["C1C1_wino"].push_back(225);
  Label2Mass["C1C1_wino"].push_back(250);
  Label2Mass["C1C1_wino"].push_back(275);
  Label2Mass["C1C1_wino"].push_back(300);
  Label2Mass["C1C1_wino"].push_back(325);
  Label2Mass["C1C1_wino"].push_back(350);
  Label2Mass["C1C1_wino"].push_back(375);
  Label2Mass["C1C1_wino"].push_back(400);
  Label2Mass["C1C1_wino"].push_back(425);
  Label2Mass["C1C1_wino"].push_back(450);
  Label2Mass["C1C1_wino"].push_back(475);
  Label2Mass["C1C1_wino"].push_back(500);
  Label2Mass["C1C1_wino"].push_back(525);
  Label2Mass["C1C1_wino"].push_back(550);
  Label2Mass["C1C1_wino"].push_back(575);
  Label2Mass["C1C1_wino"].push_back(600);
  Label2Mass["C1C1_wino"].push_back(625);
  Label2Mass["C1C1_wino"].push_back(650);
  Label2Mass["C1C1_wino"].push_back(675);
  Label2Mass["C1C1_wino"].push_back(700);
  Label2Mass["C1C1_wino"].push_back(725);
  Label2Mass["C1C1_wino"].push_back(750);
  Label2Mass["C1C1_wino"].push_back(775);
  Label2Mass["C1C1_wino"].push_back(800);
  Label2Mass["C1C1_wino"].push_back(825);
  Label2Mass["C1C1_wino"].push_back(850);
  Label2Mass["C1C1_wino"].push_back(875);
  Label2Mass["C1C1_wino"].push_back(900);
  Label2Mass["C1C1_wino"].push_back(925);
  Label2Mass["C1C1_wino"].push_back(950);
  Label2Mass["C1C1_wino"].push_back(975);
  Label2Mass["C1C1_wino"].push_back(1000);
  Label2Mass["C1C1_wino"].push_back(1025);
  Label2Mass["C1C1_wino"].push_back(1050);
  Label2Mass["C1C1_wino"].push_back(1075);
  Label2Mass["C1C1_wino"].push_back(1100);
  Label2Mass["C1C1_wino"].push_back(1125);
  Label2Mass["C1C1_wino"].push_back(1150);
  Label2Mass["C1C1_wino"].push_back(1175);
  Label2Mass["C1C1_wino"].push_back(1200);
  Label2Mass["C1C1_wino"].push_back(1225);
  Label2Mass["C1C1_wino"].push_back(1250);
  Label2Mass["C1C1_wino"].push_back(1275);
  Label2Mass["C1C1_wino"].push_back(1300);
  Label2Mass["C1C1_wino"].push_back(1325);
  Label2Mass["C1C1_wino"].push_back(1350);
  Label2Mass["C1C1_wino"].push_back(1375);
  Label2Mass["C1C1_wino"].push_back(1400);
  Label2Mass["C1C1_wino"].push_back(1425);
  Label2Mass["C1C1_wino"].push_back(1450);
  Label2Mass["C1C1_wino"].push_back(1475);
  Label2Mass["C1C1_wino"].push_back(1500);

  Label2Mass["C1N2_hino"] = std::vector<double>();
  Label2Mass["C1N2_hino"].push_back(100);
  Label2Mass["C1N2_hino"].push_back(125);
  Label2Mass["C1N2_hino"].push_back(150);
  Label2Mass["C1N2_hino"].push_back(175);
  Label2Mass["C1N2_hino"].push_back(200);
  Label2Mass["C1N2_hino"].push_back(225);
  Label2Mass["C1N2_hino"].push_back(250);
  Label2Mass["C1N2_hino"].push_back(275);
  Label2Mass["C1N2_hino"].push_back(300);
  Label2Mass["C1N2_hino"].push_back(325);
  Label2Mass["C1N2_hino"].push_back(350);
  Label2Mass["C1N2_hino"].push_back(375);
  Label2Mass["C1N2_hino"].push_back(400);
  Label2Mass["C1N2_hino"].push_back(425);
  Label2Mass["C1N2_hino"].push_back(450);
  Label2Mass["C1N2_hino"].push_back(475);
  Label2Mass["C1N2_hino"].push_back(500);
  Label2Mass["C1N2_hino"].push_back(525);
  Label2Mass["C1N2_hino"].push_back(550);
  Label2Mass["C1N2_hino"].push_back(575);
  Label2Mass["C1N2_hino"].push_back(600);
  Label2Mass["C1N2_hino"].push_back(625);
  Label2Mass["C1N2_hino"].push_back(650);
  Label2Mass["C1N2_hino"].push_back(675);
  Label2Mass["C1N2_hino"].push_back(700);
  Label2Mass["C1N2_hino"].push_back(725);
  Label2Mass["C1N2_hino"].push_back(750);
  Label2Mass["C1N2_hino"].push_back(775);
  Label2Mass["C1N2_hino"].push_back(800);
  Label2Mass["C1N2_hino"].push_back(825);
  Label2Mass["C1N2_hino"].push_back(850);
  Label2Mass["C1N2_hino"].push_back(875);
  Label2Mass["C1N2_hino"].push_back(900);
  Label2Mass["C1N2_hino"].push_back(925);
  Label2Mass["C1N2_hino"].push_back(950);
  Label2Mass["C1N2_hino"].push_back(975);
  Label2Mass["C1N2_hino"].push_back(1000);
  Label2Mass["C1N2_hino"].push_back(1025);
  Label2Mass["C1N2_hino"].push_back(1050);
  Label2Mass["C1N2_hino"].push_back(1075);
  Label2Mass["C1N2_hino"].push_back(1100);
  Label2Mass["C1N2_hino"].push_back(1125);
  Label2Mass["C1N2_hino"].push_back(1150);
  Label2Mass["C1N2_hino"].push_back(1175);
  Label2Mass["C1N2_hino"].push_back(1200);
  Label2Mass["C1N2_hino"].push_back(1225);
  Label2Mass["C1N2_hino"].push_back(1250);
  Label2Mass["C1N2_hino"].push_back(1275);
  Label2Mass["C1N2_hino"].push_back(1300);
  Label2Mass["C1N2_hino"].push_back(1325);
  Label2Mass["C1N2_hino"].push_back(1350);
  Label2Mass["C1N2_hino"].push_back(1375);
  Label2Mass["C1N2_hino"].push_back(1400);
  Label2Mass["C1N2_hino"].push_back(1425);
  Label2Mass["C1N2_hino"].push_back(1450);
  Label2Mass["C1N2_hino"].push_back(1475);
  Label2Mass["C1N2_hino"].push_back(1500);

  Label2Mass["C1N2_wino"] = std::vector<double>();
  Label2Mass["C1N2_wino"].push_back(100);
  Label2Mass["C1N2_wino"].push_back(125);
  Label2Mass["C1N2_wino"].push_back(150);
  Label2Mass["C1N2_wino"].push_back(175);
  Label2Mass["C1N2_wino"].push_back(200);
  Label2Mass["C1N2_wino"].push_back(225);
  Label2Mass["C1N2_wino"].push_back(250);
  Label2Mass["C1N2_wino"].push_back(275);
  Label2Mass["C1N2_wino"].push_back(300);
  Label2Mass["C1N2_wino"].push_back(325);
  Label2Mass["C1N2_wino"].push_back(350);
  Label2Mass["C1N2_wino"].push_back(375);
  Label2Mass["C1N2_wino"].push_back(400);
  Label2Mass["C1N2_wino"].push_back(425);
  Label2Mass["C1N2_wino"].push_back(450);
  Label2Mass["C1N2_wino"].push_back(475);
  Label2Mass["C1N2_wino"].push_back(500);
  Label2Mass["C1N2_wino"].push_back(525);
  Label2Mass["C1N2_wino"].push_back(550);
  Label2Mass["C1N2_wino"].push_back(575);
  Label2Mass["C1N2_wino"].push_back(600);
  Label2Mass["C1N2_wino"].push_back(625);
  Label2Mass["C1N2_wino"].push_back(650);
  Label2Mass["C1N2_wino"].push_back(675);
  Label2Mass["C1N2_wino"].push_back(700);
  Label2Mass["C1N2_wino"].push_back(725);
  Label2Mass["C1N2_wino"].push_back(750);
  Label2Mass["C1N2_wino"].push_back(775);
  Label2Mass["C1N2_wino"].push_back(800);
  Label2Mass["C1N2_wino"].push_back(825);
  Label2Mass["C1N2_wino"].push_back(850);
  Label2Mass["C1N2_wino"].push_back(875);
  Label2Mass["C1N2_wino"].push_back(900);
  Label2Mass["C1N2_wino"].push_back(925);
  Label2Mass["C1N2_wino"].push_back(950);
  Label2Mass["C1N2_wino"].push_back(975);
  Label2Mass["C1N2_wino"].push_back(1000);
  Label2Mass["C1N2_wino"].push_back(1025);
  Label2Mass["C1N2_wino"].push_back(1050);
  Label2Mass["C1N2_wino"].push_back(1075);
  Label2Mass["C1N2_wino"].push_back(1100);
  Label2Mass["C1N2_wino"].push_back(1125);
  Label2Mass["C1N2_wino"].push_back(1150);
  Label2Mass["C1N2_wino"].push_back(1175);
  Label2Mass["C1N2_wino"].push_back(1200);
  Label2Mass["C1N2_wino"].push_back(1225);
  Label2Mass["C1N2_wino"].push_back(1250);
  Label2Mass["C1N2_wino"].push_back(1275);
  Label2Mass["C1N2_wino"].push_back(1300);
  Label2Mass["C1N2_wino"].push_back(1325);
  Label2Mass["C1N2_wino"].push_back(1350);
  Label2Mass["C1N2_wino"].push_back(1375);
  Label2Mass["C1N2_wino"].push_back(1400);
  Label2Mass["C1N2_wino"].push_back(1425);
  Label2Mass["C1N2_wino"].push_back(1450);
  Label2Mass["C1N2_wino"].push_back(1475);
  Label2Mass["C1N2_wino"].push_back(1500);

  Label2Mass["C1mN2_wino"] = std::vector<double>();
  Label2Mass["C1mN2_wino"].push_back(100);
  Label2Mass["C1mN2_wino"].push_back(125);
  Label2Mass["C1mN2_wino"].push_back(150);
  Label2Mass["C1mN2_wino"].push_back(175);
  Label2Mass["C1mN2_wino"].push_back(200);
  Label2Mass["C1mN2_wino"].push_back(225);
  Label2Mass["C1mN2_wino"].push_back(250);
  Label2Mass["C1mN2_wino"].push_back(275);
  Label2Mass["C1mN2_wino"].push_back(300);
  Label2Mass["C1mN2_wino"].push_back(325);
  Label2Mass["C1mN2_wino"].push_back(350);
  Label2Mass["C1mN2_wino"].push_back(375);
  Label2Mass["C1mN2_wino"].push_back(400);
  Label2Mass["C1mN2_wino"].push_back(425);
  Label2Mass["C1mN2_wino"].push_back(450);
  Label2Mass["C1mN2_wino"].push_back(475);
  Label2Mass["C1mN2_wino"].push_back(500);
  Label2Mass["C1mN2_wino"].push_back(525);
  Label2Mass["C1mN2_wino"].push_back(550);
  Label2Mass["C1mN2_wino"].push_back(575);
  Label2Mass["C1mN2_wino"].push_back(600);
  Label2Mass["C1mN2_wino"].push_back(625);
  Label2Mass["C1mN2_wino"].push_back(650);
  Label2Mass["C1mN2_wino"].push_back(675);
  Label2Mass["C1mN2_wino"].push_back(700);
  Label2Mass["C1mN2_wino"].push_back(725);
  Label2Mass["C1mN2_wino"].push_back(750);
  Label2Mass["C1mN2_wino"].push_back(775);
  Label2Mass["C1mN2_wino"].push_back(800);
  Label2Mass["C1mN2_wino"].push_back(825);
  Label2Mass["C1mN2_wino"].push_back(850);
  Label2Mass["C1mN2_wino"].push_back(875);
  Label2Mass["C1mN2_wino"].push_back(900);
  Label2Mass["C1mN2_wino"].push_back(925);
  Label2Mass["C1mN2_wino"].push_back(950);
  Label2Mass["C1mN2_wino"].push_back(975);
  Label2Mass["C1mN2_wino"].push_back(1000);
  Label2Mass["C1mN2_wino"].push_back(1025);
  Label2Mass["C1mN2_wino"].push_back(1050);
  Label2Mass["C1mN2_wino"].push_back(1075);
  Label2Mass["C1mN2_wino"].push_back(1100);
  Label2Mass["C1mN2_wino"].push_back(1125);
  Label2Mass["C1mN2_wino"].push_back(1150);
  Label2Mass["C1mN2_wino"].push_back(1175);
  Label2Mass["C1mN2_wino"].push_back(1200);
  Label2Mass["C1mN2_wino"].push_back(1225);
  Label2Mass["C1mN2_wino"].push_back(1250);
  Label2Mass["C1mN2_wino"].push_back(1275);
  Label2Mass["C1mN2_wino"].push_back(1300);
  Label2Mass["C1mN2_wino"].push_back(1325);
  Label2Mass["C1mN2_wino"].push_back(1350);
  Label2Mass["C1mN2_wino"].push_back(1375);
  Label2Mass["C1mN2_wino"].push_back(1400);
  Label2Mass["C1mN2_wino"].push_back(1425);
  Label2Mass["C1mN2_wino"].push_back(1450);
  Label2Mass["C1mN2_wino"].push_back(1475);
  Label2Mass["C1mN2_wino"].push_back(1500);

  Label2Mass["C1pN2_wino"] = std::vector<double>();
  Label2Mass["C1pN2_wino"].push_back(100);
  Label2Mass["C1pN2_wino"].push_back(125);
  Label2Mass["C1pN2_wino"].push_back(150);
  Label2Mass["C1pN2_wino"].push_back(175);
  Label2Mass["C1pN2_wino"].push_back(200);
  Label2Mass["C1pN2_wino"].push_back(225);
  Label2Mass["C1pN2_wino"].push_back(250);
  Label2Mass["C1pN2_wino"].push_back(275);
  Label2Mass["C1pN2_wino"].push_back(300);
  Label2Mass["C1pN2_wino"].push_back(325);
  Label2Mass["C1pN2_wino"].push_back(350);
  Label2Mass["C1pN2_wino"].push_back(375);
  Label2Mass["C1pN2_wino"].push_back(400);
  Label2Mass["C1pN2_wino"].push_back(425);
  Label2Mass["C1pN2_wino"].push_back(450);
  Label2Mass["C1pN2_wino"].push_back(475);
  Label2Mass["C1pN2_wino"].push_back(500);
  Label2Mass["C1pN2_wino"].push_back(525);
  Label2Mass["C1pN2_wino"].push_back(550);
  Label2Mass["C1pN2_wino"].push_back(575);
  Label2Mass["C1pN2_wino"].push_back(600);
  Label2Mass["C1pN2_wino"].push_back(625);
  Label2Mass["C1pN2_wino"].push_back(650);
  Label2Mass["C1pN2_wino"].push_back(675);
  Label2Mass["C1pN2_wino"].push_back(700);
  Label2Mass["C1pN2_wino"].push_back(725);
  Label2Mass["C1pN2_wino"].push_back(750);
  Label2Mass["C1pN2_wino"].push_back(775);
  Label2Mass["C1pN2_wino"].push_back(800);
  Label2Mass["C1pN2_wino"].push_back(825);
  Label2Mass["C1pN2_wino"].push_back(850);
  Label2Mass["C1pN2_wino"].push_back(875);
  Label2Mass["C1pN2_wino"].push_back(900);
  Label2Mass["C1pN2_wino"].push_back(925);
  Label2Mass["C1pN2_wino"].push_back(950);
  Label2Mass["C1pN2_wino"].push_back(975);
  Label2Mass["C1pN2_wino"].push_back(1000);
  Label2Mass["C1pN2_wino"].push_back(1025);
  Label2Mass["C1pN2_wino"].push_back(1050);
  Label2Mass["C1pN2_wino"].push_back(1075);
  Label2Mass["C1pN2_wino"].push_back(1100);
  Label2Mass["C1pN2_wino"].push_back(1125);
  Label2Mass["C1pN2_wino"].push_back(1150);
  Label2Mass["C1pN2_wino"].push_back(1175);
  Label2Mass["C1pN2_wino"].push_back(1200);
  Label2Mass["C1pN2_wino"].push_back(1225);
  Label2Mass["C1pN2_wino"].push_back(1250);
  Label2Mass["C1pN2_wino"].push_back(1275);
  Label2Mass["C1pN2_wino"].push_back(1300);
  Label2Mass["C1pN2_wino"].push_back(1325);
  Label2Mass["C1pN2_wino"].push_back(1350);
  Label2Mass["C1pN2_wino"].push_back(1375);
  Label2Mass["C1pN2_wino"].push_back(1400);
  Label2Mass["C1pN2_wino"].push_back(1425);
  Label2Mass["C1pN2_wino"].push_back(1450);
  Label2Mass["C1pN2_wino"].push_back(1475);
  Label2Mass["C1pN2_wino"].push_back(1500);

  Label2Mass["CN_hino"] = std::vector<double>();
  Label2Mass["CN_hino"].push_back(100);
  Label2Mass["CN_hino"].push_back(150);
  Label2Mass["CN_hino"].push_back(200);
  Label2Mass["CN_hino"].push_back(250);
  Label2Mass["CN_hino"].push_back(300);
  Label2Mass["CN_hino"].push_back(350);
  Label2Mass["CN_hino"].push_back(400);
  Label2Mass["CN_hino"].push_back(450);
  Label2Mass["CN_hino"].push_back(500);
  Label2Mass["CN_hino"].push_back(550);
  Label2Mass["CN_hino"].push_back(600);
  Label2Mass["CN_hino"].push_back(650);
  Label2Mass["CN_hino"].push_back(700);
  Label2Mass["CN_hino"].push_back(750);
  Label2Mass["CN_hino"].push_back(800);
  Label2Mass["CN_hino"].push_back(850);
  Label2Mass["CN_hino"].push_back(900);
  Label2Mass["CN_hino"].push_back(950);
  Label2Mass["CN_hino"].push_back(1000);
  Label2Mass["CN_hino"].push_back(1050);
  Label2Mass["CN_hino"].push_back(1100);
  Label2Mass["CN_hino"].push_back(1150);
  Label2Mass["CN_hino"].push_back(1200);
  Label2Mass["CN_hino"].push_back(1250);
  Label2Mass["CN_hino"].push_back(1300);
  Label2Mass["CN_hino"].push_back(1350);
  Label2Mass["CN_hino"].push_back(1400);
  Label2Mass["CN_hino"].push_back(1450);

  Label2Mass["N1N2_hino"] = std::vector<double>();
  Label2Mass["N1N2_hino"].push_back(100);
  Label2Mass["N1N2_hino"].push_back(150);
  Label2Mass["N1N2_hino"].push_back(200);
  Label2Mass["N1N2_hino"].push_back(250);
  Label2Mass["N1N2_hino"].push_back(300);
  Label2Mass["N1N2_hino"].push_back(350);
  Label2Mass["N1N2_hino"].push_back(400);
  Label2Mass["N1N2_hino"].push_back(450);
  Label2Mass["N1N2_hino"].push_back(500);
  Label2Mass["N1N2_hino"].push_back(550);
  Label2Mass["N1N2_hino"].push_back(600);
  Label2Mass["N1N2_hino"].push_back(650);
  Label2Mass["N1N2_hino"].push_back(700);
  Label2Mass["N1N2_hino"].push_back(750);
  Label2Mass["N1N2_hino"].push_back(800);
  Label2Mass["N1N2_hino"].push_back(850);
  Label2Mass["N1N2_hino"].push_back(900);
  Label2Mass["N1N2_hino"].push_back(950);
  Label2Mass["N1N2_hino"].push_back(1000);
  Label2Mass["N1N2_hino"].push_back(1050);
  Label2Mass["N1N2_hino"].push_back(1100);
  Label2Mass["N1N2_hino"].push_back(1150);
  Label2Mass["N1N2_hino"].push_back(1200);
  Label2Mass["N1N2_hino"].push_back(1250);
  Label2Mass["N1N2_hino"].push_back(1300);
  Label2Mass["N1N2_hino"].push_back(1350);
  Label2Mass["N1N2_hino"].push_back(1400);
  Label2Mass["N1N2_hino"].push_back(1450);

  Label2Mass["SlepSlep_left"] = std::vector<double>();
  Label2Mass["SlepSlep_left"].push_back(50);
  Label2Mass["SlepSlep_left"].push_back(80);
  Label2Mass["SlepSlep_left"].push_back(100);
  Label2Mass["SlepSlep_left"].push_back(120);
  Label2Mass["SlepSlep_left"].push_back(125);
  Label2Mass["SlepSlep_left"].push_back(140);
  Label2Mass["SlepSlep_left"].push_back(150);
  Label2Mass["SlepSlep_left"].push_back(160);
  Label2Mass["SlepSlep_left"].push_back(175);
  Label2Mass["SlepSlep_left"].push_back(180);
  Label2Mass["SlepSlep_left"].push_back(200);
  Label2Mass["SlepSlep_left"].push_back(220);
  Label2Mass["SlepSlep_left"].push_back(225);
  Label2Mass["SlepSlep_left"].push_back(240);
  Label2Mass["SlepSlep_left"].push_back(250);
  Label2Mass["SlepSlep_left"].push_back(260);
  Label2Mass["SlepSlep_left"].push_back(275);
  Label2Mass["SlepSlep_left"].push_back(280);
  Label2Mass["SlepSlep_left"].push_back(300);
  Label2Mass["SlepSlep_left"].push_back(320);
  Label2Mass["SlepSlep_left"].push_back(340);
  Label2Mass["SlepSlep_left"].push_back(360);
  Label2Mass["SlepSlep_left"].push_back(380);
  Label2Mass["SlepSlep_left"].push_back(400);
  Label2Mass["SlepSlep_left"].push_back(440);
  Label2Mass["SlepSlep_left"].push_back(500);
  Label2Mass["SlepSlep_left"].push_back(600);
  Label2Mass["SlepSlep_left"].push_back(700);
  Label2Mass["SlepSlep_left"].push_back(800);
  Label2Mass["SlepSlep_left"].push_back(900);
  Label2Mass["SlepSlep_left"].push_back(1000);

  Label2Mass["SlepSlep_right"] = std::vector<double>();
  Label2Mass["SlepSlep_right"].push_back(50);
  Label2Mass["SlepSlep_right"].push_back(80);
  Label2Mass["SlepSlep_right"].push_back(100);
  Label2Mass["SlepSlep_right"].push_back(120);
  Label2Mass["SlepSlep_right"].push_back(125);
  Label2Mass["SlepSlep_right"].push_back(140);
  Label2Mass["SlepSlep_right"].push_back(150);
  Label2Mass["SlepSlep_right"].push_back(160);
  Label2Mass["SlepSlep_right"].push_back(175);
  Label2Mass["SlepSlep_right"].push_back(180);
  Label2Mass["SlepSlep_right"].push_back(200);
  Label2Mass["SlepSlep_right"].push_back(220);
  Label2Mass["SlepSlep_right"].push_back(225);
  Label2Mass["SlepSlep_right"].push_back(240);
  Label2Mass["SlepSlep_right"].push_back(250);
  Label2Mass["SlepSlep_right"].push_back(260);
  Label2Mass["SlepSlep_right"].push_back(275);
  Label2Mass["SlepSlep_right"].push_back(280);
  Label2Mass["SlepSlep_right"].push_back(300);
  Label2Mass["SlepSlep_right"].push_back(320);
  Label2Mass["SlepSlep_right"].push_back(340);
  Label2Mass["SlepSlep_right"].push_back(360);
  Label2Mass["SlepSlep_right"].push_back(380);
  Label2Mass["SlepSlep_right"].push_back(400);
  Label2Mass["SlepSlep_right"].push_back(440);
  Label2Mass["SlepSlep_right"].push_back(500);
  Label2Mass["SlepSlep_right"].push_back(600);
  Label2Mass["SlepSlep_right"].push_back(700);
  Label2Mass["SlepSlep_right"].push_back(800);
  Label2Mass["SlepSlep_right"].push_back(900);
  Label2Mass["SlepSlep_right"].push_back(1000);

  Label2Mass["StopStop"].push_back(100.);
  Label2Mass["StopStop"].push_back(105.);
  Label2Mass["StopStop"].push_back(110.); 
  Label2Mass["StopStop"].push_back(115.); 
  Label2Mass["StopStop"].push_back(120.); 
  Label2Mass["StopStop"].push_back(125.); 
  Label2Mass["StopStop"].push_back(130.);
  Label2Mass["StopStop"].push_back(135.); 
  Label2Mass["StopStop"].push_back(140.); 
  Label2Mass["StopStop"].push_back(145.); 
  Label2Mass["StopStop"].push_back(150.); 
  Label2Mass["StopStop"].push_back(155.); 
  Label2Mass["StopStop"].push_back(160.); 
  Label2Mass["StopStop"].push_back(165.); 
  Label2Mass["StopStop"].push_back(170.); 
  Label2Mass["StopStop"].push_back(175.);
  Label2Mass["StopStop"].push_back(180.);
  Label2Mass["StopStop"].push_back(185.); 
  Label2Mass["StopStop"].push_back(190.);
  Label2Mass["StopStop"].push_back(195.);
  Label2Mass["StopStop"].push_back(200.); 
  Label2Mass["StopStop"].push_back(205.); 
  Label2Mass["StopStop"].push_back(210.); 
  Label2Mass["StopStop"].push_back(215.); 
  Label2Mass["StopStop"].push_back(220.); 
  Label2Mass["StopStop"].push_back(225.); 
  Label2Mass["StopStop"].push_back(230.); 
  Label2Mass["StopStop"].push_back(235.); 
  Label2Mass["StopStop"].push_back(240.);
  Label2Mass["StopStop"].push_back(245.);
  Label2Mass["StopStop"].push_back(250.); 
  Label2Mass["StopStop"].push_back(255.); 
  Label2Mass["StopStop"].push_back(260.); 
  Label2Mass["StopStop"].push_back(265.); 
  Label2Mass["StopStop"].push_back(270.); 
  Label2Mass["StopStop"].push_back(275.); 
  Label2Mass["StopStop"].push_back(280.);
  Label2Mass["StopStop"].push_back(285.); 
  Label2Mass["StopStop"].push_back(290.); 
  Label2Mass["StopStop"].push_back(295.); 
  Label2Mass["StopStop"].push_back(300.); 
  Label2Mass["StopStop"].push_back(305.); 
  Label2Mass["StopStop"].push_back(310.); 
  Label2Mass["StopStop"].push_back(315.); 
  Label2Mass["StopStop"].push_back(320.); 
  Label2Mass["StopStop"].push_back(325.); 
  Label2Mass["StopStop"].push_back(330.); 
  Label2Mass["StopStop"].push_back(335.);
  Label2Mass["StopStop"].push_back(340.);
  Label2Mass["StopStop"].push_back(345.); 
  Label2Mass["StopStop"].push_back(350.); 
  Label2Mass["StopStop"].push_back(355.); 
  Label2Mass["StopStop"].push_back(360.); 
  Label2Mass["StopStop"].push_back(365.); 
  Label2Mass["StopStop"].push_back(370.);
  Label2Mass["StopStop"].push_back(375.);
  Label2Mass["StopStop"].push_back(380.); 
  Label2Mass["StopStop"].push_back(385.);
  Label2Mass["StopStop"].push_back(390.);
  Label2Mass["StopStop"].push_back(395.); 
  Label2Mass["StopStop"].push_back(400.);
  Label2Mass["StopStop"].push_back(405.); 
  Label2Mass["StopStop"].push_back(410.); 
  Label2Mass["StopStop"].push_back(415.); 
  Label2Mass["StopStop"].push_back(420.);
  Label2Mass["StopStop"].push_back(425.);
  Label2Mass["StopStop"].push_back(430.); 
  Label2Mass["StopStop"].push_back(435.); 
  Label2Mass["StopStop"].push_back(440.);
  Label2Mass["StopStop"].push_back(445.); 
  Label2Mass["StopStop"].push_back(450.); 
  Label2Mass["StopStop"].push_back(455.); 
  Label2Mass["StopStop"].push_back(460.); 
  Label2Mass["StopStop"].push_back(465.);
  Label2Mass["StopStop"].push_back(470.); 
  Label2Mass["StopStop"].push_back(475.);
  Label2Mass["StopStop"].push_back(480.);
  Label2Mass["StopStop"].push_back(485.);
  Label2Mass["StopStop"].push_back(490.);
  Label2Mass["StopStop"].push_back(495.);
  Label2Mass["StopStop"].push_back(500.); 
  Label2Mass["StopStop"].push_back(505.);
  Label2Mass["StopStop"].push_back(510.);
  Label2Mass["StopStop"].push_back(515.);
  Label2Mass["StopStop"].push_back(520.); 
  Label2Mass["StopStop"].push_back(525.);
  Label2Mass["StopStop"].push_back(530.); 
  Label2Mass["StopStop"].push_back(535.); 
  Label2Mass["StopStop"].push_back(540.);
  Label2Mass["StopStop"].push_back(545.);
  Label2Mass["StopStop"].push_back(550.); 
  Label2Mass["StopStop"].push_back(555.);
  Label2Mass["StopStop"].push_back(560.); 
  Label2Mass["StopStop"].push_back(565.); 
  Label2Mass["StopStop"].push_back(570.);
  Label2Mass["StopStop"].push_back(575.); 
  Label2Mass["StopStop"].push_back(580.); 
  Label2Mass["StopStop"].push_back(585.);
  Label2Mass["StopStop"].push_back(590.); 
  Label2Mass["StopStop"].push_back(595.); 
  Label2Mass["StopStop"].push_back(600.);
  Label2Mass["StopStop"].push_back(605.); 
  Label2Mass["StopStop"].push_back(610.); 
  Label2Mass["StopStop"].push_back(615.); 
  Label2Mass["StopStop"].push_back(620.); 
  Label2Mass["StopStop"].push_back(625.); 
  Label2Mass["StopStop"].push_back(630.);
  Label2Mass["StopStop"].push_back(635.);
  Label2Mass["StopStop"].push_back(640.);
  Label2Mass["StopStop"].push_back(645.); 
  Label2Mass["StopStop"].push_back(650.); 
  Label2Mass["StopStop"].push_back(655.);
  Label2Mass["StopStop"].push_back(660.); 
  Label2Mass["StopStop"].push_back(665.); 
  Label2Mass["StopStop"].push_back(670.);
  Label2Mass["StopStop"].push_back(675.); 
  Label2Mass["StopStop"].push_back(680.); 
  Label2Mass["StopStop"].push_back(685.);
  Label2Mass["StopStop"].push_back(690.); 
  Label2Mass["StopStop"].push_back(695.); 
  Label2Mass["StopStop"].push_back(700.); 
  Label2Mass["StopStop"].push_back(705.);
  Label2Mass["StopStop"].push_back(710.);
  Label2Mass["StopStop"].push_back(715.); 
  Label2Mass["StopStop"].push_back(720.); 
  Label2Mass["StopStop"].push_back(725.);
  Label2Mass["StopStop"].push_back(730.); 
  Label2Mass["StopStop"].push_back(735.); 
  Label2Mass["StopStop"].push_back(740.); 
  Label2Mass["StopStop"].push_back(745.); 
  Label2Mass["StopStop"].push_back(750.); 
  Label2Mass["StopStop"].push_back(755.); 
  Label2Mass["StopStop"].push_back(760.); 
  Label2Mass["StopStop"].push_back(765.); 
  Label2Mass["StopStop"].push_back(770.);
  Label2Mass["StopStop"].push_back(775.);
  Label2Mass["StopStop"].push_back(780.); 
  Label2Mass["StopStop"].push_back(785.); 
  Label2Mass["StopStop"].push_back(790.); 
  Label2Mass["StopStop"].push_back(795.); 
  Label2Mass["StopStop"].push_back(800.); 
  Label2Mass["StopStop"].push_back(805.);
  Label2Mass["StopStop"].push_back(810.); 
  Label2Mass["StopStop"].push_back(815.);
  Label2Mass["StopStop"].push_back(820.);
  Label2Mass["StopStop"].push_back(825.);
  Label2Mass["StopStop"].push_back(830.); 
  Label2Mass["StopStop"].push_back(835.); 
  Label2Mass["StopStop"].push_back(840.);
  Label2Mass["StopStop"].push_back(845.); 
  Label2Mass["StopStop"].push_back(850.);
  Label2Mass["StopStop"].push_back(855.); 
  Label2Mass["StopStop"].push_back(860.);
  Label2Mass["StopStop"].push_back(865.); 
  Label2Mass["StopStop"].push_back(870.); 
  Label2Mass["StopStop"].push_back(875.); 
  Label2Mass["StopStop"].push_back(880.);
  Label2Mass["StopStop"].push_back(885.);
  Label2Mass["StopStop"].push_back(890.);
  Label2Mass["StopStop"].push_back(895.); 
  Label2Mass["StopStop"].push_back(900.); 
  Label2Mass["StopStop"].push_back(905.); 
  Label2Mass["StopStop"].push_back(910.);
  Label2Mass["StopStop"].push_back(915.);
  Label2Mass["StopStop"].push_back(920.);
  Label2Mass["StopStop"].push_back(925.);
  Label2Mass["StopStop"].push_back(930.);
  Label2Mass["StopStop"].push_back(935.);
  Label2Mass["StopStop"].push_back(940.);
  Label2Mass["StopStop"].push_back(945.);
  Label2Mass["StopStop"].push_back(950.);
  Label2Mass["StopStop"].push_back(955.);
  Label2Mass["StopStop"].push_back(960.);
  Label2Mass["StopStop"].push_back(965.);
  Label2Mass["StopStop"].push_back(970.);
  Label2Mass["StopStop"].push_back(975.);
  Label2Mass["StopStop"].push_back(980.);
  Label2Mass["StopStop"].push_back(985.);
  Label2Mass["StopStop"].push_back(990.);
  Label2Mass["StopStop"].push_back(995.);
  Label2Mass["StopStop"].push_back(1000.);
  Label2Mass["StopStop"].push_back(1005.);
  Label2Mass["StopStop"].push_back(1010.);
  Label2Mass["StopStop"].push_back(1015.);
  Label2Mass["StopStop"].push_back(1020.);
  Label2Mass["StopStop"].push_back(1025.);
  Label2Mass["StopStop"].push_back(1030.);
  Label2Mass["StopStop"].push_back(1035.);
  Label2Mass["StopStop"].push_back(1040.);
  Label2Mass["StopStop"].push_back(1045.);
  Label2Mass["StopStop"].push_back(1050.);
  Label2Mass["StopStop"].push_back(1055.);
  Label2Mass["StopStop"].push_back(1060.);
  Label2Mass["StopStop"].push_back(1065.);
  Label2Mass["StopStop"].push_back(1070.);
  Label2Mass["StopStop"].push_back(1075.);
  Label2Mass["StopStop"].push_back(1080.);
  Label2Mass["StopStop"].push_back(1085.);
  Label2Mass["StopStop"].push_back(1090.);
  Label2Mass["StopStop"].push_back(1095.);
  Label2Mass["StopStop"].push_back(1100.);
  Label2Mass["StopStop"].push_back(1105.);
  Label2Mass["StopStop"].push_back(1110.);
  Label2Mass["StopStop"].push_back(1115.);
  Label2Mass["StopStop"].push_back(1120.);
  Label2Mass["StopStop"].push_back(1125.);
  Label2Mass["StopStop"].push_back(1130.);
  Label2Mass["StopStop"].push_back(1135.);
  Label2Mass["StopStop"].push_back(1140.);
  Label2Mass["StopStop"].push_back(1145.);
  Label2Mass["StopStop"].push_back(1150.);
  Label2Mass["StopStop"].push_back(1155.);
  Label2Mass["StopStop"].push_back(1160.);
  Label2Mass["StopStop"].push_back(1165.);
  Label2Mass["StopStop"].push_back(1170.);
  Label2Mass["StopStop"].push_back(1175.);
  Label2Mass["StopStop"].push_back(1180.);
  Label2Mass["StopStop"].push_back(1185.);
  Label2Mass["StopStop"].push_back(1190.);
  Label2Mass["StopStop"].push_back(1195.);
  Label2Mass["StopStop"].push_back(1200.);
  Label2Mass["StopStop"].push_back(1205.);
  Label2Mass["StopStop"].push_back(1210.);
  Label2Mass["StopStop"].push_back(1215.);
  Label2Mass["StopStop"].push_back(1220.);
  Label2Mass["StopStop"].push_back(1225.);
  Label2Mass["StopStop"].push_back(1230.);
  Label2Mass["StopStop"].push_back(1235.);
  Label2Mass["StopStop"].push_back(1240.);
  Label2Mass["StopStop"].push_back(1245.);
  Label2Mass["StopStop"].push_back(1250.);
  Label2Mass["StopStop"].push_back(1255.);
  Label2Mass["StopStop"].push_back(1260.);
  Label2Mass["StopStop"].push_back(1265.);
  Label2Mass["StopStop"].push_back(1270.);
  Label2Mass["StopStop"].push_back(1275.);
  Label2Mass["StopStop"].push_back(1280.);
  Label2Mass["StopStop"].push_back(1285.);
  Label2Mass["StopStop"].push_back(1290.);
  Label2Mass["StopStop"].push_back(1295.);
  Label2Mass["StopStop"].push_back(1300.);
  Label2Mass["StopStop"].push_back(1305.);
  Label2Mass["StopStop"].push_back(1310.);
  Label2Mass["StopStop"].push_back(1315.);
  Label2Mass["StopStop"].push_back(1320.);
  Label2Mass["StopStop"].push_back(1325.);
  Label2Mass["StopStop"].push_back(1330.);
  Label2Mass["StopStop"].push_back(1335.);
  Label2Mass["StopStop"].push_back(1340.);
  Label2Mass["StopStop"].push_back(1345.);
  Label2Mass["StopStop"].push_back(1350.);
  Label2Mass["StopStop"].push_back(1355.);
  Label2Mass["StopStop"].push_back(1360.);
  Label2Mass["StopStop"].push_back(1365.);
  Label2Mass["StopStop"].push_back(1370.);
  Label2Mass["StopStop"].push_back(1375.);
  Label2Mass["StopStop"].push_back(1380.);
  Label2Mass["StopStop"].push_back(1385.);
  Label2Mass["StopStop"].push_back(1390.);
  Label2Mass["StopStop"].push_back(1395.);
  Label2Mass["StopStop"].push_back(1400.);
  Label2Mass["StopStop"].push_back(1405.);
  Label2Mass["StopStop"].push_back(1410.);
  Label2Mass["StopStop"].push_back(1415.);
  Label2Mass["StopStop"].push_back(1420.);
  Label2Mass["StopStop"].push_back(1425.);
  Label2Mass["StopStop"].push_back(1430.);
  Label2Mass["StopStop"].push_back(1435.);
  Label2Mass["StopStop"].push_back(1440.);
  Label2Mass["StopStop"].push_back(1445.);
  Label2Mass["StopStop"].push_back(1450.);
  Label2Mass["StopStop"].push_back(1455.);
  Label2Mass["StopStop"].push_back(1460.);
  Label2Mass["StopStop"].push_back(1465.);
  Label2Mass["StopStop"].push_back(1470.);
  Label2Mass["StopStop"].push_back(1475.);
  Label2Mass["StopStop"].push_back(1480.);
  Label2Mass["StopStop"].push_back(1485.);
  Label2Mass["StopStop"].push_back(1490.);
  Label2Mass["StopStop"].push_back(1495.);
  Label2Mass["StopStop"].push_back(1500.);
  Label2Mass["StopStop"].push_back(1505.);
  Label2Mass["StopStop"].push_back(1510.);
  Label2Mass["StopStop"].push_back(1515.);
  Label2Mass["StopStop"].push_back(1520.);
  Label2Mass["StopStop"].push_back(1525.);
  Label2Mass["StopStop"].push_back(1530.);
  Label2Mass["StopStop"].push_back(1535.);
  Label2Mass["StopStop"].push_back(1540.);
  Label2Mass["StopStop"].push_back(1545.);
  Label2Mass["StopStop"].push_back(1550.);
  Label2Mass["StopStop"].push_back(1555.);
  Label2Mass["StopStop"].push_back(1560.);
  Label2Mass["StopStop"].push_back(1565.);
  Label2Mass["StopStop"].push_back(1570.);
  Label2Mass["StopStop"].push_back(1575.);
  Label2Mass["StopStop"].push_back(1580.);
  Label2Mass["StopStop"].push_back(1585.);
  Label2Mass["StopStop"].push_back(1590.);
  Label2Mass["StopStop"].push_back(1595.);
  Label2Mass["StopStop"].push_back(1600.);
  Label2Mass["StopStop"].push_back(1605.);
  Label2Mass["StopStop"].push_back(1610.);
  Label2Mass["StopStop"].push_back(1615.);
  Label2Mass["StopStop"].push_back(1620.);
  Label2Mass["StopStop"].push_back(1625.);
  Label2Mass["StopStop"].push_back(1630.);
  Label2Mass["StopStop"].push_back(1635.);
  Label2Mass["StopStop"].push_back(1640.);
  Label2Mass["StopStop"].push_back(1645.);
  Label2Mass["StopStop"].push_back(1650.);
  Label2Mass["StopStop"].push_back(1655.);
  Label2Mass["StopStop"].push_back(1660.);
  Label2Mass["StopStop"].push_back(1665.);
  Label2Mass["StopStop"].push_back(1670.);
  Label2Mass["StopStop"].push_back(1675.);
  Label2Mass["StopStop"].push_back(1680.);
  Label2Mass["StopStop"].push_back(1685.);
  Label2Mass["StopStop"].push_back(1690.);
  Label2Mass["StopStop"].push_back(1695.);
  Label2Mass["StopStop"].push_back(1700.);
  Label2Mass["StopStop"].push_back(1705.);
  Label2Mass["StopStop"].push_back(1710.);
  Label2Mass["StopStop"].push_back(1715.);
  Label2Mass["StopStop"].push_back(1720.);
  Label2Mass["StopStop"].push_back(1725.);
  Label2Mass["StopStop"].push_back(1730.);
  Label2Mass["StopStop"].push_back(1735.);
  Label2Mass["StopStop"].push_back(1740.);
  Label2Mass["StopStop"].push_back(1745.);
  Label2Mass["StopStop"].push_back(1750.);
  Label2Mass["StopStop"].push_back(1755.);
  Label2Mass["StopStop"].push_back(1760.);
  Label2Mass["StopStop"].push_back(1765.);
  Label2Mass["StopStop"].push_back(1770.);
  Label2Mass["StopStop"].push_back(1775.);
  Label2Mass["StopStop"].push_back(1780.);
  Label2Mass["StopStop"].push_back(1785.);
  Label2Mass["StopStop"].push_back(1790.);
  Label2Mass["StopStop"].push_back(1795.);
  Label2Mass["StopStop"].push_back(1800.);
  Label2Mass["StopStop"].push_back(1805.);
  Label2Mass["StopStop"].push_back(1810.);
  Label2Mass["StopStop"].push_back(1815.);
  Label2Mass["StopStop"].push_back(1820.);
  Label2Mass["StopStop"].push_back(1825.);
  Label2Mass["StopStop"].push_back(1830.);
  Label2Mass["StopStop"].push_back(1835.);
  Label2Mass["StopStop"].push_back(1840.);
  Label2Mass["StopStop"].push_back(1845.);
  Label2Mass["StopStop"].push_back(1850.);
  Label2Mass["StopStop"].push_back(1855.);
  Label2Mass["StopStop"].push_back(1860.);
  Label2Mass["StopStop"].push_back(1865.);
  Label2Mass["StopStop"].push_back(1870.);
  Label2Mass["StopStop"].push_back(1875.);
  Label2Mass["StopStop"].push_back(1880.);
  Label2Mass["StopStop"].push_back(1885.);
  Label2Mass["StopStop"].push_back(1890.);
  Label2Mass["StopStop"].push_back(1895.);
  Label2Mass["StopStop"].push_back(1900.);
  Label2Mass["StopStop"].push_back(1905.);
  Label2Mass["StopStop"].push_back(1910.);
  Label2Mass["StopStop"].push_back(1915.);
  Label2Mass["StopStop"].push_back(1920.);
  Label2Mass["StopStop"].push_back(1925.);
  Label2Mass["StopStop"].push_back(1930.);
  Label2Mass["StopStop"].push_back(1935.);
  Label2Mass["StopStop"].push_back(1940.);
  Label2Mass["StopStop"].push_back(1945.);
  Label2Mass["StopStop"].push_back(1950.);
  Label2Mass["StopStop"].push_back(1955.);
  Label2Mass["StopStop"].push_back(1960.);
  Label2Mass["StopStop"].push_back(1965.);
  Label2Mass["StopStop"].push_back(1970.);
  Label2Mass["StopStop"].push_back(1975.);
  Label2Mass["StopStop"].push_back(1980.);
  Label2Mass["StopStop"].push_back(1985.);
  Label2Mass["StopStop"].push_back(1990.);
  Label2Mass["StopStop"].push_back(1995.);
  Label2Mass["StopStop"].push_back(2000.);

  Label2Mass["GluinoGluino"].push_back(500.);
  Label2Mass["GluinoGluino"].push_back(505.);
  Label2Mass["GluinoGluino"].push_back(510.);
  Label2Mass["GluinoGluino"].push_back(515.);
  Label2Mass["GluinoGluino"].push_back(520.);
  Label2Mass["GluinoGluino"].push_back(525.);
  Label2Mass["GluinoGluino"].push_back(530.);
  Label2Mass["GluinoGluino"].push_back(535.);
  Label2Mass["GluinoGluino"].push_back(540.);
  Label2Mass["GluinoGluino"].push_back(545.);
  Label2Mass["GluinoGluino"].push_back(550.);
  Label2Mass["GluinoGluino"].push_back(555.);
  Label2Mass["GluinoGluino"].push_back(560.);
  Label2Mass["GluinoGluino"].push_back(565.);
  Label2Mass["GluinoGluino"].push_back(570.);
  Label2Mass["GluinoGluino"].push_back(575.);
  Label2Mass["GluinoGluino"].push_back(580.);
  Label2Mass["GluinoGluino"].push_back(585.);
  Label2Mass["GluinoGluino"].push_back(590.);
  Label2Mass["GluinoGluino"].push_back(595.);
  Label2Mass["GluinoGluino"].push_back(600.);
  Label2Mass["GluinoGluino"].push_back(605.);
  Label2Mass["GluinoGluino"].push_back(610.);
  Label2Mass["GluinoGluino"].push_back(615.);
  Label2Mass["GluinoGluino"].push_back(620.);
  Label2Mass["GluinoGluino"].push_back(625.);
  Label2Mass["GluinoGluino"].push_back(630.);
  Label2Mass["GluinoGluino"].push_back(635.);
  Label2Mass["GluinoGluino"].push_back(640.);
  Label2Mass["GluinoGluino"].push_back(645.);
  Label2Mass["GluinoGluino"].push_back(650.);
  Label2Mass["GluinoGluino"].push_back(655.);
  Label2Mass["GluinoGluino"].push_back(660.);
  Label2Mass["GluinoGluino"].push_back(665.);
  Label2Mass["GluinoGluino"].push_back(670.);
  Label2Mass["GluinoGluino"].push_back(675.);
  Label2Mass["GluinoGluino"].push_back(680.);
  Label2Mass["GluinoGluino"].push_back(685.);
  Label2Mass["GluinoGluino"].push_back(690.);
  Label2Mass["GluinoGluino"].push_back(695.);
  Label2Mass["GluinoGluino"].push_back(700.);
  Label2Mass["GluinoGluino"].push_back(705.);
  Label2Mass["GluinoGluino"].push_back(710.);
  Label2Mass["GluinoGluino"].push_back(715.);
  Label2Mass["GluinoGluino"].push_back(720.);
  Label2Mass["GluinoGluino"].push_back(725.);
  Label2Mass["GluinoGluino"].push_back(730.);
  Label2Mass["GluinoGluino"].push_back(735.);
  Label2Mass["GluinoGluino"].push_back(740.);
  Label2Mass["GluinoGluino"].push_back(745.);
  Label2Mass["GluinoGluino"].push_back(750.);
  Label2Mass["GluinoGluino"].push_back(755.);
  Label2Mass["GluinoGluino"].push_back(760.);
  Label2Mass["GluinoGluino"].push_back(765.);
  Label2Mass["GluinoGluino"].push_back(770.);
  Label2Mass["GluinoGluino"].push_back(775.);
  Label2Mass["GluinoGluino"].push_back(780.);
  Label2Mass["GluinoGluino"].push_back(785.);
  Label2Mass["GluinoGluino"].push_back(790.);
  Label2Mass["GluinoGluino"].push_back(795.);
  Label2Mass["GluinoGluino"].push_back(800.);
  Label2Mass["GluinoGluino"].push_back(805.);
  Label2Mass["GluinoGluino"].push_back(810.);
  Label2Mass["GluinoGluino"].push_back(815.);
  Label2Mass["GluinoGluino"].push_back(820.);
  Label2Mass["GluinoGluino"].push_back(825.);
  Label2Mass["GluinoGluino"].push_back(830.);
  Label2Mass["GluinoGluino"].push_back(835.);
  Label2Mass["GluinoGluino"].push_back(840.);
  Label2Mass["GluinoGluino"].push_back(845.);
  Label2Mass["GluinoGluino"].push_back(850.);
  Label2Mass["GluinoGluino"].push_back(855.);
  Label2Mass["GluinoGluino"].push_back(860.);
  Label2Mass["GluinoGluino"].push_back(865.);
  Label2Mass["GluinoGluino"].push_back(870.);
  Label2Mass["GluinoGluino"].push_back(875.);
  Label2Mass["GluinoGluino"].push_back(880.);
  Label2Mass["GluinoGluino"].push_back(885.);
  Label2Mass["GluinoGluino"].push_back(890.);
  Label2Mass["GluinoGluino"].push_back(895.);
  Label2Mass["GluinoGluino"].push_back(900.);
  Label2Mass["GluinoGluino"].push_back(905.);
  Label2Mass["GluinoGluino"].push_back(910.);
  Label2Mass["GluinoGluino"].push_back(915.);
  Label2Mass["GluinoGluino"].push_back(920.);
  Label2Mass["GluinoGluino"].push_back(925.);
  Label2Mass["GluinoGluino"].push_back(930.);
  Label2Mass["GluinoGluino"].push_back(935.);
  Label2Mass["GluinoGluino"].push_back(940.);
  Label2Mass["GluinoGluino"].push_back(945.);
  Label2Mass["GluinoGluino"].push_back(950.);
  Label2Mass["GluinoGluino"].push_back(955.);
  Label2Mass["GluinoGluino"].push_back(960.);
  Label2Mass["GluinoGluino"].push_back(965.);
  Label2Mass["GluinoGluino"].push_back(970.);
  Label2Mass["GluinoGluino"].push_back(975.);
  Label2Mass["GluinoGluino"].push_back(980.);
  Label2Mass["GluinoGluino"].push_back(985.);
  Label2Mass["GluinoGluino"].push_back(990.);
  Label2Mass["GluinoGluino"].push_back(995.);
  Label2Mass["GluinoGluino"].push_back(1000.);
  Label2Mass["GluinoGluino"].push_back(1005.);
  Label2Mass["GluinoGluino"].push_back(1010.);
  Label2Mass["GluinoGluino"].push_back(1015.);
  Label2Mass["GluinoGluino"].push_back(1020.);
  Label2Mass["GluinoGluino"].push_back(1025.);
  Label2Mass["GluinoGluino"].push_back(1030.);
  Label2Mass["GluinoGluino"].push_back(1035.);
  Label2Mass["GluinoGluino"].push_back(1040.);
  Label2Mass["GluinoGluino"].push_back(1045.);
  Label2Mass["GluinoGluino"].push_back(1050.);
  Label2Mass["GluinoGluino"].push_back(1055.);
  Label2Mass["GluinoGluino"].push_back(1060.);
  Label2Mass["GluinoGluino"].push_back(1065.);
  Label2Mass["GluinoGluino"].push_back(1070.);
  Label2Mass["GluinoGluino"].push_back(1075.);
  Label2Mass["GluinoGluino"].push_back(1080.);
  Label2Mass["GluinoGluino"].push_back(1085.);
  Label2Mass["GluinoGluino"].push_back(1090.);
  Label2Mass["GluinoGluino"].push_back(1095.);
  Label2Mass["GluinoGluino"].push_back(1100.);
  Label2Mass["GluinoGluino"].push_back(1105.);
  Label2Mass["GluinoGluino"].push_back(1110.);
  Label2Mass["GluinoGluino"].push_back(1115.);
  Label2Mass["GluinoGluino"].push_back(1120.);
  Label2Mass["GluinoGluino"].push_back(1125.);
  Label2Mass["GluinoGluino"].push_back(1130.);
  Label2Mass["GluinoGluino"].push_back(1135.);
  Label2Mass["GluinoGluino"].push_back(1140.);
  Label2Mass["GluinoGluino"].push_back(1145.);
  Label2Mass["GluinoGluino"].push_back(1150.);
  Label2Mass["GluinoGluino"].push_back(1155.);
  Label2Mass["GluinoGluino"].push_back(1160.);
  Label2Mass["GluinoGluino"].push_back(1165.);
  Label2Mass["GluinoGluino"].push_back(1170.);
  Label2Mass["GluinoGluino"].push_back(1175.);
  Label2Mass["GluinoGluino"].push_back(1180.);
  Label2Mass["GluinoGluino"].push_back(1185.);
  Label2Mass["GluinoGluino"].push_back(1190.);
  Label2Mass["GluinoGluino"].push_back(1195.);
  Label2Mass["GluinoGluino"].push_back(1200.);
  Label2Mass["GluinoGluino"].push_back(1205.);
  Label2Mass["GluinoGluino"].push_back(1210.);
  Label2Mass["GluinoGluino"].push_back(1215.);
  Label2Mass["GluinoGluino"].push_back(1220.);
  Label2Mass["GluinoGluino"].push_back(1225.); // restored missing mass entry (fixes 355-point shift)
  Label2Mass["GluinoGluino"].push_back(1230.);
  Label2Mass["GluinoGluino"].push_back(1235.);
  Label2Mass["GluinoGluino"].push_back(1240.);
  Label2Mass["GluinoGluino"].push_back(1245.);
  Label2Mass["GluinoGluino"].push_back(1250.);
  Label2Mass["GluinoGluino"].push_back(1255.);
  Label2Mass["GluinoGluino"].push_back(1260.);
  Label2Mass["GluinoGluino"].push_back(1265.);
  Label2Mass["GluinoGluino"].push_back(1270.);
  Label2Mass["GluinoGluino"].push_back(1275.);
  Label2Mass["GluinoGluino"].push_back(1280.);
  Label2Mass["GluinoGluino"].push_back(1285.);
  Label2Mass["GluinoGluino"].push_back(1290.);
  Label2Mass["GluinoGluino"].push_back(1295.);
  Label2Mass["GluinoGluino"].push_back(1300.);
  Label2Mass["GluinoGluino"].push_back(1305.);
  Label2Mass["GluinoGluino"].push_back(1310.);
  Label2Mass["GluinoGluino"].push_back(1315.);
  Label2Mass["GluinoGluino"].push_back(1320.);
  Label2Mass["GluinoGluino"].push_back(1325.);
  Label2Mass["GluinoGluino"].push_back(1330.);
  Label2Mass["GluinoGluino"].push_back(1335.);
  Label2Mass["GluinoGluino"].push_back(1340.);
  Label2Mass["GluinoGluino"].push_back(1345.);
  Label2Mass["GluinoGluino"].push_back(1350.);
  Label2Mass["GluinoGluino"].push_back(1355.);
  Label2Mass["GluinoGluino"].push_back(1360.);
  Label2Mass["GluinoGluino"].push_back(1365.);
  Label2Mass["GluinoGluino"].push_back(1370.);
  Label2Mass["GluinoGluino"].push_back(1375.);
  Label2Mass["GluinoGluino"].push_back(1380.);
  Label2Mass["GluinoGluino"].push_back(1385.);
  Label2Mass["GluinoGluino"].push_back(1390.);
  Label2Mass["GluinoGluino"].push_back(1395.);
  Label2Mass["GluinoGluino"].push_back(1400.);
  Label2Mass["GluinoGluino"].push_back(1405.);
  Label2Mass["GluinoGluino"].push_back(1410.);
  Label2Mass["GluinoGluino"].push_back(1415.);
  Label2Mass["GluinoGluino"].push_back(1420.);
  Label2Mass["GluinoGluino"].push_back(1425.);
  Label2Mass["GluinoGluino"].push_back(1430.);
  Label2Mass["GluinoGluino"].push_back(1435.);
  Label2Mass["GluinoGluino"].push_back(1440.);
  Label2Mass["GluinoGluino"].push_back(1445.);
  Label2Mass["GluinoGluino"].push_back(1450.);
  Label2Mass["GluinoGluino"].push_back(1455.);
  Label2Mass["GluinoGluino"].push_back(1460.);
  Label2Mass["GluinoGluino"].push_back(1465.);
  Label2Mass["GluinoGluino"].push_back(1470.);
  Label2Mass["GluinoGluino"].push_back(1475.);
  Label2Mass["GluinoGluino"].push_back(1480.);
  Label2Mass["GluinoGluino"].push_back(1485.);
  Label2Mass["GluinoGluino"].push_back(1490.);
  Label2Mass["GluinoGluino"].push_back(1495.);
  Label2Mass["GluinoGluino"].push_back(1500.);
  Label2Mass["GluinoGluino"].push_back(1505.);
  Label2Mass["GluinoGluino"].push_back(1510.);
  Label2Mass["GluinoGluino"].push_back(1515.);
  Label2Mass["GluinoGluino"].push_back(1520.);
  Label2Mass["GluinoGluino"].push_back(1525.);
  Label2Mass["GluinoGluino"].push_back(1530.);
  Label2Mass["GluinoGluino"].push_back(1535.);
  Label2Mass["GluinoGluino"].push_back(1540.);
  Label2Mass["GluinoGluino"].push_back(1545.);
  Label2Mass["GluinoGluino"].push_back(1550.);
  Label2Mass["GluinoGluino"].push_back(1555.);
  Label2Mass["GluinoGluino"].push_back(1560.);
  Label2Mass["GluinoGluino"].push_back(1565.);
  Label2Mass["GluinoGluino"].push_back(1570.);
  Label2Mass["GluinoGluino"].push_back(1575.);
  Label2Mass["GluinoGluino"].push_back(1580.);
  Label2Mass["GluinoGluino"].push_back(1585.);
  Label2Mass["GluinoGluino"].push_back(1590.);
  Label2Mass["GluinoGluino"].push_back(1595.);
  Label2Mass["GluinoGluino"].push_back(1600.);
  Label2Mass["GluinoGluino"].push_back(1605.);
  Label2Mass["GluinoGluino"].push_back(1610.);
  Label2Mass["GluinoGluino"].push_back(1615.);
  Label2Mass["GluinoGluino"].push_back(1620.);
  Label2Mass["GluinoGluino"].push_back(1625.);
  Label2Mass["GluinoGluino"].push_back(1630.);
  Label2Mass["GluinoGluino"].push_back(1635.);
  Label2Mass["GluinoGluino"].push_back(1640.);
  Label2Mass["GluinoGluino"].push_back(1645.);
  Label2Mass["GluinoGluino"].push_back(1650.);
  Label2Mass["GluinoGluino"].push_back(1655.);
  Label2Mass["GluinoGluino"].push_back(1660.);
  Label2Mass["GluinoGluino"].push_back(1665.);
  Label2Mass["GluinoGluino"].push_back(1670.);
  Label2Mass["GluinoGluino"].push_back(1675.);
  Label2Mass["GluinoGluino"].push_back(1680.);
  Label2Mass["GluinoGluino"].push_back(1685.);
  Label2Mass["GluinoGluino"].push_back(1690.);
  Label2Mass["GluinoGluino"].push_back(1695.);
  Label2Mass["GluinoGluino"].push_back(1700.);
  Label2Mass["GluinoGluino"].push_back(1705.);
  Label2Mass["GluinoGluino"].push_back(1710.);
  Label2Mass["GluinoGluino"].push_back(1715.);
  Label2Mass["GluinoGluino"].push_back(1720.);
  Label2Mass["GluinoGluino"].push_back(1725.);
  Label2Mass["GluinoGluino"].push_back(1730.);
  Label2Mass["GluinoGluino"].push_back(1735.);
  Label2Mass["GluinoGluino"].push_back(1740.);
  Label2Mass["GluinoGluino"].push_back(1745.);
  Label2Mass["GluinoGluino"].push_back(1750.);
  Label2Mass["GluinoGluino"].push_back(1755.);
  Label2Mass["GluinoGluino"].push_back(1760.);
  Label2Mass["GluinoGluino"].push_back(1765.);
  Label2Mass["GluinoGluino"].push_back(1770.);
  Label2Mass["GluinoGluino"].push_back(1775.);
  Label2Mass["GluinoGluino"].push_back(1780.);
  Label2Mass["GluinoGluino"].push_back(1785.);
  Label2Mass["GluinoGluino"].push_back(1790.);
  Label2Mass["GluinoGluino"].push_back(1795.);
  Label2Mass["GluinoGluino"].push_back(1800.);
  Label2Mass["GluinoGluino"].push_back(1805);
  Label2Mass["GluinoGluino"].push_back(1810.);
  Label2Mass["GluinoGluino"].push_back(1815.);
  Label2Mass["GluinoGluino"].push_back(1820.);
  Label2Mass["GluinoGluino"].push_back(1825.);
  Label2Mass["GluinoGluino"].push_back(1830.);
  Label2Mass["GluinoGluino"].push_back(1835.);
  Label2Mass["GluinoGluino"].push_back(1840.);
  Label2Mass["GluinoGluino"].push_back(1845.);
  Label2Mass["GluinoGluino"].push_back(1850.);
  Label2Mass["GluinoGluino"].push_back(1855);
  Label2Mass["GluinoGluino"].push_back(1860.);
  Label2Mass["GluinoGluino"].push_back(1865.);
  Label2Mass["GluinoGluino"].push_back(1870.);
  Label2Mass["GluinoGluino"].push_back(1875);
  Label2Mass["GluinoGluino"].push_back(1880.);
  Label2Mass["GluinoGluino"].push_back(1885.);
  Label2Mass["GluinoGluino"].push_back(1890.);
  Label2Mass["GluinoGluino"].push_back(1895);
  Label2Mass["GluinoGluino"].push_back(1900.);
  Label2Mass["GluinoGluino"].push_back(1905.);
  Label2Mass["GluinoGluino"].push_back(1910);
  Label2Mass["GluinoGluino"].push_back(1915.);
  Label2Mass["GluinoGluino"].push_back(1920.);
  Label2Mass["GluinoGluino"].push_back(1925.);
  Label2Mass["GluinoGluino"].push_back(1930.);
  Label2Mass["GluinoGluino"].push_back(1935.);
  Label2Mass["GluinoGluino"].push_back(1940.);
  Label2Mass["GluinoGluino"].push_back(1945.);
  Label2Mass["GluinoGluino"].push_back(1950.);
  Label2Mass["GluinoGluino"].push_back(1955.);
  Label2Mass["GluinoGluino"].push_back(1960.);
  Label2Mass["GluinoGluino"].push_back(1965.);
  Label2Mass["GluinoGluino"].push_back(1970. );
  Label2Mass["GluinoGluino"].push_back(1975);
  Label2Mass["GluinoGluino"].push_back(1980.);
  Label2Mass["GluinoGluino"].push_back(1985.);
  Label2Mass["GluinoGluino"].push_back(1990.);
  Label2Mass["GluinoGluino"].push_back(1995.);
  Label2Mass["GluinoGluino"].push_back(2000.);
  Label2Mass["GluinoGluino"].push_back(2005.);
  Label2Mass["GluinoGluino"].push_back(2010.);
  Label2Mass["GluinoGluino"].push_back(2015.);
  Label2Mass["GluinoGluino"].push_back(2020.);
  Label2Mass["GluinoGluino"].push_back(2025.);
  Label2Mass["GluinoGluino"].push_back(2030.);
  Label2Mass["GluinoGluino"].push_back(2035.);
  Label2Mass["GluinoGluino"].push_back(2040.);
  Label2Mass["GluinoGluino"].push_back(2045.);
  Label2Mass["GluinoGluino"].push_back(2050.);
  Label2Mass["GluinoGluino"].push_back(2055.);
  Label2Mass["GluinoGluino"].push_back(2060.);
  Label2Mass["GluinoGluino"].push_back(2065.);
  Label2Mass["GluinoGluino"].push_back(2070. );
  Label2Mass["GluinoGluino"].push_back(2075.);
  Label2Mass["GluinoGluino"].push_back(2080. );
  Label2Mass["GluinoGluino"].push_back(2085);
  Label2Mass["GluinoGluino"].push_back(2090.);
  Label2Mass["GluinoGluino"].push_back(2095);
  Label2Mass["GluinoGluino"].push_back(2100);
  Label2Mass["GluinoGluino"].push_back(2105.);
  Label2Mass["GluinoGluino"].push_back(2110);
  Label2Mass["GluinoGluino"].push_back(2115.);
  Label2Mass["GluinoGluino"].push_back(2120. );
  Label2Mass["GluinoGluino"].push_back(2125.);
  Label2Mass["GluinoGluino"].push_back(2130.);
  Label2Mass["GluinoGluino"].push_back(2135.);
  Label2Mass["GluinoGluino"].push_back(2140.);
  Label2Mass["GluinoGluino"].push_back(2145.);
  Label2Mass["GluinoGluino"].push_back(2150.);
  Label2Mass["GluinoGluino"].push_back(2155.);
  Label2Mass["GluinoGluino"].push_back(2160.);
  Label2Mass["GluinoGluino"].push_back(2165.);
  Label2Mass["GluinoGluino"].push_back(2170.);
  Label2Mass["GluinoGluino"].push_back(2175.);
  Label2Mass["GluinoGluino"].push_back(2180.);
  Label2Mass["GluinoGluino"].push_back(2185.);
  Label2Mass["GluinoGluino"].push_back(2190. );
  Label2Mass["GluinoGluino"].push_back(2195.);
  Label2Mass["GluinoGluino"].push_back(2200.);
  Label2Mass["GluinoGluino"].push_back(2205.);
  Label2Mass["GluinoGluino"].push_back(2210.);
  Label2Mass["GluinoGluino"].push_back(2215.);
  Label2Mass["GluinoGluino"].push_back(2220. );
  Label2Mass["GluinoGluino"].push_back(2225.);
  Label2Mass["GluinoGluino"].push_back(2230.);
  Label2Mass["GluinoGluino"].push_back(2235.);
  Label2Mass["GluinoGluino"].push_back(2240.);
  Label2Mass["GluinoGluino"].push_back(2245.);
  Label2Mass["GluinoGluino"].push_back(2250.);
  Label2Mass["GluinoGluino"].push_back(2255. );
  Label2Mass["GluinoGluino"].push_back(2260.);
  Label2Mass["GluinoGluino"].push_back(2265.);
  Label2Mass["GluinoGluino"].push_back(2270);
  Label2Mass["GluinoGluino"].push_back(2275.);
  Label2Mass["GluinoGluino"].push_back(2280);
  Label2Mass["GluinoGluino"].push_back(2285);
  Label2Mass["GluinoGluino"].push_back(2290.);
  Label2Mass["GluinoGluino"].push_back(2295.);
  Label2Mass["GluinoGluino"].push_back(2300.);
  Label2Mass["GluinoGluino"].push_back(2305.);
  Label2Mass["GluinoGluino"].push_back(2310);
  Label2Mass["GluinoGluino"].push_back(2315);
  Label2Mass["GluinoGluino"].push_back(2320.);
  Label2Mass["GluinoGluino"].push_back(2325.);
  Label2Mass["GluinoGluino"].push_back(2330);
  Label2Mass["GluinoGluino"].push_back(2335.);
  Label2Mass["GluinoGluino"].push_back(2340.);
  Label2Mass["GluinoGluino"].push_back(2345.);
  Label2Mass["GluinoGluino"].push_back(2350.);
  Label2Mass["GluinoGluino"].push_back(2355.);
  Label2Mass["GluinoGluino"].push_back(2360.);
  Label2Mass["GluinoGluino"].push_back(2365.);
  Label2Mass["GluinoGluino"].push_back(2370.);
  Label2Mass["GluinoGluino"].push_back(2375.);
  Label2Mass["GluinoGluino"].push_back(2380.);
  Label2Mass["GluinoGluino"].push_back(2385.);
  Label2Mass["GluinoGluino"].push_back(2390);
  Label2Mass["GluinoGluino"].push_back(2395. );
  Label2Mass["GluinoGluino"].push_back(2400);
  Label2Mass["GluinoGluino"].push_back(2405);
  Label2Mass["GluinoGluino"].push_back(2410.);
  Label2Mass["GluinoGluino"].push_back(2415.);
  Label2Mass["GluinoGluino"].push_back(2420. );
  Label2Mass["GluinoGluino"].push_back(2425.);
  Label2Mass["GluinoGluino"].push_back(2430.);
  Label2Mass["GluinoGluino"].push_back(2435. );
  Label2Mass["GluinoGluino"].push_back(2440.);
  Label2Mass["GluinoGluino"].push_back(2445);
  Label2Mass["GluinoGluino"].push_back(2450.);
  Label2Mass["GluinoGluino"].push_back(2455);
  Label2Mass["GluinoGluino"].push_back(2460.);
  Label2Mass["GluinoGluino"].push_back(2465.);
  Label2Mass["GluinoGluino"].push_back(2470.);
  Label2Mass["GluinoGluino"].push_back(2475.);
  Label2Mass["GluinoGluino"].push_back(2480.);
  Label2Mass["GluinoGluino"].push_back(2485.);
  Label2Mass["GluinoGluino"].push_back(2490.);
  Label2Mass["GluinoGluino"].push_back(2495.);
  Label2Mass["GluinoGluino"].push_back(2500);
  Label2Mass["GluinoGluino"].push_back(2505.);
  Label2Mass["GluinoGluino"].push_back(2510.);
  Label2Mass["GluinoGluino"].push_back(2515.);
  Label2Mass["GluinoGluino"].push_back(2520.);
  Label2Mass["GluinoGluino"].push_back(2525.);
  Label2Mass["GluinoGluino"].push_back(2530.);
  Label2Mass["GluinoGluino"].push_back(2535.);
  Label2Mass["GluinoGluino"].push_back(2540.);
  Label2Mass["GluinoGluino"].push_back(2545.);
  Label2Mass["GluinoGluino"].push_back(2550.);
  Label2Mass["GluinoGluino"].push_back(2555);
  Label2Mass["GluinoGluino"].push_back(2560. );
  Label2Mass["GluinoGluino"].push_back(2565);
  Label2Mass["GluinoGluino"].push_back(2570.);
  Label2Mass["GluinoGluino"].push_back(2575.);
  Label2Mass["GluinoGluino"].push_back(2580. );
  Label2Mass["GluinoGluino"].push_back(2585.);
  Label2Mass["GluinoGluino"].push_back(2590);
  Label2Mass["GluinoGluino"].push_back(2595.);
  Label2Mass["GluinoGluino"].push_back(2600.);
  Label2Mass["GluinoGluino"].push_back(2605.);
  Label2Mass["GluinoGluino"].push_back(2610.);
  Label2Mass["GluinoGluino"].push_back(2615.);
  Label2Mass["GluinoGluino"].push_back(2620.);
  Label2Mass["GluinoGluino"].push_back(2625. );
  Label2Mass["GluinoGluino"].push_back(2630);
  Label2Mass["GluinoGluino"].push_back(2635);
  Label2Mass["GluinoGluino"].push_back(2640. );
  Label2Mass["GluinoGluino"].push_back(2645.);
  Label2Mass["GluinoGluino"].push_back(2650.);
  Label2Mass["GluinoGluino"].push_back(2655.);
  Label2Mass["GluinoGluino"].push_back(2660. );
  Label2Mass["GluinoGluino"].push_back(2665.);
  Label2Mass["GluinoGluino"].push_back(2670.);
  Label2Mass["GluinoGluino"].push_back(2675.);
  Label2Mass["GluinoGluino"].push_back(2680. );
  Label2Mass["GluinoGluino"].push_back(2685. );
  Label2Mass["GluinoGluino"].push_back(2690.);
  Label2Mass["GluinoGluino"].push_back(2695.);
  Label2Mass["GluinoGluino"].push_back(2700.);
  Label2Mass["GluinoGluino"].push_back(2705.);
  Label2Mass["GluinoGluino"].push_back(2710);
  Label2Mass["GluinoGluino"].push_back(2715.);
  Label2Mass["GluinoGluino"].push_back(2720.);
  Label2Mass["GluinoGluino"].push_back(2725.);
  Label2Mass["GluinoGluino"].push_back(2730.);
  Label2Mass["GluinoGluino"].push_back(2735.);
  Label2Mass["GluinoGluino"].push_back(2740.);
  Label2Mass["GluinoGluino"].push_back(2745);
  Label2Mass["GluinoGluino"].push_back(2750);
  Label2Mass["GluinoGluino"].push_back(2755);
  Label2Mass["GluinoGluino"].push_back(2760);
  Label2Mass["GluinoGluino"].push_back(2765);
  Label2Mass["GluinoGluino"].push_back(2770);
  Label2Mass["GluinoGluino"].push_back(2775);
  Label2Mass["GluinoGluino"].push_back(2780.);
  Label2Mass["GluinoGluino"].push_back(2785.);
  Label2Mass["GluinoGluino"].push_back(2790);
  Label2Mass["GluinoGluino"].push_back(2795.);
  Label2Mass["GluinoGluino"].push_back(2800.);
  Label2Mass["GluinoGluino"].push_back(2805.);
  Label2Mass["GluinoGluino"].push_back(2810.);
  Label2Mass["GluinoGluino"].push_back(2815.);
  Label2Mass["GluinoGluino"].push_back(2820.);
  Label2Mass["GluinoGluino"].push_back(2825.);
  Label2Mass["GluinoGluino"].push_back(2830.);
  Label2Mass["GluinoGluino"].push_back(2835.);
  Label2Mass["GluinoGluino"].push_back(2840.);
  Label2Mass["GluinoGluino"].push_back(2845.);
  Label2Mass["GluinoGluino"].push_back(2850.);
  Label2Mass["GluinoGluino"].push_back(2855.);
  Label2Mass["GluinoGluino"].push_back(2860.);
  Label2Mass["GluinoGluino"].push_back(2865);
  Label2Mass["GluinoGluino"].push_back(2870.);
  Label2Mass["GluinoGluino"].push_back(2875.);
  Label2Mass["GluinoGluino"].push_back(2880);
  Label2Mass["GluinoGluino"].push_back(2885.);
  Label2Mass["GluinoGluino"].push_back(2890);
  Label2Mass["GluinoGluino"].push_back(2895);
  Label2Mass["GluinoGluino"].push_back(2900);
  Label2Mass["GluinoGluino"].push_back(2905.);
  Label2Mass["GluinoGluino"].push_back(2910);
  Label2Mass["GluinoGluino"].push_back(2915.);
  Label2Mass["GluinoGluino"].push_back(2920);
  Label2Mass["GluinoGluino"].push_back(2925.);
  Label2Mass["GluinoGluino"].push_back(2930.);
  Label2Mass["GluinoGluino"].push_back(2935.);
  Label2Mass["GluinoGluino"].push_back(2940.);
  Label2Mass["GluinoGluino"].push_back(2945.);
  Label2Mass["GluinoGluino"].push_back(2950.);
  Label2Mass["GluinoGluino"].push_back(2955.);
  Label2Mass["GluinoGluino"].push_back(2960.);
  Label2Mass["GluinoGluino"].push_back(2965.);
  Label2Mass["GluinoGluino"].push_back(2970.);
  Label2Mass["GluinoGluino"].push_back(2975.);
  Label2Mass["GluinoGluino"].push_back(2980.);
  Label2Mass["GluinoGluino"].push_back(2985.);
  Label2Mass["GluinoGluino"].push_back(2990.);
  Label2Mass["GluinoGluino"].push_back(2995. );
  Label2Mass["GluinoGluino"].push_back(3000.);

  Label2Mass["C1C1_hino_Run3"] = std::vector<double>();
  Label2Mass["C1C1_hino_Run3"].push_back(90.0);
  Label2Mass["C1C1_hino_Run3"].push_back(100.0);
  Label2Mass["C1C1_hino_Run3"].push_back(150.0);
  Label2Mass["C1C1_hino_Run3"].push_back(200.0);
  Label2Mass["C1C1_hino_Run3"].push_back(250.0);
  Label2Mass["C1C1_hino_Run3"].push_back(300.0);
  Label2Mass["C1C1_hino_Run3"].push_back(350.0);
  Label2Mass["C1C1_hino_Run3"].push_back(400.0);
  Label2Mass["C1C1_hino_Run3"].push_back(450.0);
  Label2Mass["C1C1_hino_Run3"].push_back(500.0);
  Label2Mass["C1C1_hino_Run3"].push_back(550.0);
  Label2Mass["C1C1_hino_Run3"].push_back(600.0);
  Label2Mass["C1C1_hino_Run3"].push_back(650.0);
  Label2Mass["C1C1_hino_Run3"].push_back(700.0);
  Label2Mass["C1C1_hino_Run3"].push_back(750.0);
  Label2Mass["C1C1_hino_Run3"].push_back(800.0);
  Label2Mass["C1C1_hino_Run3"].push_back(850.0);
  Label2Mass["C1C1_hino_Run3"].push_back(900.0);
  Label2Mass["C1C1_hino_Run3"].push_back(950.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1000.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1050.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1100.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1150.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1200.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1250.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1300.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1350.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1400.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1450.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1500.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1550.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1600.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1650.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1700.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1750.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1800.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1850.0);
  Label2Mass["C1C1_hino_Run3"].push_back(1900.0);

  Label2Mass["C1C1_wino_Run3"] = std::vector<double>();
  Label2Mass["C1C1_wino_Run3"].push_back(90.0);
  Label2Mass["C1C1_wino_Run3"].push_back(100.0);
  Label2Mass["C1C1_wino_Run3"].push_back(150.0);
  Label2Mass["C1C1_wino_Run3"].push_back(200.0);
  Label2Mass["C1C1_wino_Run3"].push_back(250.0);
  Label2Mass["C1C1_wino_Run3"].push_back(300.0);
  Label2Mass["C1C1_wino_Run3"].push_back(350.0);
  Label2Mass["C1C1_wino_Run3"].push_back(400.0);
  Label2Mass["C1C1_wino_Run3"].push_back(450.0);
  Label2Mass["C1C1_wino_Run3"].push_back(500.0);
  Label2Mass["C1C1_wino_Run3"].push_back(550.0);
  Label2Mass["C1C1_wino_Run3"].push_back(600.0);
  Label2Mass["C1C1_wino_Run3"].push_back(650.0);
  Label2Mass["C1C1_wino_Run3"].push_back(700.0);
  Label2Mass["C1C1_wino_Run3"].push_back(750.0);
  Label2Mass["C1C1_wino_Run3"].push_back(800.0);
  Label2Mass["C1C1_wino_Run3"].push_back(850.0);
  Label2Mass["C1C1_wino_Run3"].push_back(900.0);
  Label2Mass["C1C1_wino_Run3"].push_back(950.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1000.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1050.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1100.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1150.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1200.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1250.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1300.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1350.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1400.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1450.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1500.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1550.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1600.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1650.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1700.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1750.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1800.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1850.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1900.0);
  Label2Mass["C1C1_wino_Run3"].push_back(1950.0);
  Label2Mass["C1C1_wino_Run3"].push_back(2000.0);

  Label2Mass["C1N2_wino_Run3"] = std::vector<double>();
  Label2Mass["C1N2_wino_Run3"].push_back(90);
  Label2Mass["C1N2_wino_Run3"].push_back(100);
  Label2Mass["C1N2_wino_Run3"].push_back(150);
  Label2Mass["C1N2_wino_Run3"].push_back(200);
  Label2Mass["C1N2_wino_Run3"].push_back(250);
  Label2Mass["C1N2_wino_Run3"].push_back(300);
  Label2Mass["C1N2_wino_Run3"].push_back(350);
  Label2Mass["C1N2_wino_Run3"].push_back(400);
  Label2Mass["C1N2_wino_Run3"].push_back(450);
  Label2Mass["C1N2_wino_Run3"].push_back(500);
  Label2Mass["C1N2_wino_Run3"].push_back(550);
  Label2Mass["C1N2_wino_Run3"].push_back(600);
  Label2Mass["C1N2_wino_Run3"].push_back(650);
  Label2Mass["C1N2_wino_Run3"].push_back(700);
  Label2Mass["C1N2_wino_Run3"].push_back(750);
  Label2Mass["C1N2_wino_Run3"].push_back(800);
  Label2Mass["C1N2_wino_Run3"].push_back(850);
  Label2Mass["C1N2_wino_Run3"].push_back(900);
  Label2Mass["C1N2_wino_Run3"].push_back(950);
  Label2Mass["C1N2_wino_Run3"].push_back(1000);
  Label2Mass["C1N2_wino_Run3"].push_back(1050);
  Label2Mass["C1N2_wino_Run3"].push_back(1100);
  Label2Mass["C1N2_wino_Run3"].push_back(1150);
  Label2Mass["C1N2_wino_Run3"].push_back(1200);
  Label2Mass["C1N2_wino_Run3"].push_back(1250);
  Label2Mass["C1N2_wino_Run3"].push_back(1300);
  Label2Mass["C1N2_wino_Run3"].push_back(1350);
  Label2Mass["C1N2_wino_Run3"].push_back(1400);
  Label2Mass["C1N2_wino_Run3"].push_back(1450);
  Label2Mass["C1N2_wino_Run3"].push_back(1500);
  Label2Mass["C1N2_wino_Run3"].push_back(1550);
  Label2Mass["C1N2_wino_Run3"].push_back(1600);
  Label2Mass["C1N2_wino_Run3"].push_back(1650);
  Label2Mass["C1N2_wino_Run3"].push_back(1700);
  Label2Mass["C1N2_wino_Run3"].push_back(1750);
  Label2Mass["C1N2_wino_Run3"].push_back(1800);
  Label2Mass["C1N2_wino_Run3"].push_back(1850);
  Label2Mass["C1N2_wino_Run3"].push_back(1900);
  Label2Mass["C1N2_wino_Run3"].push_back(1950);
  Label2Mass["C1N2_wino_Run3"].push_back(2000);

  // https://twiki.cern.ch/twiki/bin/view/LHCPhysics/SUSYCrossSections13x6TeVslepslep
  // https://twiki.cern.ch/twiki/bin/view/LHCPhysics/SUSYCrossSections13x6TeVsneutrino
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"] = std::vector<double>();
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(50);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(75);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(80);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(100);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(150);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(200);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(250);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(300);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(350);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(400);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(450);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(500);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(550);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(600);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(650);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(700);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(750);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(800);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(850);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(900);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(950);
  Label2Mass["Cascade_SlepSlep_left_minus_Run3"].push_back(1000);

  Label2Mass["Cascade_SlepSlep_left_plus_Run3"] = Label2Mass["Cascade_SlepSlep_left_minus_Run3"];
  Label2Mass["Cascade_SlepSlep_right_plus_Run3"] = Label2Mass["Cascade_SlepSlep_left_minus_Run3"];
  Label2Mass["Cascade_SlepSlep_right_minus_Run3"] = Label2Mass["Cascade_SlepSlep_left_minus_Run3"];
  Label2Mass["SlepSlep_left_Run3"] = Label2Mass["Cascade_SlepSlep_left_minus_Run3"];
  Label2Mass["SlepSlep_right_Run3"] = Label2Mass["Cascade_SlepSlep_left_minus_Run3"];

  Label2Mass["Cascade_SlepSnu_left_plus_Run3"] = std::vector<double>();
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(50.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(60.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(70.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(80.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(90.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(100.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(110.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(120.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(130.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(140.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(150.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(160.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(170.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(180.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(190.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(200.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(210.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(220.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(230.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(240.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(250.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(260.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(270.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(280.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(290.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(300.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(310.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(320.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(330.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(340.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(350.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(360.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(370.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(380.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(390.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(400.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(450.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(500.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(550.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(600.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(650.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(700.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(750.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(800.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(850.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(900.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(950.0);
  Label2Mass["Cascade_SlepSnu_left_plus_Run3"].push_back(1000.0);

  Label2Mass["Cascade_SnuSnu_left_plus_Run3"] = std::vector<double>();
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(50.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(60.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(70.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(80.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(90.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(100.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(110.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(120.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(130.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(140.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(150.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(160.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(170.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(180.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(190.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(200.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(210.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(220.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(230.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(240.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(250.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(260.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(270.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(280.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(290.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(300.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(310.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(320.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(330.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(340.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(350.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(360.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(370.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(380.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(390.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(400.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(450.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(500.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(550.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(600.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(650.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(700.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(750.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(800.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(850.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(900.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(950.0);
  Label2Mass["Cascade_SnuSnu_left_plus_Run3"].push_back(1000.0);

  Label2Mass["Cascade_SlepSnu_left_minus_Run3"] = Label2Mass["Cascade_SlepSnu_left_plus_Run3"];

  Label2Mass["Cascade_SlepSnu_right_plus_Run3"] = Label2Mass["Cascade_SlepSnu_left_plus_Run3"];
  
  Label2Mass["Cascade_SlepSnu_right_minus_Run3"] = Label2Mass["Cascade_SlepSnu_left_plus_Run3"];

  Label2Mass["Cascade_SnuSnu_left_minus_Run3"] = Label2Mass["Cascade_SnuSnu_left_plus_Run3"];

  Label2Mass["Cascade_SnuSnu_right_plus_Run3"] = Label2Mass["Cascade_SnuSnu_left_plus_Run3"];

  Label2Mass["Cascade_SnuSnu_right_minus_Run3"] = Label2Mass["Cascade_SnuSnu_left_plus_Run3"];

  // LHC SUSY Xsec WG 13.6 TeV degenerate Higgsino NNLOapprox+NNLL (pp13600_hino_deg_*_NNLL.json)
  Label2Mass["C1N2_hino_Run3"] = std::vector<double>();
  Label2Mass["C1N2_hino_Run3"].push_back(100.0);
  Label2Mass["C1N2_hino_Run3"].push_back(200.0);
  Label2Mass["C1N2_hino_Run3"].push_back(300.0);
  Label2Mass["C1N2_hino_Run3"].push_back(400.0);
  Label2Mass["C1N2_hino_Run3"].push_back(500.0);
  Label2Mass["C1N2_hino_Run3"].push_back(600.0);
  Label2Mass["C1N2_hino_Run3"].push_back(700.0);
  Label2Mass["C1N2_hino_Run3"].push_back(800.0);
  Label2Mass["C1N2_hino_Run3"].push_back(900.0);
  Label2Mass["C1N2_hino_Run3"].push_back(1000.0);
  Label2Mass["C1N2_hino_Run3"].push_back(1100.0);
  Label2Mass["C1N2_hino_Run3"].push_back(1200.0);
  Label2Mass["C1N2_hino_Run3"].push_back(1300.0);
  Label2Mass["C1N2_hino_Run3"].push_back(1400.0);
  Label2Mass["C1N2_hino_Run3"].push_back(1500.0);
  Label2Mass["N1N2_hino_Run3"] = Label2Mass["C1N2_hino_Run3"];

  return Label2Mass;
}

std::map<std::string,std::vector<double> > XsecTool::InitMap_Xsec_SMS(){
  std::map<std::string,std::vector<double> > Label2Xsec;

  Label2Xsec["C1C1_hino"] = std::vector<double>();
  Label2Xsec["C1C1_hino"].push_back(2883.67);
  Label2Xsec["C1C1_hino"].push_back(1315.04);
  Label2Xsec["C1C1_hino"].push_back(689.592);
  Label2Xsec["C1C1_hino"].push_back(397.021);
  Label2Xsec["C1C1_hino"].push_back(244.321);
  Label2Xsec["C1C1_hino"].push_back(158.09);
  Label2Xsec["C1C1_hino"].push_back(106.302);
  Label2Xsec["C1C1_hino"].push_back(73.7884);
  Label2Xsec["C1C1_hino"].push_back(52.569);
  Label2Xsec["C1C1_hino"].push_back(38.2794);
  Label2Xsec["C1C1_hino"].push_back(28.3799);
  Label2Xsec["C1C1_hino"].push_back(21.3859);
  Label2Xsec["C1C1_hino"].push_back(16.3405);
  Label2Xsec["C1C1_hino"].push_back(12.6435);
  Label2Xsec["C1C1_hino"].push_back(9.88317);
  Label2Xsec["C1C1_hino"].push_back(7.80868);
  Label2Xsec["C1C1_hino"].push_back(6.21625);
  Label2Xsec["C1C1_hino"].push_back(4.98488);
  Label2Xsec["C1C1_hino"].push_back(4.02662);
  Label2Xsec["C1C1_hino"].push_back(3.27691);
  Label2Xsec["C1C1_hino"].push_back(2.68388);
  Label2Xsec["C1C1_hino"].push_back(2.20317);
  Label2Xsec["C1C1_hino"].push_back(1.82122);
  Label2Xsec["C1C1_hino"].push_back(1.51667);
  Label2Xsec["C1C1_hino"].push_back(1.25981);
  Label2Xsec["C1C1_hino"].push_back(1.05324);
  Label2Xsec["C1C1_hino"].push_back(0.890126);
  Label2Xsec["C1C1_hino"].push_back(0.744491);
  Label2Xsec["C1C1_hino"].push_back(0.630966);
  Label2Xsec["C1C1_hino"].push_back(0.535245);
  Label2Xsec["C1C1_hino"].push_back(0.45283);
  Label2Xsec["C1C1_hino"].push_back(0.386926);
  Label2Xsec["C1C1_hino"].push_back(0.328529);
  Label2Xsec["C1C1_hino"].push_back(0.283075);
  Label2Xsec["C1C1_hino"].push_back(0.24241);
  Label2Xsec["C1C1_hino"].push_back(0.206987);
  Label2Xsec["C1C1_hino"].push_back(0.182305);
  Label2Xsec["C1C1_hino"].push_back(0.15685);
  Label2Xsec["C1C1_hino"].push_back(0.136754);
  Label2Xsec["C1C1_hino"].push_back(0.116612);
  Label2Xsec["C1C1_hino"].push_back(0.0964837);
  Label2Xsec["C1C1_hino"].push_back(0.0865278);
  Label2Xsec["C1C1_hino"].push_back(0.0765253);
  Label2Xsec["C1C1_hino"].push_back(0.0661394);
  Label2Xsec["C1C1_hino"].push_back(0.05633);
  Label2Xsec["C1C1_hino"].push_back(0.0507347);
  Label2Xsec["C1C1_hino"].push_back(0.0406719);
  Label2Xsec["C1C1_hino"].push_back(0.0408149);
  Label2Xsec["C1C1_hino"].push_back(0.0304569);
  Label2Xsec["C1C1_hino"].push_back(0.0305873);
  Label2Xsec["C1C1_hino"].push_back(0.0261173);
  Label2Xsec["C1C1_hino"].push_back(0.0204332);
  Label2Xsec["C1C1_hino"].push_back(0.0203259);
  Label2Xsec["C1C1_hino"].push_back(0.0203678);
  Label2Xsec["C1C1_hino"].push_back(0.0160618);
  Label2Xsec["C1C1_hino"].push_back(0.0102831);
  Label2Xsec["C1C1_hino"].push_back(0.0103036);

  Label2Xsec["C1C1_wino"] = std::vector<double>();
  Label2Xsec["C1C1_wino"].push_back(11611.9);
  Label2Xsec["C1C1_wino"].push_back(5090.52);
  Label2Xsec["C1C1_wino"].push_back(2612.31);
  Label2Xsec["C1C1_wino"].push_back(1482.42);
  Label2Xsec["C1C1_wino"].push_back(902.569);
  Label2Xsec["C1C1_wino"].push_back(579.564);
  Label2Xsec["C1C1_wino"].push_back(387.534);
  Label2Xsec["C1C1_wino"].push_back(267.786);
  Label2Xsec["C1C1_wino"].push_back(190.159);
  Label2Xsec["C1C1_wino"].push_back(138.086);
  Label2Xsec["C1C1_wino"].push_back(102.199);
  Label2Xsec["C1C1_wino"].push_back(76.8342);
  Label2Xsec["C1C1_wino"].push_back(58.6311);
  Label2Xsec["C1C1_wino"].push_back(45.2189);
  Label2Xsec["C1C1_wino"].push_back(35.3143);
  Label2Xsec["C1C1_wino"].push_back(27.8342);
  Label2Xsec["C1C1_wino"].push_back(22.1265);
  Label2Xsec["C1C1_wino"].push_back(17.7394);
  Label2Xsec["C1C1_wino"].push_back(14.3134);
  Label2Xsec["C1C1_wino"].push_back(11.6266);
  Label2Xsec["C1C1_wino"].push_back(9.49913);
  Label2Xsec["C1C1_wino"].push_back(7.80081);
  Label2Xsec["C1C1_wino"].push_back(6.43244);
  Label2Xsec["C1C1_wino"].push_back(5.33642);
  Label2Xsec["C1C1_wino"].push_back(4.4387);
  Label2Xsec["C1C1_wino"].push_back(3.70675);
  Label2Xsec["C1C1_wino"].push_back(3.10861);
  Label2Xsec["C1C1_wino"].push_back(2.61656);
  Label2Xsec["C1C1_wino"].push_back(2.21197);
  Label2Xsec["C1C1_wino"].push_back(1.86142);
  Label2Xsec["C1C1_wino"].push_back(1.58356);
  Label2Xsec["C1C1_wino"].push_back(1.34699);
  Label2Xsec["C1C1_wino"].push_back(1.15301);
  Label2Xsec["C1C1_wino"].push_back(0.981406);
  Label2Xsec["C1C1_wino"].push_back(0.842779);
  Label2Xsec["C1C1_wino"].push_back(0.713432);
  Label2Xsec["C1C1_wino"].push_back(0.621866);
  Label2Xsec["C1C1_wino"].push_back(0.535563);
  Label2Xsec["C1C1_wino"].push_back(0.458716);
  Label2Xsec["C1C1_wino"].push_back(0.398794);
  Label2Xsec["C1C1_wino"].push_back(0.342626);
  Label2Xsec["C1C1_wino"].push_back(0.301119);
  Label2Xsec["C1C1_wino"].push_back(0.262408);
  Label2Xsec["C1C1_wino"].push_back(0.224723);
  Label2Xsec["C1C1_wino"].push_back(0.196044);
  Label2Xsec["C1C1_wino"].push_back(0.168114);
  Label2Xsec["C1C1_wino"].push_back(0.148219);
  Label2Xsec["C1C1_wino"].push_back(0.128682);
  Label2Xsec["C1C1_wino"].push_back(0.115645);
  Label2Xsec["C1C1_wino"].push_back(0.0987141);
  Label2Xsec["C1C1_wino"].push_back(0.0881654);
  Label2Xsec["C1C1_wino"].push_back(0.0778987);
  Label2Xsec["C1C1_wino"].push_back(0.0686671);
  Label2Xsec["C1C1_wino"].push_back(0.0591995);
  Label2Xsec["C1C1_wino"].push_back(0.0505255);
  Label2Xsec["C1C1_wino"].push_back(0.0478698);
  Label2Xsec["C1C1_wino"].push_back(0.039623); // pp13_wino_C1C1_NLO+NLL.json

  Label2Xsec["C1N2_hino"] = std::vector<double>();
  Label2Xsec["C1N2_hino"].push_back(5325.95);
  Label2Xsec["C1N2_hino"].push_back(2355.59);
  Label2Xsec["C1N2_hino"].push_back(1215.47);
  Label2Xsec["C1N2_hino"].push_back(693.104);
  Label2Xsec["C1N2_hino"].push_back(424.166);
  Label2Xsec["C1N2_hino"].push_back(273.466);
  Label2Xsec["C1N2_hino"].push_back(183.689);
  Label2Xsec["C1N2_hino"].push_back(127.471);
  Label2Xsec["C1N2_hino"].push_back(90.8167);
  Label2Xsec["C1N2_hino"].push_back(66.1949);
  Label2Xsec["C1N2_hino"].push_back(49.1579);
  Label2Xsec["C1N2_hino"].push_back(37.1052);
  Label2Xsec["C1N2_hino"].push_back(28.423);
  Label2Xsec["C1N2_hino"].push_back(22.0262);
  Label2Xsec["C1N2_hino"].push_back(17.2696);
  Label2Xsec["C1N2_hino"].push_back(13.6457);
  Label2Xsec["C1N2_hino"].push_back(10.8865);
  Label2Xsec["C1N2_hino"].push_back(8.761);
  Label2Xsec["C1N2_hino"].push_back(7.08913);
  Label2Xsec["C1N2_hino"].push_back(5.76587);
  Label2Xsec["C1N2_hino"].push_back(4.73741);
  Label2Xsec["C1N2_hino"].push_back(3.89352);
  Label2Xsec["C1N2_hino"].push_back(3.22106);
  Label2Xsec["C1N2_hino"].push_back(2.68671);
  Label2Xsec["C1N2_hino"].push_back(2.23385);
  Label2Xsec["C1N2_hino"].push_back(1.87634);
  Label2Xsec["C1N2_hino"].push_back(1.58082);
  Label2Xsec["C1N2_hino"].push_back(1.3232);
  Label2Xsec["C1N2_hino"].push_back(1.12392);
  Label2Xsec["C1N2_hino"].push_back(0.94237);
  Label2Xsec["C1N2_hino"].push_back(0.810952);
  Label2Xsec["C1N2_hino"].push_back(0.684339);
  Label2Xsec["C1N2_hino"].push_back(0.58695);
  Label2Xsec["C1N2_hino"].push_back(0.501398);
  Label2Xsec["C1N2_hino"].push_back(0.431228);
  Label2Xsec["C1N2_hino"].push_back(0.371456);
  Label2Xsec["C1N2_hino"].push_back(0.311324);
  Label2Xsec["C1N2_hino"].push_back(0.266049);
  Label2Xsec["C1N2_hino"].push_back(0.236496);
  Label2Xsec["C1N2_hino"].push_back(0.20709);
  Label2Xsec["C1N2_hino"].push_back(0.17535);
  Label2Xsec["C1N2_hino"].push_back(0.155963);
  Label2Xsec["C1N2_hino"].push_back(0.130143);
  Label2Xsec["C1N2_hino"].push_back(0.116732);
  Label2Xsec["C1N2_hino"].push_back(0.0957498);
  Label2Xsec["C1N2_hino"].push_back(0.0859254);
  Label2Xsec["C1N2_hino"].push_back(0.0803461);
  Label2Xsec["C1N2_hino"].push_back(0.0703178);
  Label2Xsec["C1N2_hino"].push_back(0.0502516);
  Label2Xsec["C1N2_hino"].push_back(0.050112);
  Label2Xsec["C1N2_hino"].push_back(0.0311342);
  Label2Xsec["C1N2_hino"].push_back(0.0299707);
  Label2Xsec["C1N2_hino"].push_back(0.020026);
  Label2Xsec["C1N2_hino"].push_back(0.02);
  Label2Xsec["C1N2_hino"].push_back(0.0200264);
  Label2Xsec["C1N2_hino"].push_back(0.0200743);
  Label2Xsec["C1N2_hino"].push_back(0.0100552);

  Label2Xsec["C1N2_wino"] = std::vector<double>();
  Label2Xsec["C1N2_wino"].push_back(22670.1);
  Label2Xsec["C1N2_wino"].push_back(10034.8);
  Label2Xsec["C1N2_wino"].push_back(5180.86);
  Label2Xsec["C1N2_wino"].push_back(2953.28);
  Label2Xsec["C1N2_wino"].push_back(1807.39);
  Label2Xsec["C1N2_wino"].push_back(1165.09);
  Label2Xsec["C1N2_wino"].push_back(782.487);
  Label2Xsec["C1N2_wino"].push_back(543.03);
  Label2Xsec["C1N2_wino"].push_back(386.936);
  Label2Xsec["C1N2_wino"].push_back(281.911);
  Label2Xsec["C1N2_wino"].push_back(209.439);
  Label2Xsec["C1N2_wino"].push_back(158.06);
  Label2Xsec["C1N2_wino"].push_back(121.013);
  Label2Xsec["C1N2_wino"].push_back(93.771);
  Label2Xsec["C1N2_wino"].push_back(73.4361);
  Label2Xsec["C1N2_wino"].push_back(58.0811);
  Label2Xsec["C1N2_wino"].push_back(46.3533);
  Label2Xsec["C1N2_wino"].push_back(37.2636);
  Label2Xsec["C1N2_wino"].push_back(30.1656);
  Label2Xsec["C1N2_wino"].push_back(24.5798);
  Label2Xsec["C1N2_wino"].push_back(20.1372);
  Label2Xsec["C1N2_wino"].push_back(16.5706);
  Label2Xsec["C1N2_wino"].push_back(13.7303);
  Label2Xsec["C1N2_wino"].push_back(11.3975);
  Label2Xsec["C1N2_wino"].push_back(9.51032);
  Label2Xsec["C1N2_wino"].push_back(7.9595);
  Label2Xsec["C1N2_wino"].push_back(6.69356);
  Label2Xsec["C1N2_wino"].push_back(5.63562);
  Label2Xsec["C1N2_wino"].push_back(4.75843);
  Label2Xsec["C1N2_wino"].push_back(4.02646);
  Label2Xsec["C1N2_wino"].push_back(3.42026);
  Label2Xsec["C1N2_wino"].push_back(2.90547);
  Label2Xsec["C1N2_wino"].push_back(2.49667);
  Label2Xsec["C1N2_wino"].push_back(2.12907);
  Label2Xsec["C1N2_wino"].push_back(1.8164);
  Label2Xsec["C1N2_wino"].push_back(1.56893);
  Label2Xsec["C1N2_wino"].push_back(1.34352);
  Label2Xsec["C1N2_wino"].push_back(1.15949);
  Label2Xsec["C1N2_wino"].push_back(0.997903);
  Label2Xsec["C1N2_wino"].push_back(0.86504);
  Label2Xsec["C1N2_wino"].push_back(0.740372);
  Label2Xsec["C1N2_wino"].push_back(0.647288);
  Label2Xsec["C1N2_wino"].push_back(0.555594);
  Label2Xsec["C1N2_wino"].push_back(0.486863);
  Label2Xsec["C1N2_wino"].push_back(0.415851);
  Label2Xsec["C1N2_wino"].push_back(0.362455);
  Label2Xsec["C1N2_wino"].push_back(0.316975);
  Label2Xsec["C1N2_wino"].push_back(0.276522);
  Label2Xsec["C1N2_wino"].push_back(0.240739);
  Label2Xsec["C1N2_wino"].push_back(0.20999);
  Label2Xsec["C1N2_wino"].push_back(0.185601);
  Label2Xsec["C1N2_wino"].push_back(0.161343);
  Label2Xsec["C1N2_wino"].push_back(0.131074);
  Label2Xsec["C1N2_wino"].push_back(0.121045);
  Label2Xsec["C1N2_wino"].push_back(0.110889);
  Label2Xsec["C1N2_wino"].push_back(0.0906868);
  Label2Xsec["C1N2_wino"].push_back(0.079559); // pp13_winopm_C1N2_NLO+NLL.json

  Label2Xsec["C1mN2_wino"] = std::vector<double>();
  Label2Xsec["C1mN2_wino"].push_back(8766.08);
  Label2Xsec["C1mN2_wino"].push_back(3782.8);
  Label2Xsec["C1mN2_wino"].push_back(1907.04);
  Label2Xsec["C1mN2_wino"].push_back(1063.01);
  Label2Xsec["C1mN2_wino"].push_back(637.14);
  Label2Xsec["C1mN2_wino"].push_back(402.717);
  Label2Xsec["C1mN2_wino"].push_back(265.255);
  Label2Xsec["C1mN2_wino"].push_back(180.802);
  Label2Xsec["C1mN2_wino"].push_back(126.627);
  Label2Xsec["C1mN2_wino"].push_back(90.6096);
  Label2Xsec["C1mN2_wino"].push_back(66.3319);
  Label2Xsec["C1mN2_wino"].push_back(49.2359);
  Label2Xsec["C1mN2_wino"].push_back(37.12);
  Label2Xsec["C1mN2_wino"].push_back(28.3325);
  Label2Xsec["C1mN2_wino"].push_back(21.8561);
  Label2Xsec["C1mN2_wino"].push_back(17.0676);
  Label2Xsec["C1mN2_wino"].push_back(13.4441);
  Label2Xsec["C1mN2_wino"].push_back(10.6671);
  Label2Xsec["C1mN2_wino"].push_back(8.52674);
  Label2Xsec["C1mN2_wino"].push_back(6.86761);
  Label2Xsec["C1mN2_wino"].push_back(5.56289);
  Label2Xsec["C1mN2_wino"].push_back(4.52654);
  Label2Xsec["C1mN2_wino"].push_back(3.71232);
  Label2Xsec["C1mN2_wino"].push_back(3.05164);
  Label2Xsec["C1mN2_wino"].push_back(2.5208);
  Label2Xsec["C1mN2_wino"].push_back(2.09484);
  Label2Xsec["C1mN2_wino"].push_back(1.73984);
  Label2Xsec["C1mN2_wino"].push_back(1.45562);
  Label2Xsec["C1mN2_wino"].push_back(1.2175);
  Label2Xsec["C1mN2_wino"].push_back(1.02139);
  Label2Xsec["C1mN2_wino"].push_back(0.862477);
  Label2Xsec["C1mN2_wino"].push_back(0.727098);
  Label2Xsec["C1mN2_wino"].push_back(0.623379);
  Label2Xsec["C1mN2_wino"].push_back(0.529463);
  Label2Xsec["C1mN2_wino"].push_back(0.450722);
  Label2Xsec["C1mN2_wino"].push_back(0.385788);
  Label2Xsec["C1mN2_wino"].push_back(0.329002);
  Label2Xsec["C1mN2_wino"].push_back(0.280284);
  Label2Xsec["C1mN2_wino"].push_back(0.240707);
  Label2Xsec["C1mN2_wino"].push_back(0.213287);
  Label2Xsec["C1mN2_wino"].push_back(0.180922);
  Label2Xsec["C1mN2_wino"].push_back(0.155356);
  Label2Xsec["C1mN2_wino"].push_back(0.135615);
  Label2Xsec["C1mN2_wino"].push_back(0.115356);
  Label2Xsec["C1mN2_wino"].push_back(0.100687);
  Label2Xsec["C1mN2_wino"].push_back(0.0862252);
  Label2Xsec["C1mN2_wino"].push_back(0.0762914);
  Label2Xsec["C1mN2_wino"].push_back(0.0662261);
  Label2Xsec["C1mN2_wino"].push_back(0.0605883);
  Label2Xsec["C1mN2_wino"].push_back(0.0504674);
  Label2Xsec["C1mN2_wino"].push_back(0.0464939);
  Label2Xsec["C1mN2_wino"].push_back(0.0406594);
  Label2Xsec["C1mN2_wino"].push_back(0.0303342);
  Label2Xsec["C1mN2_wino"].push_back(0.030426);
  Label2Xsec["C1mN2_wino"].push_back(0.0303359);
  Label2Xsec["C1mN2_wino"].push_back(0.0202839);
  Label2Xsec["C1mN2_wino"].push_back(0.020047); // pp13_winom_C1N2_NLO+NLL.json

  Label2Xsec["C1pN2_wino"] = std::vector<double>();
  Label2Xsec["C1pN2_wino"].push_back(13895.1);
  Label2Xsec["C1pN2_wino"].push_back(6252.21);
  Label2Xsec["C1pN2_wino"].push_back(3273.84);
  Label2Xsec["C1pN2_wino"].push_back(1890.26);
  Label2Xsec["C1pN2_wino"].push_back(1170.26);
  Label2Xsec["C1pN2_wino"].push_back(762.405);
  Label2Xsec["C1pN2_wino"].push_back(517.259);
  Label2Xsec["C1pN2_wino"].push_back(362.248);
  Label2Xsec["C1pN2_wino"].push_back(260.319);
  Label2Xsec["C1pN2_wino"].push_back(191.314);
  Label2Xsec["C1pN2_wino"].push_back(143.126);
  Label2Xsec["C1pN2_wino"].push_back(108.84);
  Label2Xsec["C1pN2_wino"].push_back(83.9069);
  Label2Xsec["C1pN2_wino"].push_back(65.4553);
  Label2Xsec["C1pN2_wino"].push_back(51.5901);
  Label2Xsec["C1pN2_wino"].push_back(41.0233);
  Label2Xsec["C1pN2_wino"].push_back(32.9135);
  Label2Xsec["C1pN2_wino"].push_back(26.6028);
  Label2Xsec["C1pN2_wino"].push_back(21.644);
  Label2Xsec["C1pN2_wino"].push_back(17.7159);
  Label2Xsec["C1pN2_wino"].push_back(14.5767);
  Label2Xsec["C1pN2_wino"].push_back(12.0454);
  Label2Xsec["C1pN2_wino"].push_back(10.0188);
  Label2Xsec["C1pN2_wino"].push_back(8.34633);
  Label2Xsec["C1pN2_wino"].push_back(6.99008);
  Label2Xsec["C1pN2_wino"].push_back(5.86536);
  Label2Xsec["C1pN2_wino"].push_back(4.95438);
  Label2Xsec["C1pN2_wino"].push_back(4.18041);
  Label2Xsec["C1pN2_wino"].push_back(3.54111);
  Label2Xsec["C1pN2_wino"].push_back(3.0052);
  Label2Xsec["C1pN2_wino"].push_back(2.55793);
  Label2Xsec["C1pN2_wino"].push_back(2.17847);
  Label2Xsec["C1pN2_wino"].push_back(1.87338);
  Label2Xsec["C1pN2_wino"].push_back(1.59963);
  Label2Xsec["C1pN2_wino"].push_back(1.36565);
  Label2Xsec["C1pN2_wino"].push_back(1.18309);
  Label2Xsec["C1pN2_wino"].push_back(1.01451);
  Label2Xsec["C1pN2_wino"].push_back(0.879192);
  Label2Xsec["C1pN2_wino"].push_back(0.757183);
  Label2Xsec["C1pN2_wino"].push_back(0.651686);
  Label2Xsec["C1pN2_wino"].push_back(0.55945);
  Label2Xsec["C1pN2_wino"].push_back(0.491938);
  Label2Xsec["C1pN2_wino"].push_back(0.419984);
  Label2Xsec["C1pN2_wino"].push_back(0.371485);
  Label2Xsec["C1pN2_wino"].push_back(0.31567);
  Label2Xsec["C1pN2_wino"].push_back(0.27623);
  Label2Xsec["C1pN2_wino"].push_back(0.240685);
  Label2Xsec["C1pN2_wino"].push_back(0.210298);
  Label2Xsec["C1pN2_wino"].push_back(0.18015);
  Label2Xsec["C1pN2_wino"].push_back(0.159393);
  Label2Xsec["C1pN2_wino"].push_back(0.139246);
  Label2Xsec["C1pN2_wino"].push_back(0.120872);
  Label2Xsec["C1pN2_wino"].push_back(0.10087);
  Label2Xsec["C1pN2_wino"].push_back(0.0906208);
  Label2Xsec["C1pN2_wino"].push_back(0.0807007);
  Label2Xsec["C1pN2_wino"].push_back(0.0704072);
  Label2Xsec["C1pN2_wino"].push_back(0.059854); // pp13_winop_C1N2_NLO+NLL.json

  Label2Xsec["CN_hino"] = std::vector<double>();
  Label2Xsec["CN_hino"].push_back(16797.2);
  Label2Xsec["CN_hino"].push_back(3832.31);
  Label2Xsec["CN_hino"].push_back(1335.62);
  Label2Xsec["CN_hino"].push_back(577.314);
  Label2Xsec["CN_hino"].push_back(284.855);
  Label2Xsec["CN_hino"].push_back(153.841);
  Label2Xsec["CN_hino"].push_back(88.7325);
  Label2Xsec["CN_hino"].push_back(53.7702);
  Label2Xsec["CN_hino"].push_back(33.8387);
  Label2Xsec["CN_hino"].push_back(21.9868);
  Label2Xsec["CN_hino"].push_back(14.6677);
  Label2Xsec["CN_hino"].push_back(9.96406);
  Label2Xsec["CN_hino"].push_back(6.89981);
  Label2Xsec["CN_hino"].push_back(4.8731);
  Label2Xsec["CN_hino"].push_back(3.46143);
  Label2Xsec["CN_hino"].push_back(2.4923);
  Label2Xsec["CN_hino"].push_back(1.80616);
  Label2Xsec["CN_hino"].push_back(1.32692);
  Label2Xsec["CN_hino"].push_back(0.968853);
  Label2Xsec["CN_hino"].push_back(0.731306);
  Label2Xsec["CN_hino"].push_back(0.538005);
  Label2Xsec["CN_hino"].push_back(0.405108);
  Label2Xsec["CN_hino"].push_back(0.299347);
  Label2Xsec["CN_hino"].push_back(0.240471);
  Label2Xsec["CN_hino"].push_back(0.160765);
  Label2Xsec["CN_hino"].push_back(0.111174);
  Label2Xsec["CN_hino"].push_back(0.0780263);
  Label2Xsec["CN_hino"].push_back(0.0696962);

  Label2Xsec["N1N2_hino"] = std::vector<double>();
  Label2Xsec["N1N2_hino"].push_back(3277.01);
  Label2Xsec["N1N2_hino"].push_back(715.14);
  Label2Xsec["N1N2_hino"].push_back(244.213);
  Label2Xsec["N1N2_hino"].push_back(104.252);
  Label2Xsec["N1N2_hino"].push_back(50.9994);
  Label2Xsec["N1N2_hino"].push_back(27.3286);
  Label2Xsec["N1N2_hino"].push_back(15.6691);
  Label2Xsec["N1N2_hino"].push_back(9.44017);
  Label2Xsec["N1N2_hino"].push_back(5.90757);
  Label2Xsec["N1N2_hino"].push_back(3.8167);
  Label2Xsec["N1N2_hino"].push_back(2.53015);
  Label2Xsec["N1N2_hino"].push_back(1.71418);
  Label2Xsec["N1N2_hino"].push_back(1.18113);
  Label2Xsec["N1N2_hino"].push_back(0.826366);
  Label2Xsec["N1N2_hino"].push_back(0.586211);
  Label2Xsec["N1N2_hino"].push_back(0.420556);
  Label2Xsec["N1N2_hino"].push_back(0.305935);
  Label2Xsec["N1N2_hino"].push_back(0.22285);
  Label2Xsec["N1N2_hino"].push_back(0.16428);
  Label2Xsec["N1N2_hino"].push_back(0.121865);
  Label2Xsec["N1N2_hino"].push_back(0.0912469);
  Label2Xsec["N1N2_hino"].push_back(0.0684561);
  Label2Xsec["N1N2_hino"].push_back(0.0516263);
  Label2Xsec["N1N2_hino"].push_back(0.0391587);
  Label2Xsec["N1N2_hino"].push_back(0.0299353);
  Label2Xsec["N1N2_hino"].push_back(0.0228072);
  Label2Xsec["N1N2_hino"].push_back(0.0175031);
  Label2Xsec["N1N2_hino"].push_back(0.0134572);

  Label2Xsec["C1C1_hino_Run3"] = std::vector<double>();
  Label2Xsec["C1C1_hino_Run3"].push_back(4846);
  Label2Xsec["C1C1_hino_Run3"].push_back(3329);
  Label2Xsec["C1C1_hino_Run3"].push_back(795.2);
  Label2Xsec["C1C1_hino_Run3"].push_back(282.3);
  Label2Xsec["C1C1_hino_Run3"].push_back(123.3);
  Label2Xsec["C1C1_hino_Run3"].push_back(61.2);
  Label2Xsec["C1C1_hino_Run3"].push_back(33.2);
  Label2Xsec["C1C1_hino_Run3"].push_back(19.2);
  Label2Xsec["C1C1_hino_Run3"].push_back(11.66);
  Label2Xsec["C1C1_hino_Run3"].push_back(7.353);
  Label2Xsec["C1C1_hino_Run3"].push_back(4.783);
  Label2Xsec["C1C1_hino_Run3"].push_back(3.192);
  Label2Xsec["C1C1_hino_Run3"].push_back(2.175);
  Label2Xsec["C1C1_hino_Run3"].push_back(1.509);
  Label2Xsec["C1C1_hino_Run3"].push_back(1.064);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.7595);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.5489);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.4007);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.2952);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.2193);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.1641);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.1236);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.09362);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.07133);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.05463);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.04203);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.03248);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.02521);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.01963);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.01535);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.01204);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.009475);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.007478);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.005919);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.004699);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.00374);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.002985);
  Label2Xsec["C1C1_hino_Run3"].push_back(0.002388);

  Label2Xsec["C1C1_wino_Run3"] = std::vector<double>();
  Label2Xsec["C1C1_wino_Run3"].push_back(19110);
  Label2Xsec["C1C1_wino_Run3"].push_back(12840);
  Label2Xsec["C1C1_wino_Run3"].push_back(2910);
  Label2Xsec["C1C1_wino_Run3"].push_back(1012);
  Label2Xsec["C1C1_wino_Run3"].push_back(437);
  Label2Xsec["C1C1_wino_Run3"].push_back(215.5);
  Label2Xsec["C1C1_wino_Run3"].push_back(116.3);
  Label2Xsec["C1C1_wino_Run3"].push_back(66.96);
  Label2Xsec["C1C1_wino_Run3"].push_back(40.52);
  Label2Xsec["C1C1_wino_Run3"].push_back(25.49);
  Label2Xsec["C1C1_wino_Run3"].push_back(16.54);
  Label2Xsec["C1C1_wino_Run3"].push_back(11.01);
  Label2Xsec["C1C1_wino_Run3"].push_back(7.491);
  Label2Xsec["C1C1_wino_Run3"].push_back(5.188);
  Label2Xsec["C1C1_wino_Run3"].push_back(3.649);
  Label2Xsec["C1C1_wino_Run3"].push_back(2.601);
  Label2Xsec["C1C1_wino_Run3"].push_back(1.875);
  Label2Xsec["C1C1_wino_Run3"].push_back(1.367);
  Label2Xsec["C1C1_wino_Run3"].push_back(1.005);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.7451);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.5564);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.4183);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.3163);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.2406);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.1839);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.1412);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.1089);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.08431);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.06554);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.05113);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.04002);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.03143);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.02476);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.01956);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.0155);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.01231);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.009806);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.007831);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.006269);
  Label2Xsec["C1C1_wino_Run3"].push_back(0.005031);

  Label2Xsec["C1N2_wino_Run3"] = std::vector<double>();
  Label2Xsec["C1N2_wino_Run3"].push_back(3.6840E+04);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.4915E+04);
  Label2Xsec["C1N2_wino_Run3"].push_back(5.7380E+03);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.0157E+03);
  Label2Xsec["C1N2_wino_Run3"].push_back(8.7820E+02);
  Label2Xsec["C1N2_wino_Run3"].push_back(4.3670E+02);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.3751E+02);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.3784E+02);
  Label2Xsec["C1N2_wino_Run3"].push_back(8.4040E+01);
  Label2Xsec["C1N2_wino_Run3"].push_back(5.3240E+01);
  Label2Xsec["C1N2_wino_Run3"].push_back(3.4780E+01);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.3306E+01);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.5950E+01);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.1106E+01);
  Label2Xsec["C1N2_wino_Run3"].push_back(7.8520E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(5.6240E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(4.0730E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.9801E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.1984E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.6342E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.2231E+00);
  Label2Xsec["C1N2_wino_Run3"].push_back(9.2110E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(6.9740E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(5.3050E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(4.0539E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(3.1104E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.3960E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.8520E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.4359E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.1167E-01);
  Label2Xsec["C1N2_wino_Run3"].push_back(8.7080E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(6.8100E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(5.3400E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(4.1970E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(3.3065E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.6117E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(2.0673E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.6407E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.3047E-02);
  Label2Xsec["C1N2_wino_Run3"].push_back(1.0402E-02);

  Label2Xsec["SlepSlep_left"] = std::vector<double>();
  Label2Xsec["SlepSlep_left"].push_back(1000.*3.991);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.591);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.2679);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.1406);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.1217);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.08115);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.06331);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.05005);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.03607);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.03251);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.02194);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.01529);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.01403);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.01094);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.00933);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.007997);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.006403);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.005957);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.004508);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.00346);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.002687);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.00211);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.001672);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.001337);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.0008738);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.0004836);
  Label2Xsec["SlepSlep_left"].push_back(1000.*0.0001981);
  Label2Xsec["SlepSlep_left"].push_back(1000.*8.836e-05);
  Label2Xsec["SlepSlep_left"].push_back(1000.*4.19e-05);
  Label2Xsec["SlepSlep_left"].push_back(1000.*2.082e-05);
  Label2Xsec["SlepSlep_left"].push_back(1000.*1.072e-05);

  Label2Xsec["SlepSlep_right"] = std::vector<double>();
  Label2Xsec["SlepSlep_right"].push_back(1000.*1.377);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.2104);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.09779);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.05214);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.04524);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.0304);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.02381);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.01891);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.01368);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.01234);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.008372);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.005858);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.00538);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.004204);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.003591);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.003082);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.002472);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.002302);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.001746);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.001342);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.001045);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.0008215);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.0006522);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.0005221);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.0003422);
  Label2Xsec["SlepSlep_right"].push_back(1000.*0.0001901);
  Label2Xsec["SlepSlep_right"].push_back(1000.*7.829e-05);
  Label2Xsec["SlepSlep_right"].push_back(1000.*3.511e-05);
  Label2Xsec["SlepSlep_right"].push_back(1000.*1.674e-05);
  Label2Xsec["SlepSlep_right"].push_back(1000.*8.355e-06);
  Label2Xsec["SlepSlep_right"].push_back(1000.*4.326e-06);

  Label2Xsec["StopStop"].push_back(1000.*0.177E+04);
  Label2Xsec["StopStop"].push_back(1000.*0.145E+04);
  Label2Xsec["StopStop"].push_back(1000.*0.120E+04);
  Label2Xsec["StopStop"].push_back(1000.*0.998E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.832E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.697E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.586E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.495E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.419E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.357E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.304E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.261E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.224E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.194E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.168E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.146E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.127E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.111E+03);
  Label2Xsec["StopStop"].push_back(1000.*0.973E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.856E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.755E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.668E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.593E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.527E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.470E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.420E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.377E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.338E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.305E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.275E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.248E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.225E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.204E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.186E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.169E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.155E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.141E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.129E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.119E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.109E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.100E+02);
  Label2Xsec["StopStop"].push_back(1000.*0.918E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.843E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.775E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.713E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.657E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.606E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.559E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.517E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.478E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.443E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.410E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.381E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.354E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.329E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.306E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.285E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.265E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.247E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.231E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.215E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.201E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.188E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.176E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.164E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.154E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.144E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.135E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.126E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.119E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.111E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.105E+01);
  Label2Xsec["StopStop"].push_back(1000.*0.983E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.925E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.870E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.819E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.771E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.727E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.685E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.646E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.609E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.575E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.543E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.513E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.484E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.458E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.433E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.409E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.387E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.367E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.347E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.329E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.312E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.296E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.280E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.266E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.252E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.240E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.228E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.216E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.205E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.195E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.186E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.177E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.168E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.160E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.152E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.145E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.138E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.131E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.125E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.119E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.114E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.108E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.103E+00);
  Label2Xsec["StopStop"].push_back(1000.*0.987E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.942E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.899E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.858E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.820E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.783E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.748E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.715E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.683E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.653E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.624E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.597E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.571E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.546E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.523E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.500E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.479E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.459E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.439E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.421E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.403E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.386E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.370E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.355E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.340E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.326E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.313E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.300E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.288E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.276E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.265E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.254E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.244E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.234E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.225E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.216E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.208E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.199E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.192E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.184E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.177E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.170E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.164E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.157E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.151E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.145E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.140E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.135E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.129E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.125E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.120E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.115E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.111E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.107E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.103E-01);
  Label2Xsec["StopStop"].push_back(1000.*0.991E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.954E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.919E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.885E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.853E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.822E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.792E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.763E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.735E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.709E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.683E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.659E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.635E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.613E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.591E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.570E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.550E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.530E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.511E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.493E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.476E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.460E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.444E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.428E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.413E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.399E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.385E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.372E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.359E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.347E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.335E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.324E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.313E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.302E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.292E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.282E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.272E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.263E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.254E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.246E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.238E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.230E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.222E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.215E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.208E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.201E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.194E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.188E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.182E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.176E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.170E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.164E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.159E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.154E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.149E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.144E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.139E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.135E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.131E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.126E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.122E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.118E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.115E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.111E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.107E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.104E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.101E-02);
  Label2Xsec["StopStop"].push_back(1000.*0.976E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.945E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.915E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.887E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.859E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.832E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.806E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.781E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.756E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.733E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.710E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.688E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.667E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.646E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.626E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.607E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.588E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.570E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.553E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.536E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.519E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.503E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.488E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.473E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.459E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.445E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.431E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.418E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.406E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.393E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.382E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.370E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.359E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.348E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.338E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.328E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.318E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.308E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.299E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.290E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.282E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.273E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.265E-03);
  Label2Xsec["StopStop"].push_back(1000.*0.257E-03);
  // Appended 1505..2000 GeV from LHC SUSY Xsec WG pp13_stopsbottom_NNLO+NNLL.json (fixes N=381 vs X=281 OOB)
  Label2Xsec["StopStop"].push_back(0.25);
  Label2Xsec["StopStop"].push_back(0.242);
  Label2Xsec["StopStop"].push_back(0.235);
  Label2Xsec["StopStop"].push_back(0.228);
  Label2Xsec["StopStop"].push_back(0.222);
  Label2Xsec["StopStop"].push_back(0.215);
  Label2Xsec["StopStop"].push_back(0.209);
  Label2Xsec["StopStop"].push_back(0.203);
  Label2Xsec["StopStop"].push_back(0.197);
  Label2Xsec["StopStop"].push_back(0.191);
  Label2Xsec["StopStop"].push_back(0.185);
  Label2Xsec["StopStop"].push_back(0.18);
  Label2Xsec["StopStop"].push_back(0.175);
  Label2Xsec["StopStop"].push_back(0.17);
  Label2Xsec["StopStop"].push_back(0.165);
  Label2Xsec["StopStop"].push_back(0.16);
  Label2Xsec["StopStop"].push_back(0.155);
  Label2Xsec["StopStop"].push_back(0.151);
  Label2Xsec["StopStop"].push_back(0.146);
  Label2Xsec["StopStop"].push_back(0.142);
  Label2Xsec["StopStop"].push_back(0.138);
  Label2Xsec["StopStop"].push_back(0.134);
  Label2Xsec["StopStop"].push_back(0.13);
  Label2Xsec["StopStop"].push_back(0.127);
  Label2Xsec["StopStop"].push_back(0.123);
  Label2Xsec["StopStop"].push_back(0.119);
  Label2Xsec["StopStop"].push_back(0.116);
  Label2Xsec["StopStop"].push_back(0.113);
  Label2Xsec["StopStop"].push_back(0.109);
  Label2Xsec["StopStop"].push_back(0.106);
  Label2Xsec["StopStop"].push_back(0.103);
  Label2Xsec["StopStop"].push_back(0.1);
  Label2Xsec["StopStop"].push_back(0.0974);
  Label2Xsec["StopStop"].push_back(0.0946);
  Label2Xsec["StopStop"].push_back(0.092);
  Label2Xsec["StopStop"].push_back(0.0893);
  Label2Xsec["StopStop"].push_back(0.0868);
  Label2Xsec["StopStop"].push_back(0.0843);
  Label2Xsec["StopStop"].push_back(0.0819);
  Label2Xsec["StopStop"].push_back(0.0796);
  Label2Xsec["StopStop"].push_back(0.0774);
  Label2Xsec["StopStop"].push_back(0.0752);
  Label2Xsec["StopStop"].push_back(0.0731);
  Label2Xsec["StopStop"].push_back(0.071);
  Label2Xsec["StopStop"].push_back(0.069);
  Label2Xsec["StopStop"].push_back(0.0671);
  Label2Xsec["StopStop"].push_back(0.0652);
  Label2Xsec["StopStop"].push_back(0.0633);
  Label2Xsec["StopStop"].push_back(0.0616);
  Label2Xsec["StopStop"].push_back(0.0598);
  Label2Xsec["StopStop"].push_back(0.0582);
  Label2Xsec["StopStop"].push_back(0.0565);
  Label2Xsec["StopStop"].push_back(0.055);
  Label2Xsec["StopStop"].push_back(0.0534);
  Label2Xsec["StopStop"].push_back(0.0519);
  Label2Xsec["StopStop"].push_back(0.0505);
  Label2Xsec["StopStop"].push_back(0.0491);
  Label2Xsec["StopStop"].push_back(0.0477);
  Label2Xsec["StopStop"].push_back(0.0464);
  Label2Xsec["StopStop"].push_back(0.0451);
  Label2Xsec["StopStop"].push_back(0.0438);
  Label2Xsec["StopStop"].push_back(0.0426);
  Label2Xsec["StopStop"].push_back(0.0414);
  Label2Xsec["StopStop"].push_back(0.0403);
  Label2Xsec["StopStop"].push_back(0.0392);
  Label2Xsec["StopStop"].push_back(0.0381);
  Label2Xsec["StopStop"].push_back(0.037);
  Label2Xsec["StopStop"].push_back(0.036);
  Label2Xsec["StopStop"].push_back(0.035);
  Label2Xsec["StopStop"].push_back(0.034);
  Label2Xsec["StopStop"].push_back(0.0331);
  Label2Xsec["StopStop"].push_back(0.0322);
  Label2Xsec["StopStop"].push_back(0.0313);
  Label2Xsec["StopStop"].push_back(0.0304);
  Label2Xsec["StopStop"].push_back(0.0296);
  Label2Xsec["StopStop"].push_back(0.0288);
  Label2Xsec["StopStop"].push_back(0.028);
  Label2Xsec["StopStop"].push_back(0.0272);
  Label2Xsec["StopStop"].push_back(0.0265);
  Label2Xsec["StopStop"].push_back(0.0258);
  Label2Xsec["StopStop"].push_back(0.025);
  Label2Xsec["StopStop"].push_back(0.0244);
  Label2Xsec["StopStop"].push_back(0.0237);
  Label2Xsec["StopStop"].push_back(0.023);
  Label2Xsec["StopStop"].push_back(0.0224);
  Label2Xsec["StopStop"].push_back(0.0218);
  Label2Xsec["StopStop"].push_back(0.0212);
  Label2Xsec["StopStop"].push_back(0.0206);
  Label2Xsec["StopStop"].push_back(0.0201);
  Label2Xsec["StopStop"].push_back(0.0195);
  Label2Xsec["StopStop"].push_back(0.019);
  Label2Xsec["StopStop"].push_back(0.0185);
  Label2Xsec["StopStop"].push_back(0.018);
  Label2Xsec["StopStop"].push_back(0.0175);
  Label2Xsec["StopStop"].push_back(0.017);
  Label2Xsec["StopStop"].push_back(0.0165);
  Label2Xsec["StopStop"].push_back(0.0161);
  Label2Xsec["StopStop"].push_back(0.0157);
  Label2Xsec["StopStop"].push_back(0.0152);
  Label2Xsec["StopStop"].push_back(0.0148);

  Label2Xsec["GluinoGluino"].push_back(1000.*0.338E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.319E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.301E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.284E+02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.268E+02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.253E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.240E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.227E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.214E+02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.203E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.192E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.182E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.172E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.163E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.155E+02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.147E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.139E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.132E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.126E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.119E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.113E+02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.108E+02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.102E+02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.974E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.926E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.881E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.839E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.799E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.761E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.725E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.690E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.658E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.627E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.598E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.571E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.544E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.520E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.496E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.474E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.452E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.432E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.413E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.395E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.377E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.361E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.345E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.330E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.316E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.302E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.289E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.277E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.265E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.254E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.243E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.233E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.223E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.214E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.205E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.197E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.188E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.181E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.173E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.166E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.160E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.153E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.147E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.141E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.136E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.130E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.125E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.120E+01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.115E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.111E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.107E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.103E+01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.986E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.948E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.912E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.877E+00  );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.844E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.812E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.781E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.752E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.723E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.696E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.670E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.646E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.622E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.599E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.577E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.556E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.535E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.516E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.497E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.479E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.462E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.445E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.430E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.414E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.399E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.385E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.372E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.359E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.346E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.334E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.322E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.311E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.300E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.290E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.280E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.270E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.261E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.252E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.243E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.235E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.227E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.219E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.212E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.205E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.198E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.191E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.185E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.179E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.173E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.167E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.162E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.156E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.151E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.146E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.141E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.137E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.132E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.128E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.124E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.120E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.116E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.112E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.109E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.105E+00);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.102E+00 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.985E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.953E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.923E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.894E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.866E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.838E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.812E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.786E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.762E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.738E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.715E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.692E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.671E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.650E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.630E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.610E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.591E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.573E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.556E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.539E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.522E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.506E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.491E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.476E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.461E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.447E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.434E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.421E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.408E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.396E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.384E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.372E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.361E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.350E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.340E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.330E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.320E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.310E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.301E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.292E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.284E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.275E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.267E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.259E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.252E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.244E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.237E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.230E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.224E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.217E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.211E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.205E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.199E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.193E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.187E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.182E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.177E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.172E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.167E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.162E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.157E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.153E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.148E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.144E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.140E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.136E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.132E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.128E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.125E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.121E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.118E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.115E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.111E-01 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.108E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.105E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.102E-01);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.993E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.966E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.939E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.912E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.887E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.862E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.838E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.815E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.792E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.770E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.749E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.728E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.708E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.689E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.670E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.651E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.633E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.616E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.599E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.583E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.567E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.551E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.536E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.521E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.507E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.493E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.480E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.467E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.454E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.442E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.430E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.418E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.407E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.396E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.385E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.375E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.365E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.355E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.345E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.336E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.327E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.318E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.310E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.301E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.293E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.286E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.278E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.271E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.263E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.256E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.249E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.243E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.236E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.230E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.224E-02 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.218E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.212E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.207E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.201E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.196E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.191E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.186E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.181E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.176E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.171E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.167E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.163E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.158E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.154E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.150E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.146E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.142E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.139E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.135E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.131E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.128E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.125E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.121E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.118E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.115E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.112E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.109E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.106E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.104E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.101E-02);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.983E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.957E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.933E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.908E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.885E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.862E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.840E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.818E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.797E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.776E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.756E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.737E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.718E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.699E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.681E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.664E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.647E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.630E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.614E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.598E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.583E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.568E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.553E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.539E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.525E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.512E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.499E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.486E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.473E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.461E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.449E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.438E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.427E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.416E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.405E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.395E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.385E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.375E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.365E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.356E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.347E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.338E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.330E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.321E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.313E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.305E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.297E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.290E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.283E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.275E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.268E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.262E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.255E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.248E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.242E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.236E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.230E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.224E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.219E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.213E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.208E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.202E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.197E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.192E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.187E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.183E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.178E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.174E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.169E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.165E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.161E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.157E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.153E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.149E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.145E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.142E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.138E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.134E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.131E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.128E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.125E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.121E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.118E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.115E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.113E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.110E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.107E-03 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.104E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.102E-03);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.991E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.966E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.941E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.918E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.895E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.872E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.850E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.829E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.808E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.788E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.768E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.749E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.730E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.712E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.694E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.677E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.660E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.643E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.627E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.611E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.596E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.581E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.566E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.552E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.538E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.525E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.512E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.499E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.486E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.474E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.462E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.451E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.439E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.428E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.418E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.407E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.397E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.387E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.377E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.368E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.359E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.350E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.341E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.332E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.324E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.316E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.308E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.300E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.293E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.285E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.278E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.271E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.265E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.258E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.251E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.245E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.239E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.233E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.227E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.221E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.216E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.211E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.205E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.200E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.195E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.190E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.185E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.181E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.176E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.172E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.168E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.163E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.159E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.155E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.151E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.148E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.144E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.140E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.137E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.133E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.130E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.127E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.124E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.121E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.118E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.115E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.112E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.109E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.106E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.104E-04 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.101E-04);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.986E-05 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.961E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.937E-05 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.914E-05 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.891E-05 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.869E-05 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.848E-05 );
  Label2Xsec["GluinoGluino"].push_back(1000.*0.827E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.806E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.786E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.767E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.748E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.729E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.711E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.694E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.677E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.660E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.644E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.628E-05);
  Label2Xsec["GluinoGluino"].push_back(1000.*0.612E-05);

  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"] = std::vector<double>();
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(9042/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(1675.4/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(1326.8/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(600.4/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(141.54/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(49.02/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(20.86/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(10.106/2.); // 300 GeV (pp13600_sleptons_1000011_-1000011_NNLL.json = 5.053 fb)
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(5.346/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(3.018/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(1.7884/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(1.102/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.7004/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.457/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.3046/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.2068/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.14258/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.0997/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.07056/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.05046/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.03646/2.);
  Label2Xsec["Cascade_SlepSlep_left_minus_Run3"].push_back(0.02656/2.);

  Label2Xsec["Cascade_SlepSlep_left_plus_Run3"] = Label2Xsec["Cascade_SlepSlep_left_minus_Run3"];
  Label2Xsec["SlepSlep_left_Run3"] = Label2Xsec["Cascade_SlepSlep_left_minus_Run3"];
  
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"] = std::vector<double>();
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(3032/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(576/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(460.2/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(213.8/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(52.04/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(18.29/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(7.858/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(3.83/2.); // 300 GeV (pp13600_sleptons_2000011_-2000011_NNLL.json = 1.915 fb)
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(2.036/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(1.1536/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.6864/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.4242/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.2704/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.17684/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.11816/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.08042/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.0556/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.03898/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.02764/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.019822/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.014352/2.);
  Label2Xsec["Cascade_SlepSlep_right_minus_Run3"].push_back(0.010484/2.);

  Label2Xsec["Cascade_SlepSlep_right_plus_Run3"] = Label2Xsec["Cascade_SlepSlep_right_minus_Run3"];
  Label2Xsec["SlepSlep_right_Run3"] = Label2Xsec["Cascade_SlepSlep_right_minus_Run3"];

  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"] = std::vector<double>();
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.79E+04/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.21E+04/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(6.54E+03/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(3.95E+03/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.56E+03/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.75E+03/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.24E+03/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(9.08E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(6.81E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(5.22E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(4.07E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(3.22E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.58E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.09E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.72E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.42E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.18E+02/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(9.93E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(8.39E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(7.14E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(6.10E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(5.25E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(4.53E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(3.93E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(3.42E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.99E+01/2.); // 300 GeV restored from SUSYCascades commit d5ac3c5a (14.95 fb)
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.62E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.31E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.04E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.80E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.60E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.43E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.27E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.14E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.02E+01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(9.14E+00/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(5.48E+00/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(3.41E+00/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.19E+00/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.44E+00/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(9.66E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(6.60E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(4.57E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(3.21E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(2.28E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.63E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(1.18E-01/2.);
  Label2Xsec["Cascade_SlepSnu_left_plus_Run3"].push_back(8.60E-02/2.);

  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"] = std::vector<double>();
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(19392/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(8178/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(4298/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(2534/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(1608.8/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(1076.8/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(750/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(539.2/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(397.8/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(299.8/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(230.2/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(179.44/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(141.8/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(113.4/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(91.64/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(74.78/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(61.54/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(51.02/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(42.6/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(35.8/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(30.26/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(25.72/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(21.96/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(18.848/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(16.242/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(14.05/2.); // 300 GeV restored from SUSYCascades commit d5ac3c5a (7.025 fb)
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(12.2/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(10.63/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(9.292/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(8.148/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(7.164/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(6.318/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(5.584/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(4.95/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(4.396/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(3.914/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(2.252/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(1.3512/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.8382/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.5344/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.3488/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.2322/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.1572/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.10804/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.07524/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.053/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.03774/2.);
  Label2Xsec["Cascade_SlepSnu_left_minus_Run3"].push_back(0.02712/2.);

  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"] = std::vector<double>(); // not in twikis
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(6625.711677/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(2821.781072/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(1495.262002/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(887.8312266/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(567.1767753/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(381.7209142/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(267.1941651/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(192.9627476/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(142.9491863/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(108.1439714/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(83.33165253/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(65.170942/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(51.65948004/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(41.43292418/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(33.57414179/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(27.46810519/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(22.66035045/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(18.83056923/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(15.7579303/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(13.27076716/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(11.23998704/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(9.572279534/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(8.188242905/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(7.040549917/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(6.07763941/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(5.26622066/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(4.580204368/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(3.997028165/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(3.499211225/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(3.072900005/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(2.705640513/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(2.389422898/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(2.114659714/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(1.877006182/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(1.66904565/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(1.487876156/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.860987073/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.519225962/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.32357327/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.207156525/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.135726447/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.090672936/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.061586457/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.042455973/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.029651096/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.020942648/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.014950495/2.);
  Label2Xsec["Cascade_SlepSnu_right_minus_Run3"].push_back(0.010769175/2.);

  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"] = std::vector<double>(); // not in twikis
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(4680.408959/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(1924.884091/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(989.3403023/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(571.6660548/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(356.3148076/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(234.4577056/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(160.726939/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(113.8409969/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(82.81302499/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(61.5838344/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(46.68951709/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(35.95493139/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(28.08409814/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(22.20956956/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(17.75554382/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(14.33900438/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(11.68219694/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(9.591304046/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(7.933100763/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(6.60585643/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(5.533959262/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(4.662938241/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(3.9476328/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(3.360264259/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(2.872327862/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(2.465101728/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(2.124005123/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(1.836687633/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(1.593613145/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(1.387261423/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(1.211030869/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(1.060540966/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.930881877/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.819608308/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.723034721/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.639541568/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.356595077/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.207771967/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.125378452/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.077871869/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.049575805/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.032225734/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.021323095/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.014335117/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.009772514/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.006743145/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.004706275/2.);
  Label2Xsec["Cascade_SlepSnu_right_plus_Run3"].push_back(0.003316567/2.);

  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"] = std::vector<double>();
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(14654/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(5142/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(2582/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(1500.4/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(948.8/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(636/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(445/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(321.8/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(239/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(181.46/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(140.32/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(110.16/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(87.7/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(70.66/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(57.54/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(47.28/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(39.2/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(32.74/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(27.54/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(23.3/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(19.83/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(16.976/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(14.594/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(12.604/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(10.926/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(9.512/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(8.308/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(7.282/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(6.404/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(5.648/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(4.994/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(4.428/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(3.936/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(3.506/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(3.132/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(2.802/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(1.6522/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(1.0138/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.6418/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.4172/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.2772/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.1875/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.1289/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.08984/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.06336/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.04518/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.03254/2.);
  Label2Xsec["Cascade_SnuSnu_left_minus_Run3"].push_back(0.02362/2.);

  Label2Xsec["Cascade_SnuSnu_left_plus_Run3"] = Label2Xsec["Cascade_SnuSnu_left_minus_Run3"];

  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"] = std::vector<double>(); // not in twikis
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(5006.867725/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1774.223315/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(898.2704722/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(525.6913861/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(334.4960992/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(225.4592324/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(158.5352046/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(115.1621146/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(85.88450357/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(65.45632103/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(50.79538437/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(40.00908923/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(31.95018617/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(25.81702313/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(21.08092665/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(17.36683623/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(14.43428238/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(12.08374827/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(10.18716903/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(8.637119408/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(7.365794545/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(6.31800223/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(5.441676546/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(4.708143631/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(4.088430501/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(3.56528761/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(3.119044089/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(2.7381335/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(2.411638903/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(2.13006127/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1.886092786/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1.67463827/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1.490562435/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1.329451248/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1.189138074/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(1.065158148/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.631670889/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.389573179/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.247756293/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.161724742/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.10786517/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.07321781/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.050499328/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.035304004/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.024969344/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.01785262/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.012890544/2.);
  Label2Xsec["Cascade_SnuSnu_right_minus_Run3"].push_back(0.009379348/2.);

  Label2Xsec["Cascade_SnuSnu_right_plus_Run3"] = Label2Xsec["Cascade_SnuSnu_right_minus_Run3"];

  // LHC SUSY Xsec WG 13.6 TeV degenerate Higgsino NNLOapprox+NNLL
  // C1N2_hino_Run3 = pp13600_hino_deg_1000022_1000024_NNLL + pp13600_hino_deg_1000022_-1000024_NNLL
  Label2Xsec["C1N2_hino_Run3"] = std::vector<double>();
  Label2Xsec["C1N2_hino_Run3"].push_back(6229.3475);
  Label2Xsec["C1N2_hino_Run3"].push_back(504.01986);
  Label2Xsec["C1N2_hino_Run3"].push_back(109.16737);
  Label2Xsec["C1N2_hino_Run3"].push_back(34.463196);
  Label2Xsec["C1N2_hino_Run3"].push_back(13.31287);
  Label2Xsec["C1N2_hino_Run3"].push_back(5.8283926);
  Label2Xsec["C1N2_hino_Run3"].push_back(2.7775706);
  Label2Xsec["C1N2_hino_Run3"].push_back(1.4066036);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.74536414);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.40881967);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.23046013);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.1327549);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.077849757);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.046349663);
  Label2Xsec["C1N2_hino_Run3"].push_back(0.027954808);
  // N1N2_hino_Run3 = pp13600_hino_deg_1000022_1000023_NNLL
  Label2Xsec["N1N2_hino_Run3"] = std::vector<double>();
  Label2Xsec["N1N2_hino_Run3"].push_back(3672.7698);
  Label2Xsec["N1N2_hino_Run3"].push_back(276.07553);
  Label2Xsec["N1N2_hino_Run3"].push_back(58.065564);
  Label2Xsec["N1N2_hino_Run3"].push_back(17.941787);
  Label2Xsec["N1N2_hino_Run3"].push_back(6.8047162);
  Label2Xsec["N1N2_hino_Run3"].push_back(2.931798);
  Label2Xsec["N1N2_hino_Run3"].push_back(1.3775609);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.68905388);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.36133811);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.19657728);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.11010132);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.063177307);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.03699179);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.0220378);
  Label2Xsec["N1N2_hino_Run3"].push_back(0.013333352);

  return Label2Xsec;
}

std::map<std::string,double> XsecTool::InitMap_Xsec_Cascades(){
  std::map<std::string,double> Label2Xsec;

  Label2Xsec["SlepSnuCascade_220-209_200-190-180_2022_NANO_Run3"] = 196.2;
  Label2Xsec["SlepSnuCascade_220-209_200-190-180_2022_NANO_JustinPrivateMC_Summer22_130X_Cascades_Run3"] = 196.2;
  Label2Xsec["SlepSnuCascade_MN1-220_MN2-260_MC1-240_TuneCP5_13p6TeV_madgraphMLM-pythia8_Run3"] = 56.52; // sum(112+212+211+113) at 260 GeV
  Label2Xsec["SlepSnuCascade_MN1-260_MN2-280_MC1-270_TuneCP5_13p6TeV_madgraphMLM-pythia8_Run3"] = 42.02; // sum(112+212+211+113) at 280 GeV (was copy-pasted 56.26)
  Label2Xsec["SlepSnuCascade_MN1-270_MN2-280_MC1-275_TuneCP5_13p6TeV_madgraphMLM-pythia8_Run3"] = 42.02; // sum(112+212+211+113) at 280 GeV (was copy-pasted 56.26)

  return Label2Xsec;
}

std::map<std::string,std::vector<double> > XsecTool::InitMap_XsecUnc_SMS(){
  std::map<std::string,std::vector<double> > Label2XsecUnc; 

  Label2XsecUnc["C1C1_hino"] = std::vector<double>();
  Label2XsecUnc["C1C1_hino"].push_back(126.968);
  Label2XsecUnc["C1C1_hino"].push_back(62.0114);
  Label2XsecUnc["C1C1_hino"].push_back(34.6605);
  Label2XsecUnc["C1C1_hino"].push_back(21.3472);
  Label2XsecUnc["C1C1_hino"].push_back(13.8982);
  Label2XsecUnc["C1C1_hino"].push_back(9.56897);
  Label2XsecUnc["C1C1_hino"].push_back(6.63225);
  Label2XsecUnc["C1C1_hino"].push_back(4.79301);
  Label2XsecUnc["C1C1_hino"].push_back(3.5507);
  Label2XsecUnc["C1C1_hino"].push_back(2.70668);
  Label2XsecUnc["C1C1_hino"].push_back(2.0796);
  Label2XsecUnc["C1C1_hino"].push_back(1.61303);
  Label2XsecUnc["C1C1_hino"].push_back(1.26734);
  Label2XsecUnc["C1C1_hino"].push_back(1.01146);
  Label2XsecUnc["C1C1_hino"].push_back(0.813575);
  Label2XsecUnc["C1C1_hino"].push_back(0.659301);
  Label2XsecUnc["C1C1_hino"].push_back(0.543279);
  Label2XsecUnc["C1C1_hino"].push_back(0.445471);
  Label2XsecUnc["C1C1_hino"].push_back(0.362855);
  Label2XsecUnc["C1C1_hino"].push_back(0.303924);
  Label2XsecUnc["C1C1_hino"].push_back(0.255607);
  Label2XsecUnc["C1C1_hino"].push_back(0.213665);
  Label2XsecUnc["C1C1_hino"].push_back(0.186275);
  Label2XsecUnc["C1C1_hino"].push_back(0.152791);
  Label2XsecUnc["C1C1_hino"].push_back(0.13226);
  Label2XsecUnc["C1C1_hino"].push_back(0.107062);
  Label2XsecUnc["C1C1_hino"].push_back(0.0958385);
  Label2XsecUnc["C1C1_hino"].push_back(0.0808315);
  Label2XsecUnc["C1C1_hino"].push_back(0.0708789);
  Label2XsecUnc["C1C1_hino"].push_back(0.0590975);
  Label2XsecUnc["C1C1_hino"].push_back(0.0517395);
  Label2XsecUnc["C1C1_hino"].push_back(0.0428921);
  Label2XsecUnc["C1C1_hino"].push_back(0.0403214);
  Label2XsecUnc["C1C1_hino"].push_back(0.0322892);
  Label2XsecUnc["C1C1_hino"].push_back(0.0294562);
  Label2XsecUnc["C1C1_hino"].push_back(0.0216365);
  Label2XsecUnc["C1C1_hino"].push_back(0.0254472);
  Label2XsecUnc["C1C1_hino"].push_back(0.0185931);
  Label2XsecUnc["C1C1_hino"].push_back(0.0173155);
  Label2XsecUnc["C1C1_hino"].push_back(0.0156864);
  Label2XsecUnc["C1C1_hino"].push_back(0.0141733);
  Label2XsecUnc["C1C1_hino"].push_back(0.013431);
  Label2XsecUnc["C1C1_hino"].push_back(0.0125656);
  Label2XsecUnc["C1C1_hino"].push_back(0.0117384);
  Label2XsecUnc["C1C1_hino"].push_back(0.0107865);
  Label2XsecUnc["C1C1_hino"].push_back(0.005345);
  Label2XsecUnc["C1C1_hino"].push_back(0.00443465);
  Label2XsecUnc["C1C1_hino"].push_back(0.00445492);
  Label2XsecUnc["C1C1_hino"].push_back(0.00345704);
  Label2XsecUnc["C1C1_hino"].push_back(0.00352806);
  Label2XsecUnc["C1C1_hino"].push_back(0.0081195);
  Label2XsecUnc["C1C1_hino"].push_back(0.00248229);
  Label2XsecUnc["C1C1_hino"].push_back(0.00256577);
  Label2XsecUnc["C1C1_hino"].push_back(0.00266911);
  Label2XsecUnc["C1C1_hino"].push_back(0.00715417);
  Label2XsecUnc["C1C1_hino"].push_back(0.0013767);
  Label2XsecUnc["C1C1_hino"].push_back(0.00141695);

  Label2XsecUnc["C1C1_wino"] = std::vector<double>();
  Label2XsecUnc["C1C1_wino"].push_back(518.613);
  Label2XsecUnc["C1C1_wino"].push_back(249.469);
  Label2XsecUnc["C1C1_wino"].push_back(138.156);
  Label2XsecUnc["C1C1_wino"].push_back(83.2672);
  Label2XsecUnc["C1C1_wino"].push_back(53.7411);
  Label2XsecUnc["C1C1_wino"].push_back(36.0699);
  Label2XsecUnc["C1C1_wino"].push_back(25.3131);
  Label2XsecUnc["C1C1_wino"].push_back(18.2886);
  Label2XsecUnc["C1C1_wino"].push_back(13.4438);
  Label2XsecUnc["C1C1_wino"].push_back(10.1835);
  Label2XsecUnc["C1C1_wino"].push_back(7.75261);
  Label2XsecUnc["C1C1_wino"].push_back(6.02606);
  Label2XsecUnc["C1C1_wino"].push_back(4.7276);
  Label2XsecUnc["C1C1_wino"].push_back(3.71547);
  Label2XsecUnc["C1C1_wino"].push_back(2.97283);
  Label2XsecUnc["C1C1_wino"].push_back(2.41224);
  Label2XsecUnc["C1C1_wino"].push_back(1.94904);
  Label2XsecUnc["C1C1_wino"].push_back(1.5992);
  Label2XsecUnc["C1C1_wino"].push_back(1.32368);
  Label2XsecUnc["C1C1_wino"].push_back(1.09669);
  Label2XsecUnc["C1C1_wino"].push_back(0.912324);
  Label2XsecUnc["C1C1_wino"].push_back(0.768988);
  Label2XsecUnc["C1C1_wino"].push_back(0.638889);
  Label2XsecUnc["C1C1_wino"].push_back(0.541519);
  Label2XsecUnc["C1C1_wino"].push_back(0.457123);
  Label2XsecUnc["C1C1_wino"].push_back(0.385799);
  Label2XsecUnc["C1C1_wino"].push_back(0.330353);
  Label2XsecUnc["C1C1_wino"].push_back(0.283139);
  Label2XsecUnc["C1C1_wino"].push_back(0.245196);
  Label2XsecUnc["C1C1_wino"].push_back(0.201762);
  Label2XsecUnc["C1C1_wino"].push_back(0.177806);
  Label2XsecUnc["C1C1_wino"].push_back(0.150075);
  Label2XsecUnc["C1C1_wino"].push_back(0.135822);
  Label2XsecUnc["C1C1_wino"].push_back(0.114539);
  Label2XsecUnc["C1C1_wino"].push_back(0.102086);
  Label2XsecUnc["C1C1_wino"].push_back(0.0779702);
  Label2XsecUnc["C1C1_wino"].push_back(0.0771005);
  Label2XsecUnc["C1C1_wino"].push_back(0.0667594);
  Label2XsecUnc["C1C1_wino"].push_back(0.0569349);
  Label2XsecUnc["C1C1_wino"].push_back(0.0506191);
  Label2XsecUnc["C1C1_wino"].push_back(0.0427672);
  Label2XsecUnc["C1C1_wino"].push_back(0.0414674);
  Label2XsecUnc["C1C1_wino"].push_back(0.0373521);
  Label2XsecUnc["C1C1_wino"].push_back(0.0301438);
  Label2XsecUnc["C1C1_wino"].push_back(0.0264135);
  Label2XsecUnc["C1C1_wino"].push_back(0.021483);
  Label2XsecUnc["C1C1_wino"].push_back(0.0198313);
  Label2XsecUnc["C1C1_wino"].push_back(0.0173508);
  Label2XsecUnc["C1C1_wino"].push_back(0.018756);
  Label2XsecUnc["C1C1_wino"].push_back(0.014292);
  Label2XsecUnc["C1C1_wino"].push_back(0.0135402);
  Label2XsecUnc["C1C1_wino"].push_back(0.0131703);
  Label2XsecUnc["C1C1_wino"].push_back(0.0114478);
  Label2XsecUnc["C1C1_wino"].push_back(0.00946571);
  Label2XsecUnc["C1C1_wino"].push_back(0.00707791);
  Label2XsecUnc["C1C1_wino"].push_back(0.00982729);
  Label2XsecUnc["C1C1_wino"].push_back(0.00619242);

  Label2XsecUnc["C1N2_hino"] = std::vector<double>();
  Label2XsecUnc["C1N2_hino"].push_back(191.047);
  Label2XsecUnc["C1N2_hino"].push_back(88.5068);
  Label2XsecUnc["C1N2_hino"].push_back(49.5956);
  Label2XsecUnc["C1N2_hino"].push_back(30.2898);
  Label2XsecUnc["C1N2_hino"].push_back(20.1252);
  Label2XsecUnc["C1N2_hino"].push_back(13.7917);
  Label2XsecUnc["C1N2_hino"].push_back(9.91401);
  Label2XsecUnc["C1N2_hino"].push_back(7.29273);
  Label2XsecUnc["C1N2_hino"].push_back(5.48175);
  Label2XsecUnc["C1N2_hino"].push_back(4.21492);
  Label2XsecUnc["C1N2_hino"].push_back(3.27086);
  Label2XsecUnc["C1N2_hino"].push_back(2.59994);
  Label2XsecUnc["C1N2_hino"].push_back(2.08121);
  Label2XsecUnc["C1N2_hino"].push_back(1.67896);
  Label2XsecUnc["C1N2_hino"].push_back(1.36074);
  Label2XsecUnc["C1N2_hino"].push_back(1.11821);
  Label2XsecUnc["C1N2_hino"].push_back(0.923598);
  Label2XsecUnc["C1N2_hino"].push_back(0.768185);
  Label2XsecUnc["C1N2_hino"].push_back(0.641762);
  Label2XsecUnc["C1N2_hino"].push_back(0.535553);
  Label2XsecUnc["C1N2_hino"].push_back(0.454855);
  Label2XsecUnc["C1N2_hino"].push_back(0.384183);
  Label2XsecUnc["C1N2_hino"].push_back(0.320722);
  Label2XsecUnc["C1N2_hino"].push_back(0.275617);
  Label2XsecUnc["C1N2_hino"].push_back(0.233891);
  Label2XsecUnc["C1N2_hino"].push_back(0.199351);
  Label2XsecUnc["C1N2_hino"].push_back(0.170376);
  Label2XsecUnc["C1N2_hino"].push_back(0.145489);
  Label2XsecUnc["C1N2_hino"].push_back(0.130506);
  Label2XsecUnc["C1N2_hino"].push_back(0.106692);
  Label2XsecUnc["C1N2_hino"].push_back(0.0964175);
  Label2XsecUnc["C1N2_hino"].push_back(0.082671);
  Label2XsecUnc["C1N2_hino"].push_back(0.0707011);
  Label2XsecUnc["C1N2_hino"].push_back(0.0589374);
  Label2XsecUnc["C1N2_hino"].push_back(0.0544187);
  Label2XsecUnc["C1N2_hino"].push_back(0.0516039);
  Label2XsecUnc["C1N2_hino"].push_back(0.041882);
  Label2XsecUnc["C1N2_hino"].push_back(0.0330277);
  Label2XsecUnc["C1N2_hino"].push_back(0.0298371);
  Label2XsecUnc["C1N2_hino"].push_back(0.0290054);
  Label2XsecUnc["C1N2_hino"].push_back(0.0253133);
  Label2XsecUnc["C1N2_hino"].push_back(0.0236533);
  Label2XsecUnc["C1N2_hino"].push_back(0.0152935);
  Label2XsecUnc["C1N2_hino"].push_back(0.0184681);
  Label2XsecUnc["C1N2_hino"].push_back(0.0168516);
  Label2XsecUnc["C1N2_hino"].push_back(0.0158738);
  Label2XsecUnc["C1N2_hino"].push_back(0.0105191);
  Label2XsecUnc["C1N2_hino"].push_back(0.00972415);
  Label2XsecUnc["C1N2_hino"].push_back(0.00687453);
  Label2XsecUnc["C1N2_hino"].push_back(0.00682866);
  Label2XsecUnc["C1N2_hino"].push_back(0.00500265);
  Label2XsecUnc["C1N2_hino"].push_back(0.00393035);
  Label2XsecUnc["C1N2_hino"].push_back(0.00277541);
  Label2XsecUnc["C1N2_hino"].push_back(0.00291342);
  Label2XsecUnc["C1N2_hino"].push_back(0.00295792);
  Label2XsecUnc["C1N2_hino"].push_back(0.00319031);
  Label2XsecUnc["C1N2_hino"].push_back(0.00183217);

  Label2XsecUnc["C1N2_wino"] = std::vector<double>();
  Label2XsecUnc["C1N2_wino"].push_back(973.967);
  Label2XsecUnc["C1N2_wino"].push_back(457.604);
  Label2XsecUnc["C1N2_wino"].push_back(253.223);
  Label2XsecUnc["C1N2_wino"].push_back(154.386);
  Label2XsecUnc["C1N2_wino"].push_back(101.316);
  Label2XsecUnc["C1N2_wino"].push_back(68.8042);
  Label2XsecUnc["C1N2_wino"].push_back(48.7463);
  Label2XsecUnc["C1N2_wino"].push_back(35.4083);
  Label2XsecUnc["C1N2_wino"].push_back(26.3602);
  Label2XsecUnc["C1N2_wino"].push_back(20.0201);
  Label2XsecUnc["C1N2_wino"].push_back(15.4539);
  Label2XsecUnc["C1N2_wino"].push_back(12.0956);
  Label2XsecUnc["C1N2_wino"].push_back(9.61659);
  Label2XsecUnc["C1N2_wino"].push_back(7.73547);
  Label2XsecUnc["C1N2_wino"].push_back(6.2389);
  Label2XsecUnc["C1N2_wino"].push_back(5.05005);
  Label2XsecUnc["C1N2_wino"].push_back(4.16461);
  Label2XsecUnc["C1N2_wino"].push_back(3.46763);
  Label2XsecUnc["C1N2_wino"].push_back(2.88065);
  Label2XsecUnc["C1N2_wino"].push_back(2.40183);
  Label2XsecUnc["C1N2_wino"].push_back(2.04438);
  Label2XsecUnc["C1N2_wino"].push_back(1.70195);
  Label2XsecUnc["C1N2_wino"].push_back(1.43519);
  Label2XsecUnc["C1N2_wino"].push_back(1.21937);
  Label2XsecUnc["C1N2_wino"].push_back(1.04092);
  Label2XsecUnc["C1N2_wino"].push_back(0.885243);
  Label2XsecUnc["C1N2_wino"].push_back(0.769988);
  Label2XsecUnc["C1N2_wino"].push_back(0.654544);
  Label2XsecUnc["C1N2_wino"].push_back(0.564061);
  Label2XsecUnc["C1N2_wino"].push_back(0.478362);
  Label2XsecUnc["C1N2_wino"].push_back(0.412315);
  Label2XsecUnc["C1N2_wino"].push_back(0.366257);
  Label2XsecUnc["C1N2_wino"].push_back(0.314019);
  Label2XsecUnc["C1N2_wino"].push_back(0.26801);
  Label2XsecUnc["C1N2_wino"].push_back(0.242682);
  Label2XsecUnc["C1N2_wino"].push_back(0.217618);
  Label2XsecUnc["C1N2_wino"].push_back(0.175604);
  Label2XsecUnc["C1N2_wino"].push_back(0.155683);
  Label2XsecUnc["C1N2_wino"].push_back(0.133077);
  Label2XsecUnc["C1N2_wino"].push_back(0.117638);
  Label2XsecUnc["C1N2_wino"].push_back(0.107178);
  Label2XsecUnc["C1N2_wino"].push_back(0.0917503);
  Label2XsecUnc["C1N2_wino"].push_back(0.0828113);
  Label2XsecUnc["C1N2_wino"].push_back(0.0644736);
  Label2XsecUnc["C1N2_wino"].push_back(0.0579252);
  Label2XsecUnc["C1N2_wino"].push_back(0.0561888);
  Label2XsecUnc["C1N2_wino"].push_back(0.046491);
  Label2XsecUnc["C1N2_wino"].push_back(0.0430197);
  Label2XsecUnc["C1N2_wino"].push_back(0.0339561);
  Label2XsecUnc["C1N2_wino"].push_back(0.0288259);
  Label2XsecUnc["C1N2_wino"].push_back(0.0309793);
  Label2XsecUnc["C1N2_wino"].push_back(0.0231066);
  Label2XsecUnc["C1N2_wino"].push_back(0.0188826);
  Label2XsecUnc["C1N2_wino"].push_back(0.0184156);
  Label2XsecUnc["C1N2_wino"].push_back(0.0173553);
  Label2XsecUnc["C1N2_wino"].push_back(0.0153453);
  Label2XsecUnc["C1N2_wino"].push_back(0.0140102);

  Label2XsecUnc["C1mN2_wino"] = std::vector<double>();
  Label2XsecUnc["C1mN2_wino"].push_back(517.621);
  Label2XsecUnc["C1mN2_wino"].push_back(235.43);
  Label2XsecUnc["C1mN2_wino"].push_back(126.192);
  Label2XsecUnc["C1mN2_wino"].push_back(73.7751);
  Label2XsecUnc["C1mN2_wino"].push_back(46.5066);
  Label2XsecUnc["C1mN2_wino"].push_back(30.8673);
  Label2XsecUnc["C1mN2_wino"].push_back(21.1263);
  Label2XsecUnc["C1mN2_wino"].push_back(14.9232);
  Label2XsecUnc["C1mN2_wino"].push_back(10.8212);
  Label2XsecUnc["C1mN2_wino"].push_back(7.9809);
  Label2XsecUnc["C1mN2_wino"].push_back(6.07824);
  Label2XsecUnc["C1mN2_wino"].push_back(4.60991);
  Label2XsecUnc["C1mN2_wino"].push_back(3.57812);
  Label2XsecUnc["C1mN2_wino"].push_back(2.80898);
  Label2XsecUnc["C1mN2_wino"].push_back(2.20924);
  Label2XsecUnc["C1mN2_wino"].push_back(1.77199);
  Label2XsecUnc["C1mN2_wino"].push_back(1.43549);
  Label2XsecUnc["C1mN2_wino"].push_back(1.1752);
  Label2XsecUnc["C1mN2_wino"].push_back(0.962412);
  Label2XsecUnc["C1mN2_wino"].push_back(0.797123);
  Label2XsecUnc["C1mN2_wino"].push_back(0.665467);
  Label2XsecUnc["C1mN2_wino"].push_back(0.544023);
  Label2XsecUnc["C1mN2_wino"].push_back(0.458682);
  Label2XsecUnc["C1mN2_wino"].push_back(0.387201);
  Label2XsecUnc["C1mN2_wino"].push_back(0.327628);
  Label2XsecUnc["C1mN2_wino"].push_back(0.283497);
  Label2XsecUnc["C1mN2_wino"].push_back(0.238501);
  Label2XsecUnc["C1mN2_wino"].push_back(0.202704);
  Label2XsecUnc["C1mN2_wino"].push_back(0.175172);
  Label2XsecUnc["C1mN2_wino"].push_back(0.142823);
  Label2XsecUnc["C1mN2_wino"].push_back(0.128463);
  Label2XsecUnc["C1mN2_wino"].push_back(0.111186);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0974831);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0826968);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0738302);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0622388);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0521727);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0474706);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0430882);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0377717);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0360823);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0280178);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0262367);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0232758);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0168488);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0190064);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0178031);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0165332);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0110105);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00934855);
  Label2XsecUnc["C1mN2_wino"].push_back(0.0137161);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00783768);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00620691);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00632462);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00644575);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00440125);
  Label2XsecUnc["C1mN2_wino"].push_back(0.00444647);

  Label2XsecUnc["C1pN2_wino"] = std::vector<double>();
  Label2XsecUnc["C1pN2_wino"].push_back(485.572);
  Label2XsecUnc["C1pN2_wino"].push_back(222.508);
  Label2XsecUnc["C1pN2_wino"].push_back(127.175);
  Label2XsecUnc["C1pN2_wino"].push_back(80.6306);
  Label2XsecUnc["C1pN2_wino"].push_back(54.8302);
  Label2XsecUnc["C1pN2_wino"].push_back(37.9761);
  Label2XsecUnc["C1pN2_wino"].push_back(27.6553);
  Label2XsecUnc["C1pN2_wino"].push_back(20.51);
  Label2XsecUnc["C1pN2_wino"].push_back(15.5522);
  Label2XsecUnc["C1pN2_wino"].push_back(12.0565);
  Label2XsecUnc["C1pN2_wino"].push_back(9.39716);
  Label2XsecUnc["C1pN2_wino"].push_back(7.50279);
  Label2XsecUnc["C1pN2_wino"].push_back(6.05361);
  Label2XsecUnc["C1pN2_wino"].push_back(4.94466);
  Label2XsecUnc["C1pN2_wino"].push_back(4.04097);
  Label2XsecUnc["C1pN2_wino"].push_back(3.28837);
  Label2XsecUnc["C1pN2_wino"].push_back(2.73443);
  Label2XsecUnc["C1pN2_wino"].push_back(2.29957);
  Label2XsecUnc["C1pN2_wino"].push_back(1.92376);
  Label2XsecUnc["C1pN2_wino"].push_back(1.60859);
  Label2XsecUnc["C1pN2_wino"].push_back(1.38165);
  Label2XsecUnc["C1pN2_wino"].push_back(1.15947);
  Label2XsecUnc["C1pN2_wino"].push_back(0.977468);
  Label2XsecUnc["C1pN2_wino"].push_back(0.832887);
  Label2XsecUnc["C1pN2_wino"].push_back(0.714013);
  Label2XsecUnc["C1pN2_wino"].push_back(0.602628);
  Label2XsecUnc["C1pN2_wino"].push_back(0.532335);
  Label2XsecUnc["C1pN2_wino"].push_back(0.452388);
  Label2XsecUnc["C1pN2_wino"].push_back(0.389213);
  Label2XsecUnc["C1pN2_wino"].push_back(0.335727);
  Label2XsecUnc["C1pN2_wino"].push_back(0.284029);
  Label2XsecUnc["C1pN2_wino"].push_back(0.255221);
  Label2XsecUnc["C1pN2_wino"].push_back(0.216666);
  Label2XsecUnc["C1pN2_wino"].push_back(0.185445);
  Label2XsecUnc["C1pN2_wino"].push_back(0.168945);
  Label2XsecUnc["C1pN2_wino"].push_back(0.15545);
  Label2XsecUnc["C1pN2_wino"].push_back(0.123448);
  Label2XsecUnc["C1pN2_wino"].push_back(0.108224);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0900054);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0799626);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0711016);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0637444);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0565834);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0412257);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0415881);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0371856);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0286937);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0264908);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0229469);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0196224);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0174043);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0154592);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0128138);
  Label2XsecUnc["C1pN2_wino"].push_back(0.012095);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0110593);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0109494);
  Label2XsecUnc["C1pN2_wino"].push_back(0.0096102);

  Label2XsecUnc["CN_hino"] = std::vector<double>();
  Label2XsecUnc["CN_hino"].push_back(603.411);
  Label2XsecUnc["CN_hino"].push_back(158.509);
  Label2XsecUnc["CN_hino"].push_back(63.3568);
  Label2XsecUnc["CN_hino"].push_back(30.7553);
  Label2XsecUnc["CN_hino"].push_back(16.7172);
  Label2XsecUnc["CN_hino"].push_back(9.85502);
  Label2XsecUnc["CN_hino"].push_back(6.18924);
  Label2XsecUnc["CN_hino"].push_back(4.02376);
  Label2XsecUnc["CN_hino"].push_back(2.7158);
  Label2XsecUnc["CN_hino"].push_back(1.86729);
  Label2XsecUnc["CN_hino"].push_back(1.32111);
  Label2XsecUnc["CN_hino"].push_back(0.937269);
  Label2XsecUnc["CN_hino"].push_back(0.678178);
  Label2XsecUnc["CN_hino"].push_back(0.493209);
  Label2XsecUnc["CN_hino"].push_back(0.372511);
  Label2XsecUnc["CN_hino"].push_back(0.274194);
  Label2XsecUnc["CN_hino"].push_back(0.204818);
  Label2XsecUnc["CN_hino"].push_back(0.155285);
  Label2XsecUnc["CN_hino"].push_back(0.122278);
  Label2XsecUnc["CN_hino"].push_back(0.0866612);
  Label2XsecUnc["CN_hino"].push_back(0.0721461);
  Label2XsecUnc["CN_hino"].push_back(0.0488588);
  Label2XsecUnc["CN_hino"].push_back(0.0486751);
  Label2XsecUnc["CN_hino"].push_back(0.0286811);
  Label2XsecUnc["CN_hino"].push_back(0.0196493);
  Label2XsecUnc["CN_hino"].push_back(0.0197535);
  Label2XsecUnc["CN_hino"].push_back(0.00926313);
  Label2XsecUnc["CN_hino"].push_back(0.0138617);

  Label2XsecUnc["N1N2_hino"] = std::vector<double>();
  Label2XsecUnc["N1N2_hino"].push_back(120.646);
  Label2XsecUnc["N1N2_hino"].push_back(30.1429);
  Label2XsecUnc["N1N2_hino"].push_back(11.7039);
  Label2XsecUnc["N1N2_hino"].push_back(5.48542);
  Label2XsecUnc["N1N2_hino"].push_back(2.92105);
  Label2XsecUnc["N1N2_hino"].push_back(1.66094);
  Label2XsecUnc["N1N2_hino"].push_back(1.00609);
  Label2XsecUnc["N1N2_hino"].push_back(0.636781);
  Label2XsecUnc["N1N2_hino"].push_back(0.413476);
  Label2XsecUnc["N1N2_hino"].push_back(0.275884);
  Label2XsecUnc["N1N2_hino"].push_back(0.190847);
  Label2XsecUnc["N1N2_hino"].push_back(0.132968);
  Label2XsecUnc["N1N2_hino"].push_back(0.0940638);
  Label2XsecUnc["N1N2_hino"].push_back(0.067662);
  Label2XsecUnc["N1N2_hino"].push_back(0.0505623);
  Label2XsecUnc["N1N2_hino"].push_back(0.0360593);
  Label2XsecUnc["N1N2_hino"].push_back(0.0279147);
  Label2XsecUnc["N1N2_hino"].push_back(0.0204919);
  Label2XsecUnc["N1N2_hino"].push_back(0.015677);
  Label2XsecUnc["N1N2_hino"].push_back(0.0117916);
  Label2XsecUnc["N1N2_hino"].push_back(0.0087975);
  Label2XsecUnc["N1N2_hino"].push_back(0.00709167);
  Label2XsecUnc["N1N2_hino"].push_back(0.00529162);
  Label2XsecUnc["N1N2_hino"].push_back(0.00410133);
  Label2XsecUnc["N1N2_hino"].push_back(0.00322793);
  Label2XsecUnc["N1N2_hino"].push_back(0.00249572);
  Label2XsecUnc["N1N2_hino"].push_back(0.00195389);
  Label2XsecUnc["N1N2_hino"].push_back(0.0014916);

  Label2XsecUnc["SlepSlep_left"] = std::vector<double>();
  Label2XsecUnc["SlepSlep_left"].push_back(161.713);
  Label2XsecUnc["SlepSlep_left"].push_back(9.27022);
  Label2XsecUnc["SlepSlep_left"].push_back(2.47754);
  Label2XsecUnc["SlepSlep_left"].push_back(0.963588);
  Label2XsecUnc["SlepSlep_left"].push_back(0.461974);
  Label2XsecUnc["SlepSlep_left"].push_back(0.239588);
  Label2XsecUnc["SlepSlep_left"].push_back(0.137647);
  Label2XsecUnc["SlepSlep_left"].push_back(0.0852404);
  Label2XsecUnc["SlepSlep_left"].push_back(0.0524108);
  Label2XsecUnc["SlepSlep_left"].push_back(0.0334231);

  Label2XsecUnc["SlepSlep_right"] = std::vector<double>();
  Label2XsecUnc["SlepSlep_right"].push_back(55.5328);
  Label2XsecUnc["SlepSlep_right"].push_back(3.87124);
  Label2XsecUnc["SlepSlep_right"].push_back(1.05173);
  Label2XsecUnc["SlepSlep_right"].push_back(0.400678);
  Label2XsecUnc["SlepSlep_right"].push_back(0.184433);
  Label2XsecUnc["SlepSlep_right"].push_back(0.0958926);
  Label2XsecUnc["SlepSlep_right"].push_back(0.0543556);
  Label2XsecUnc["SlepSlep_right"].push_back(0.0335597);
  Label2XsecUnc["SlepSlep_right"].push_back(0.0210193);
  Label2XsecUnc["SlepSlep_right"].push_back(0.0133309);
  
  return Label2XsecUnc;
}

std::map<std::string,double> XsecTool::m_Label2Xsec_BKG = XsecTool::InitMap_Xsec_BKG();
std::map<std::string,int> XsecTool::m_N_SMS = XsecTool::InitMap_N_SMS();
std::map<std::string,std::vector<double> > XsecTool::m_Label2Mass_SMS = XsecTool::InitMap_Mass_SMS();
std::map<std::string,std::vector<double> > XsecTool::m_Label2Xsec_SMS = XsecTool::InitMap_Xsec_SMS();
std::map<std::string,std::vector<double> > XsecTool::m_Label2XsecUnc_SMS = XsecTool::InitMap_XsecUnc_SMS();
std::map<std::string,double> XsecTool::m_Label2Xsec_Cascades = XsecTool::InitMap_Xsec_Cascades();

// C1C1 2016   1000022 1000024
// C1N1 2016   1000022 1000024
// N2C1 2016   1000022 1000023 1000024half
// T2-4bd      1000022 1000006
// T2bW        1000022 1000006 1000024half
// T2cc         1000022 1000006
// T2tt         1000022 1000006
// TChiWG       1000022 1000023=1000024
// TChiWH       1000022 1000023=1000024
// TChiWH_2016  1000022 1000023=1000024
// TChiWZ       1000022 1000023=1000024
// TChiWZ_2016  1000022 1000023=1000024
