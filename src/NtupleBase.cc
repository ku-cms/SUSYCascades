#include <tuple>

#include <TFile.h>
#include <TError.h>
#include <TParameter.h>

#include "NtupleBase.hh"
#include "SUSYNANOBase.hh"
#include "NANOULBase.hh"
#include "NANORun3.hh"
#include "NeventTool.hh"

template <class Base>
NtupleBase<Base>::NtupleBase(TTree* tree)
  : AnalysisBase<Base>(tree)
{
  
}

template <class Base>
NtupleBase<Base>::~NtupleBase(){
  int Ntree = m_Trees.size();
  for(int i = 0; i < Ntree; i++)
    if(m_Trees[i])
      delete m_Trees[i];
}

template <class Base>
void NtupleBase<Base>::GetChunks(const Long64_t& u_NTOT, Long64_t& N0, Long64_t& N1, int ichunk, int nchunk){
    // empty input: give the caller a defined, empty range instead of leaving N0/N1 unset
    N0 = 0;
    N1 = 0;
    if(u_NTOT == 0) return;
    Long64_t base = u_NTOT / nchunk;
    Long64_t rem  = u_NTOT % nchunk;
    if(ichunk <= rem){
        N0 = (ichunk - 1) * (base + 1);
        N1 = N0 + (base + 1);
    } else {
        N0 = rem * (base + 1) + (ichunk - rem - 1) * base;
        N1 = N0 + base;
    }
    if(N1 > u_NTOT) N1 = u_NTOT;
}

template <class Base>
bool NtupleBase<Base>::WriteNtuple(const string& filename, int ichunk, int nchunk, bool do_slim, int NDAS, const string& DAS_datasetname, const string& DAS_filename, bool histograms, bool fill_trees){
  TFile* outfile = new TFile(filename.c_str(),"RECREATE");
  outfile->cd();

  string sample;
  bool passed_DAS = true;
  std::tuple<int,int,int> masses(0,0,0);
  double Nevent_processed = 0.;

  if(nchunk < 1 || ichunk < 1 || ichunk > nchunk){
    ichunk = 1;
    nchunk = 1;
  }

  std::cout << "Getting entries in tree" << std::endl;
  gErrorIgnoreLevel = kFatal;
  Long64_t NTOT = Base::fChain->GetEntries();
  gErrorIgnoreLevel = 0;
  cout << "NTOT: " << NTOT << endl;
  Long64_t N1 = 0, N0 = 0;
  GetChunks(NTOT, N0, N1, ichunk, nchunk);
  string dataset = string(AnalysisBase<Base>::GetDataSet());
  string filetag = string(AnalysisBase<Base>::GetFileTag());
  std::vector<LLPBranchInfo> llpBranches;
  bool isLLP = AnalysisBase<Base>::IsLLP();
  if (isLLP) {
      InitializeLLPBranches(Base::fChain, llpBranches);
      for (auto& info : llpBranches)
          Base::fChain->SetBranchStatus(info.name.c_str(), 1);
  }

  // Enable TTreeCache and stop learning phase immediately so remote XRootD reads
  // issue vectored ReadV requests rather than per-branch synchronous RTT round trips.
  if (N1 > N0 && Base::fChain) {
      Base::fChain->LoadTree(N0);
      Base::fChain->SetCacheSize(50 * 1024 * 1024);
      Base::fChain->SetCacheEntryRange(N0, N1);
      Base::fChain->AddBranchToCache("*", kTRUE);
      Base::fChain->StopCacheLearningPhase();
  }

  // Histogram Booking
  if(histograms) {
    if(!AnalysisBase<Base>::IsData()){
      auto histMap = AnalysisBase<Base>::BuildHistograms(
        N0, N1, llpBranches, "_"+dataset+"_"+filetag
      );
      outfile->mkdir("Histograms");
      outfile->cd("Histograms");
      for(const auto& [sample, hs] : histMap){
        if(hs.nPU) hs.nPU->Write("", TObject::kOverwrite);
        for(int f = 0; f < 3; f++){
          hs.btag_den[f]->Write("", TObject::kOverwrite);
          hs.btag_num[f]->Write("", TObject::kOverwrite);
        }
      }
      outfile->cd("");
    }
  }

  if(fill_trees) {
    if (AnalysisBase<Base>::m_year < 2019 && AnalysisBase<Base>::m_IsUL) {
      AnalysisBase<Base>::m_Systematics.Add(Systematic::NoJVM());
      if (!AnalysisBase<Base>::IsFastSim()) {
        AnalysisBase<Base>::m_Systematics.Add(Systematic::NoPUID());
      }
    }
    int Nsys = AnalysisBase<Base>::m_Systematics.GetN();
    const bool do_fullsim_jec = AnalysisBase<Base>::IsRun2ULFastSim();

    cout << "looping between " << N0 << " " << N1 << endl;
    for(Long64_t i = N0; i < N1 && i < NTOT; i++){
      int mymod = (N1-N0)/10;
      if(mymod < 1)
        mymod = 1;
      if(i%mymod == 0)
        cout << " event = " << i << " : [" << N0 << " , " << N1 << "]" << endl;
      
      sample = AnalysisBase<Base>::GetEntry(i);
      Nevent_processed++;
      if (isLLP && !PassPromptLLPSelection(llpBranches)) continue;
      
      if(m_Label2Tree.count(sample) == 0){
        m_Label2Tree[sample] = std::vector<TTree*>();
        
        for(int s = 0; s < Nsys; s++){
          if(AnalysisBase<Base>::m_Systematics[s].Label().compare("METUncer_GenMET") == 0){
            if(!AnalysisBase<Base>::IsFastSim()) continue;
            TTree* tree = InitOutputTree(AnalysisBase<Base>::m_Systematics[s].Up().TreeName(sample), do_slim, s > 0);
            m_Label2Tree[sample].push_back(tree);
            m_Trees.push_back(tree);
          }
          else if(AnalysisBase<Base>::m_Systematics[s].IsNoJVM() || AnalysisBase<Base>::m_Systematics[s].IsNoPUID()){
            TTree* tree = InitOutputTree(AnalysisBase<Base>::m_Systematics[s].TreeName(sample), do_slim, false);
            m_Label2Tree[sample].push_back(tree);
            m_Trees.push_back(tree);
          }
          else{
            TTree* tree = InitOutputTree(AnalysisBase<Base>::m_Systematics[s].Up().TreeName(sample), do_slim, s > 0);
            m_Label2Tree[sample].push_back(tree);
            m_Trees.push_back(tree);
            if(!(!AnalysisBase<Base>::m_Systematics[s])){
              tree = InitOutputTree(AnalysisBase<Base>::m_Systematics[s].Down().TreeName(sample), do_slim, s > 0);
              m_Label2Tree[sample].push_back(tree);
              m_Trees.push_back(tree);
            }
          }
        }
        if(do_fullsim_jec){
          TTree* tree = InitOutputTree(Systematic::FullSimJEC().TreeName(sample), do_slim, false);
          m_Label2Tree[sample].push_back(tree);
          m_Trees.push_back(tree);
        }
      }
      
      outfile->cd();
      int isys = 0;
      for(int s = 0; s < Nsys; s++){
        if(AnalysisBase<Base>::m_Systematics[s].Label().compare("METUncer_GenMET") == 0 && !AnalysisBase<Base>::IsFastSim())
          continue;

        if(AnalysisBase<Base>::m_Systematics[s].IsNoJVM() || AnalysisBase<Base>::m_Systematics[s].IsNoPUID()){
          FillOutputTree(m_Label2Tree[sample][isys], AnalysisBase<Base>::m_Systematics[s], do_slim);
          isys++;
          continue;
        }

        FillOutputTree(m_Label2Tree[sample][isys], AnalysisBase<Base>::m_Systematics[s].Up(), do_slim);
        isys++;
        if(!(!AnalysisBase<Base>::m_Systematics[s]) && AnalysisBase<Base>::m_Systematics[s].Label().compare("METUncer_GenMET") != 0){
          FillOutputTree(m_Label2Tree[sample][isys], AnalysisBase<Base>::m_Systematics[s].Down(), do_slim);
          isys++;
        }
      }
      if(do_fullsim_jec){
        FillOutputTree(m_Label2Tree[sample][isys], Systematic::FullSimJEC(), do_slim);
        isys++;
      }

      // event count bookkeeping
      int Q_MP = 0;
      int Q_MC = 0;
      if(AnalysisBase<Base>::IsSMS() || AnalysisBase<Base>::IsLLP()) {
        AnalysisBase<Base>::GetQuantizedSUSYMasses(Q_MP, Q_MC);
      } else {
        Q_MP = 0;
        Q_MC = 0;
      }
      int smsFlag = AnalysisBase<Base>::GetSMSFlag();
      masses = std::make_tuple(Q_MP, Q_MC, smsFlag);
      const double genW = AnalysisBase<Base>::GetGenEventWeight();
      if(m_mapNevent.count(masses) == 0){
        m_masses.push_back(masses);
        m_mapNevent[masses] = 1.;
        m_mapNweight[masses] = genW;
      } else {
        m_mapNevent[masses] += 1.;
        m_mapNweight[masses] += genW;
      }
    }

    int Ntree = m_Trees.size();
    cout << "Ntree " << Ntree << endl;
    for(int i = 0; i < Ntree; i++){
      outfile->cd();
      if(m_Trees[i]->GetEntries() > 0)
        m_Trees[i]->Write("",TObject::kOverwrite);
      delete m_Trees[i];
      m_Trees[i] = nullptr;
    }

    // event count tree
    outfile->cd();
    TTree* tout = (TTree*) new TTree("EventCount", "EventCount");
    
    double Nevent;
    double Nweight = 0.;
    int Nevent_tot = 0;
    int MP;
    int MC;
    int SMSFlag = 0;
    std::string saved_DAS_datasetname = DAS_datasetname;
    std::string saved_DAS_filename = DAS_filename;
    tout->Branch("NDAS", &NDAS);
    tout->Branch("Nevent", &Nevent);
    tout->Branch("Nweight", &Nweight);
    tout->Branch("filetag", &filetag);
    tout->Branch("dataset", &dataset);
    tout->Branch("DAS_datasetname", &saved_DAS_datasetname);
    tout->Branch("DAS_filename", &saved_DAS_filename);
    tout->Branch("MP", &MP);
    tout->Branch("MC", &MC);
    tout->Branch("SMSFlag", &SMSFlag);
    int Nmass = m_masses.size();
    // Loop for DAS check
    for(int i = 0; i < Nmass; i++){
      Nevent_tot += m_mapNevent[m_masses[i]];
    }
    if(NDAS > 0 && Nevent_processed != NDAS){
      passed_DAS = false;
      std::cout << "JOB FAILED DAS CHECK!" << std::endl;
      std::cout << "  NDAS: " << NDAS << std::endl;
      std::cout << "  Nevent_processed (all events): " << Nevent_processed << std::endl;
      if(isLLP) std::cout << "  Nevent_tot (prompt only, sum over mass points): " << Nevent_tot << std::endl;
    }
    // Loop to fill tree
    const int chunkNDAS = NDAS;
    for(int i = 0; i < Nmass; i++){
      Nevent  = m_mapNevent[m_masses[i]];
      Nweight = m_mapNweight[m_masses[i]];
      NDAS    = (i == 0) ? chunkNDAS : 0;
      MP      = std::get<0>(m_masses[i]);
      MC      = std::get<1>(m_masses[i]);
      SMSFlag = std::get<2>(m_masses[i]);
      tout->Fill();
    }
    tout->Write("",TObject::kOverwrite);
    delete tout;
  }

  TParameter<bool> isData("IsData", AnalysisBase<Base>::IsData()); isData.Write();
  TParameter<bool> isSMS("IsSMS", AnalysisBase<Base>::IsSMS()); isSMS.Write();
  TParameter<bool> isCascades("IsCascades", AnalysisBase<Base>::IsCascades()); isCascades.Write();
  TParameter<bool> isPrivateMC("IsPrivateMC", AnalysisBase<Base>::IsPrivateMC()); isPrivateMC.Write();
  if(!fill_trees) { TParameter<int> Para_NDAS("NDAS", NDAS); Para_NDAS.Write(); }
  
  outfile->Close();
  delete outfile;

  m_Trees.clear();
  m_Label2Tree.clear();
  m_masses.clear();
  m_mapNevent.clear();
  m_mapNweight.clear();
  std::cout << "Finished\n";
  return passed_DAS;
}

template class NtupleBase<SUSYNANOBase>;
template class NtupleBase<NANOULBase>;
template class NtupleBase<NANORun3>;

