// C++ includes
#include <iostream>
#include <fstream>
#include <sstream>
#include <ostream>
#include <istream>
#include <stdio.h>
#include <dirent.h>
#include <vector>
#include <tuple>

// ROOT includes
#include <TROOT.h>
#include <TFile.h>
#include <TTree.h>
#include <TChain.h>
#include <TList.h>
#include <TLeafElement.h>
#include <TLorentzVector.h>

#include "NeventTool.hh"
#include "SMSFlagTool.hh"
#include "NanoArrayGuard.hh"

using namespace std;
using std::vector;

/// Main function that runs the analysis algorithm on the
/// specified input files
int main(int argc, char* argv[]) {

  /// Gets the list of input files and chains
  /// them into a single TChain
  char inputFileName[400];
  char inputListName[400];
  char inputFolderName[400];
  char outputFileName[400];
  char TreeName[400];
  char DataSet[400];
  char FileTag[400];
  char gitHash[400];
  char SMSFlagFile[400];

  bool DO_FILE = false;
  bool DO_LIST = false;
  bool DO_FOLDER = false;
  bool DO_TREE = false;
  bool DO_SMS = false;
  bool DO_CASCADES = false;
  bool DO_PRIVATEMC = false; // Private production (DAS info does not exist)
  bool DO_LLP = false;
  bool DO_SMSFLAG = false;

  if ( argc < 2 ){
    cout << "Error at Input: please specify an input file name, a list of input ROOT files and/or a folder path"; 
    cout << " and an output filename:" << endl; 
    cout << "  Example:      ./MakeEventCount_NANO.x -ifile=input.root -ofile=output.root -dataset=dataset_name -filetag=sample_tag"  << endl;
    cout << "  Example:      ./MakeEventCount_NANO.x -ilist=input.list -ofile=output.root -dataset=dataset_name -filetag=sample_tag"  << endl;
    cout << "  Example:      ./MakeEventCount_NANO.x -ifold=folder_path -ofile=output.root -dataset=dataset_name -filetag=sample_tag -tree=treename --sms" << endl;
    
    return 1;
  }
  for (int i=0;i<argc;i++){
    if (strncmp(argv[i],"-ifile",6)==0){
      sscanf(argv[i],"-ifile=%s",  inputFileName);
      DO_FILE = true;
    }
    if (strncmp(argv[i],"-ilist",6)==0){
      sscanf(argv[i],"-ilist=%s",  inputListName);
      DO_LIST = true;
    }
    if (strncmp(argv[i],"-ifold",6)==0){
      sscanf(argv[i],"-ifold=%s",  inputFolderName);
      DO_FOLDER = true;
    }
    if (strncmp(argv[i],"-tree",5)==0){
      sscanf(argv[i],"-tree=%s",  TreeName);
      DO_TREE = true;
    }
    if (strncmp(argv[i],"-ofile",6)==0) sscanf(argv[i],"-ofile=%s", outputFileName);
    if (strncmp(argv[i],"-dataset",8)==0)   sscanf(argv[i],"-dataset=%s", DataSet);
    if (strncmp(argv[i],"-filetag",8)==0)   sscanf(argv[i],"-filetag=%s", FileTag);
    if (strncmp(argv[i],"--sms",5)==0)  DO_SMS = true;
    if (strncmp(argv[i],"--cascades",10)==0)  DO_CASCADES = true;
    if (strncmp(argv[i],"--llp",5)==0)  DO_LLP = true;
    if (strncmp(argv[i],"--privatemc",11)==0)  DO_PRIVATEMC = true;
    if (strncmp(argv[i],"--private",9)==0)  DO_PRIVATEMC = true;
    if (strncmp(argv[i],"-githash",8)==0)  sscanf(argv[i],"-githash=%s", gitHash);
    if (strncmp(argv[i],"-smsflag",8)==0){
      sscanf(argv[i],"-smsflag=%s", SMSFlagFile);
      DO_SMSFLAG = true;
    }
  }

  gROOT->ProcessLine("#include <vector>");

  vector<string> filenames;

  char Buffer[500];
  char MyRootFile[2000];  

  if(DO_FOLDER){
    DIR *dpdf;
    struct dirent *epdf;
    dpdf = opendir(inputFolderName);
    if(dpdf == NULL){
      cout << "ERROR: " << inputFolderName << " is not a directory" << endl;
      return 1;
    }
    string dname(inputFolderName);
    while ((epdf = readdir(dpdf))){
      if(string(epdf->d_name).find(".root") == string::npos)
	continue;
      string name = dname+"/"+string(epdf->d_name);
      filenames.push_back(name);
    }
  }

  if(DO_LIST){
    ifstream *inputFile = new ifstream(inputListName);
    while( !(inputFile->eof()) ){
      inputFile->getline(Buffer,500);
      if (!strstr(Buffer,"#") && !(strspn(Buffer," ") == strlen(Buffer))){
	sscanf(Buffer,"%s",MyRootFile);
	filenames.push_back(MyRootFile);
      }
    }
    inputFile->close();
    delete inputFile;
  }

  if(DO_FILE){
    filenames.push_back(inputFileName);
  }

  Float_t genWeight;
  UInt_t  run;
  UInt_t  luminosityBlock;
  
  TBranch *b_genWeight;
  TBranch *b_run;
  TBranch *b_luminosityBlock;

  Int_t   nGenPart_Run3;
  UInt_t  nGenPart_Run2;
  Float_t GenPart_mass[kNanoArrayCapacity];
  Int_t   GenPart_pdgId[kNanoArrayCapacity];
  TBranch *b_nGenPart;
  TBranch *b_GenPart_mass;
  TBranch *b_GenPart_pdgId;

  double Nevent = 0.;
  double Nweight = 0.;

  Double_t genEventSumw;
  Long64_t genEventCount;
  TBranch  *b_genEventSumw;
  TBranch  *b_genEventCount;

  string dataset = string(DataSet);
  string filetag = string(FileTag);

  TChain* chain;
  if(DO_TREE)
    chain = (TChain*) new TChain(TreeName);
  
  int Nfile = filenames.size();
  for(int i = 0; i < Nfile; i++){
    chain->Add(filenames[i].c_str());
    cout << "   Adding file " << filenames[i] << endl;
  }
    
  cout << "Setting Branch Addresses" << endl;

  bool status1 = false;
  bool status2 = false;
  if(strcmp(TreeName,"Runs") == 0 && !DO_SMSFLAG){
    if(chain->GetListOfBranches()->FindObject("genEventSumw"))
      status1 = true;
    if(chain->GetListOfBranches()->FindObject("genEventCount"))
      status2 = true;
  }
  int NEVENT = 0;

  if(status1 && status2){
    chain->SetBranchAddress("genEventSumw", &genEventSumw, &b_genEventSumw);
    chain->SetBranchAddress("genEventCount", &genEventCount, &b_genEventCount);
  }

  // add DAS count
  int NDAS = 0;
  int Nevent_tot = 0;
  NeventTool eventTool;
  std::string DAS_datasetname = "PrivateMC";
  std::string DAS_filename = "PrivateMC";
  if(!DO_PRIVATEMC){
    cout << "Adding DAS info..." << endl;
    for(int i = 0; i < Nfile; i++)
      NDAS += eventTool.EventsInDAS(filenames[i]);
    DAS_datasetname = eventTool.Get_DASdatasetname(filenames[0]);
    DAS_filename = eventTool.Get_DASfilename(filenames[0]);
    cout << "Added DAS info!" << endl;
  }
  bool passed_DAS = true;
  if(status1 && status2){
    chain->GetEntry(0);
    Nevent = genEventCount;
    Nweight = genEventSumw;
    if(!DO_PRIVATEMC && NDAS != Nevent){
      passed_DAS = false;
      Nevent = 0;
      Nweight = 0;
      NEVENT = 0;
    }
  }

  float MP = 0.;
  float MC = 0.;
  int Q_MP = 0;
  int Q_MC = 0;
  int Code = 0;
  int SMSFlag = 0;
  int PDGID;
  SMSFlagTool smsFlagTool;
  if(DO_SMSFLAG)
    smsFlagTool.BuildMap(string(SMSFlagFile));
  using EventCountKey = std::tuple<int, int, int, int>; // (Code, Q_MP, Q_MC, SMSFlag)
  std::vector<EventCountKey> masses;
  std::map<EventCountKey, double> mapNevent;
  std::map<EventCountKey, double> mapNweight;
  int maxNGEN = 0;
  double Nevent_processed = 0.; // ALL events read from the tree, regardless of prompt selection

  if(!status1 || !status2 || !passed_DAS){
    delete chain;
    chain = (TChain*) new TChain("Events");
    for(int i = 0; i < Nfile; i++)
      chain->Add(filenames[i].c_str());
    NEVENT = chain->GetEntries();
    if(NEVENT == 0) return 1;
    std::vector<LLPBranchInfo> llpBranches;
    if (DO_LLP) InitializeLLPBranches(chain, llpBranches);
    chain->SetBranchAddress("genWeight", &genWeight, &b_genWeight);
    chain->SetBranchAddress("run", &run, &b_run);
    chain->SetBranchAddress("luminosityBlock", &luminosityBlock, &b_luminosityBlock);
    
    if(string(FileTag).find("130X") != std::string::npos) // Run3
      chain->SetBranchAddress("nGenPart", &nGenPart_Run3, &b_nGenPart);
    else
      chain->SetBranchAddress("nGenPart", &nGenPart_Run2, &b_nGenPart);

    chain->SetBranchAddress("GenPart_mass", GenPart_mass, &b_GenPart_mass);
    chain->SetBranchAddress("GenPart_pdgId", GenPart_pdgId, &b_GenPart_pdgId);
    chain->SetBranchStatus("*",0);
    chain->SetBranchStatus("genWeight", 1);
    chain->SetBranchStatus("run", 1);
    chain->SetBranchStatus("luminosityBlock", 1);
    chain->SetBranchStatus("nGenPart", 1);
    chain->SetBranchStatus("GenPart_mass", 1);
    chain->SetBranchStatus("GenPart_pdgId", 1);

    if (DO_LLP) {
        for (auto& info : llpBranches)
            chain->SetBranchStatus(info.name.c_str(), 1);
    }

    const bool isRun3OrUL = (string(FileTag).find("130X") != std::string::npos ||
                             string(FileTag).find("UL") != std::string::npos);
    SMSGenModelReader genModelReader;
    if ((DO_SMS || DO_LLP) && isRun3OrUL) {
      genModelReader.Init(chain);
    }

    int checkedTree = -1;
    for(int e = 0; e < NEVENT; e++){
      int mymod = NEVENT/10;
      if(mymod < 1)
        mymod = 1;

      // On every new file, before its first event is read: stop if nGenPart of the file can
      // exceed the GenPart arrays.
      chain->LoadTree(e);
      if(chain->GetTreeNumber() != checkedTree){
        CheckNanoArrayCapacity(chain->GetTree());
        checkedTree = chain->GetTreeNumber();
      }
      chain->GetEntry(e);
      if(e%mymod == 0)
        cout << " event = " << e << " : " << NEVENT << endl;

      Nevent_processed += 1.;
      if(DO_LLP) if (!PassPromptLLPSelection(llpBranches)) continue;

      Nevent += 1.;
      Nweight += genWeight;
     
      MP = 0.;
      MC = 0.;
      int Ngen = 0;
      if(string(FileTag).find("130X") != std::string::npos) // Run3
        Ngen = nGenPart_Run3;
      else
        Ngen = nGenPart_Run2;
      if(Ngen > 400){
        cout << "weight? " << genWeight << endl;
      }
      //cout << "NGEN " << Ngen << endl;
      if(Ngen > maxNGEN)
        maxNGEN = Ngen;
      // for cascades
      int code = 0;
      bool has_Slep = false;
      bool has_Snu = false;
      bool is_left = true;
      // minus referring to charge of e or mu (not value of PDGID)
      bool is_plus = true;
      for(int i = 0; i < Ngen; i++){
        PDGID = fabs(GenPart_pdgId[i]);
        if(PDGID > 1000000 && PDGID < 3000000){
          float mass = GenPart_mass[i];
          if(PDGID == 1000022)
            MC = mass;
          else
            if(mass > MP)
              MP = mass;
        }
        // Getting 'code' for cascades
        if(DO_CASCADES && DO_SMS){
          if (abs(PDGID) % 10000 == 11 || abs(PDGID) % 10000 == 13) {
            has_Slep = true;
            if (PDGID > 0) is_plus = false;
          } 
          else if (abs(PDGID) % 10000 == 12 || abs(PDGID) % 10000 == 14) {
              has_Snu = true;
          }
          if (PDGID > 2000000) is_left = false;
        }
      } // for(int i = 0; i < Ngen; i++)
      if(DO_CASCADES && DO_SMS){
        // build code from booleans
        if(has_Slep && !has_Snu) code += 1; // SlepSlep
        if(has_Slep && has_Snu) code += 2; // SlepSnu
        if(!has_Slep && has_Snu) code += 3; // SnuSnu
        if(is_left) code += 10;
        else code += 20;
        if(is_plus) code += 100;
        else code += 200;
      }
      for(int i = 0; i < Ngen; i++){
        PDGID = abs(GenPart_pdgId[i]);
        if(PDGID > 1000000 && PDGID < 3000000){
          float mass = GenPart_mass[i];
          if(PDGID == 1000022)
            MC = mass;
          else
            if(mass > MP)
              MP = mass;
        }
      }
      if(DO_SMS || DO_LLP) {
        if(isRun3OrUL) {
          if(!genModelReader.GetQuantizedMasses(e, MP, MC, Q_MP, Q_MC))
            QuantizeMass(MP, MC, Q_MP, Q_MC);
        } else {
          QuantizeMassNearestGeV(MP, MC, Q_MP, Q_MC);
        }
      } else {
        Q_MP = 0;
        Q_MC = 0;
      }
      Code = code;
      SMSFlag = smsFlagTool.GetFlag(static_cast<int>(run), static_cast<int>(luminosityBlock));
      EventCountKey masspair = std::make_tuple(Code, Q_MP, Q_MC, SMSFlag);
      if(mapNevent.count(masspair) == 0){
        masses.push_back(masspair);
        mapNevent[masspair]  = 0.;
        mapNweight[masspair] = 0.;
      }

      mapNevent[masspair]  += 1.;
      mapNweight[masspair] += genWeight;
    }
    cout << "MAX NGEN " << maxNGEN << endl;
  }

  TFile* fout = new TFile(string(outputFileName).c_str(),"RECREATE");
  TTree* tout = (TTree*) new TTree("EventCount", "EventCount");
  fout->SetCompressionLevel(0);
  
  tout->Branch("NDAS", &NDAS);
  tout->Branch("Nevent", &Nevent);
  tout->Branch("Nweight", &Nweight);
  tout->Branch("filetag", &filetag);
  tout->Branch("dataset", &dataset);
  tout->Branch("DAS_datasetname", &DAS_datasetname);
  tout->Branch("DAS_filename", &DAS_filename);
  tout->Branch("MP", &Q_MP);
  tout->Branch("MC", &Q_MC);
  tout->Branch("Code", &Code);
  tout->Branch("SMSFlag", &SMSFlag);
  if(DO_SMS || DO_LLP || DO_SMSFLAG){
    int Nmass = masses.size();
    for(int i = 0; i < Nmass; i++){
        Nevent_tot += mapNevent[masses[i]];
    }
  }
  else Nevent_tot = Nevent;
  if(Nevent_processed == 0.) Nevent_processed = Nevent;
  passed_DAS = true;
  if(!DO_PRIVATEMC){
    if(NDAS != Nevent_processed){ 
      std::cout << "JOB FAILED DAS CHECK!" << std::endl;
      std::cout << "  NDAS: " << NDAS << std::endl;
      std::cout << "  Nevent_processed: " << Nevent_processed << std::endl;
      if(DO_LLP) std::cout << "  Nevent_tot (prompt only, sum over mass points): " << Nevent_tot << std::endl;
      passed_DAS = false;
    } else {
      std::cout << "JOB PASSED DAS CHECK!" << std::endl;
    }
  }

  if(DO_SMS || DO_LLP || DO_SMSFLAG){
    int Nmass = masses.size();
    for(int i = 0; i < Nmass; i++){
      Nweight = mapNweight[masses[i]];
      Nevent = mapNevent[masses[i]];
      NDAS = Nevent; // since we already passed DAS check above, set NDAS to Nevent for filling tree
      Code    = std::get<0>(masses[i]);
      Q_MP    = std::get<1>(masses[i]);
      Q_MC    = std::get<2>(masses[i]);
      SMSFlag = std::get<3>(masses[i]);
      tout->Fill();
    }
  } else {
    Q_MP = 0;
    Q_MC = 0;
    SMSFlag = SMSFlagBits::OK;
    tout->Fill();
  }

  fout->cd();
  tout->Write("", TObject::kOverwrite);
  TDirectory* metaDir = fout->GetDirectory("meta");
  if(!metaDir)
    metaDir = fout->mkdir("meta");
  metaDir->cd();
  TNamed param("GitCommitHash", gitHash);
  param.Write();
  fout->cd();
  fout->Close();
  std::cout << "Finished\n";
  if(passed_DAS) return 0;
  else return 1;
}
