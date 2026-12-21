// C++ includes
#include <iostream>
#include <fstream>
#include <sstream>
#include <ostream>
#include <istream>
#include <stdio.h>
#include <dirent.h>
#include <vector>
#include <variant>
#include <memory>

// ROOT includes
#include <TROOT.h>
#include <TFile.h>
#include <TTree.h>
#include <TChain.h>
#include <TList.h>
#include <TLeafElement.h>
#include <TLorentzVector.h>

#include "ReducedNtuple.hh"
#include "SUSYNANOBase.hh"
#include "NANOULBase.hh"
#include "NANORun3.hh"
#include "MakeReducedNtupleCLI.hh"

using namespace std;
using std::vector;

/// Main function that runs the analysis algorithm on the
/// specified input files
int main(int argc, char* argv[]) {

  /// Gets the list of input files and chains
  /// them into a single TChain
  if ( argc < 2 ){
    cout << "Error at Input: please specify an input file name, a list of input ROOT files and/or a folder path"; 
    cout << " and an output filename:" << endl; 
    cout << "  Example:      ./MakeReducedNtuple_NANO.x -ifile=input.root -ofile=output.root -dataset=dataset_name -filetag=sample_tag"  << endl;
    cout << "  Example:      ./MakeReducedNtuple_NANO.x -ilist=input.list -ofile=output.root -dataset=dataset_name -filetag=sample_tag"  << endl;
    cout << "  Example:      ./MakeReducedNtuple_NANO.x -ifold=folder_path -ofile=output.root -dataset=dataset_name -filetag=sample_tag -tree=treename -eventcount=event_count --sms [--sys [--JESreduced|--JESfull]]" << endl;
    
    return 1;
  }

  MakeReducedNtupleArgs opts;
  ParseMakeReducedNtupleArgs(argc, argv, opts);

  std::string cliErr;
  if (!ValidateMakeReducedNtupleArgs(opts, cliErr)) {
    std::cerr << cliErr << std::endl;
    return 1;
  }

  const std::string& inputFileName   = opts.inputFileName;
  const std::string& inputListName   = opts.inputListName;
  const std::string& inputFolderName = opts.inputFolderName;
  const std::string& outputFileName  = opts.outputFileName;
  const std::string& TreeName        = opts.TreeName;
  const std::string& DataSet         = opts.DataSet;
  const std::string& FileTag         = opts.FileTag;
  const std::string& EventCount      = opts.EventCount;
  const std::string& FilterEff       = opts.FilterEff;
  const std::string& JSONFile        = opts.JSONFile;
  const std::string& SMSFlagFile     = opts.SMSFlagFile;
  const std::string& PUFOLD          = opts.PUFOLD;
  const std::string& BTAGFOLD        = opts.BTAGFOLD;
  const std::string& LEPFOLD         = opts.LEPFOLD;
  const std::string& JMEFOLD         = opts.JMEFOLD;
  const std::string& JECFILE         = opts.JECFILE;
  const std::string& JVMFILE         = opts.JVMFILE;
  const std::string& METTRIGFILE     = opts.METTRIGFILE;
  const std::string& PREFIREFILE     = opts.PREFIREFILE;
  const std::string& XSJSONFILE      = opts.XSJSONFILE;
  const std::string& XSCSVFILE       = opts.XSCSVFILE;

  bool DO_FILE      = opts.DO_FILE;
  bool DO_LIST      = opts.DO_LIST;
  bool DO_FOLDER    = opts.DO_FOLDER;
  bool DO_TREE      = opts.DO_TREE;
  bool DO_SMS       = opts.DO_SMS;
  bool DO_LLP       = opts.DO_LLP;
  bool DO_CASCADES  = opts.DO_CASCADES;
  bool DO_PRIVATEMC = opts.DO_PRIVATEMC;
  bool DO_JSON      = opts.DO_JSON;
  bool DO_SMSFLAG   = opts.DO_SMSFLAG;
  bool IS_DATA      = opts.IS_DATA;
  bool IS_FASTSIM   = opts.IS_FASTSIM;

  bool DO_SYS             = opts.DO_SYS;
  bool DO_SYS_JES         = opts.DO_SYS_JES;
  bool DO_SYS_JES_REDUCED = opts.DO_SYS_JES_REDUCED;
  bool DO_SYS_JES_FULL    = opts.DO_SYS_JES_FULL;
  bool DO_SYS_JER         = opts.DO_SYS_JER;
  bool DO_SYS_MET = opts.DO_SYS_MET;
  bool DO_SYS_MMS = opts.DO_SYS_MMS;
  bool DO_SYS_EES = opts.DO_SYS_EES;

  bool DO_slim  = opts.DO_slim;
  bool DO_HISTS = opts.DO_HISTS;

  int ICHUNK = opts.ICHUNK;
  int NCHUNK = opts.NCHUNK;

  gROOT->ProcessLine("#include <vector>");

  vector<string> filenames;

  if(DO_FOLDER){
    DIR *dpdf;
    struct dirent *epdf;
    dpdf = opendir(inputFolderName.c_str());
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
    ReadFileList(inputListName, filenames);
  }

  if(DO_FILE){
    filenames.push_back(inputFileName);
  }

  TChain* chain;
  if(DO_TREE)
    chain = (TChain*) new TChain(TreeName.c_str());
  else
    chain = (TChain*) new TChain("Events");
  
  // add DAS count
  int NDAS = 0;
  std::string DAS_datasetname = "PrivateMC";
  std::string DAS_filename = "PrivateMC";
  NeventTool eventTool;
  int Nfile = filenames.size();
  for(int i = 0; i < Nfile; i++){
    chain->Add(filenames[i].c_str());
    if(!DO_PRIVATEMC) NDAS += eventTool.EventsInDAS(filenames[i]);
    cout << "   Added file " << filenames[i] << endl;
  }
  if(!DO_PRIVATEMC) {
    if(NDAS == 0) return 1; // will try to resubmit job
    DAS_datasetname = eventTool.Get_DASdatasetname(filenames[0]);
    DAS_filename = eventTool.Get_DASfilename(filenames[0]);
  }

  std::cout << "Testing if input files are accessible" << std::endl;
  
  // configure redirectors to try: first entry = "" means "use filenames as-is (no replacement)"
  // subsequent entries are replacements for the known srcPrefix
  const std::string srcPrefix = "root://cmsxrootd.fnal.gov/";
  std::vector<std::string> redirectors = {
      "", // attempt 0: original redirector
      "root://cmsxrootd.fnal.gov/",
      "davs://xrootd-local.unl.edu:1094/", // T2_US_Nebraska
      "root://cmsdcadisk.fnal.gov:1094//dcache/uscmsdisk/", // T1_US_FNAL_DISK
      "davs://k8s-redir-stageout.ultralight.org:1094/", // T2_US_Caltech
      "davs://cmsxrootd.hep.wisc.edu:1094", // T2_US_Wisconsin
      "davs://gfe02.grid.hep.ph.ic.ac.uk:2880/pnfs/hep.ph.ic.ac.uk/data/cms", // T2_UK_London_IC
      "davs://webdav.sprace.org.br:2880", // T2_BR_SPRACE
  };
  
  bool success = false;
  Long64_t NTOT = -1;
  int timeoutSeconds = 60;
  
  // save previous ROOT error level and then set to kFatal during GetEntries
  int prevErrLevel = gErrorIgnoreLevel;
  
  for (size_t attempt = 0; attempt < redirectors.size(); ++attempt) {
      if (attempt == 0) {
          // reuse the chain that was built during the DAS loop above
      } else {
          std::cout << "[attempt " << attempt << "] GetEntries timed out previously; retrying with redirector: "
                    << redirectors[attempt] << std::endl;
          // delete old chain and rebuild with the new redirector
          if (chain) {
              delete chain;
              chain = nullptr;
          }
          chain = buildChain(filenames, srcPrefix, redirectors[attempt], TreeName.c_str(), DO_TREE);
      }
  
      // try GetEntries with timeout
      NTOT = tryGetEntriesSubproc(chain, timeoutSeconds);
  
      if (NTOT > 0 || filenames.empty()) {
          success = true;
          if (attempt != 0)
              std::cout << "Got entries with prefix: " << redirectors[attempt] << std::endl;
          else
              std::cout << "Got entries with prefix: " << srcPrefix << std::endl;
          break;
      } else {
          std::cout << "GetEntries() attempt " << attempt << " timed out after " << timeoutSeconds << " seconds." << std::endl;
          // loop continues to next redirector
      }
  }
  
  if (!success) {
      std::cerr << "All redirector attempts failed. Exiting with failure (return 1)." << std::endl;
      // cleanup chain pointer
      if (chain) { delete chain; chain = nullptr; }
      return 1;
  }

  using NtupleVariant = std::variant<std::unique_ptr<ReducedNtuple<SUSYNANOBase>>, std::unique_ptr<ReducedNtuple<NANOULBase>>, std::unique_ptr<ReducedNtuple<NANORun3>>>;
  NtupleVariant ntuple;
  if(string(FileTag).find("130X") != std::string::npos){ cout << "Using Run3 base" << endl; ntuple = std::make_unique<ReducedNtuple<NANORun3>>(chain); }
  else if(string(FileTag).find("UL") != std::string::npos){ cout << "Using UL base" << endl; ntuple = std::make_unique<ReducedNtuple<NANOULBase>>(chain); }
  else { cout << "Using Run2 base" << endl; ntuple = std::make_unique<ReducedNtuple<SUSYNANOBase>>(chain); }

  Long64_t N1 = 0, N0 = 0;
  std::visit([&](auto& nt) { nt->GetChunks(NDAS, N1, N0, ICHUNK, NCHUNK); }, ntuple);
  NDAS = N0 - N1;

  if(DO_SMS) std::visit([](auto& nt) { nt->DoSMS(); }, ntuple);
  if(DO_LLP) std::visit([](auto& nt) { nt->DoLLP(); }, ntuple);
  if(IS_DATA) std::visit([](auto& nt) { nt->DoData(); }, ntuple);
  if(IS_FASTSIM) std::visit([](auto& nt) { nt->DoFastSim(); }, ntuple);
  if(DO_CASCADES) std::visit([](auto& nt) { nt->DoCascades(); }, ntuple);
  if(DO_PRIVATEMC) std::visit([](auto& nt) { nt->DoPrivateMC(); }, ntuple);

  std::visit([&](auto& nt) { nt->AddLabels(string(DataSet),string(FileTag),string(DAS_filename)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddEventCountFile(string(EventCount)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddFilterEffFile(string(FilterEff)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddPUFolder(string(PUFOLD)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddBtagFolder(string(BTAGFOLD)); }, ntuple);
  std::visit([&](auto& nt) { nt->SetupBtagWP(); }, ntuple);
  std::visit([&](auto& nt) { nt->AddLepFolder(string(LEPFOLD)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddJECFile(string(JECFILE)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddJVMFile(string(JVMFILE)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddJMEFolder(string(JMEFOLD)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddMETTriggerFile(string(METTRIGFILE)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddPrefireFile(string(PREFIREFILE)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddXSecJSON(string(XSJSONFILE)); }, ntuple);
  std::visit([&](auto& nt) { nt->AddHiggsinoXsecFile(string(XSCSVFILE)); }, ntuple);
  #ifdef _CMSSW_
  if(!DO_SMS && !IS_DATA && !DO_CASCADES)
    std::visit([](auto& nt) { nt->AddLHAPDF(); }, ntuple);
  #endif

  if(DO_SYS)
    std::visit([](auto& nt) { nt->AddSystematics(); }, ntuple);
  if(!IS_DATA){
    if(DO_SYS_JES_REDUCED)
      std::visit([](auto& nt) { nt->AddJESReducedSystematics(); }, ntuple);
    if(DO_SYS_JES_FULL)
      std::visit([](auto& nt) { nt->AddJESFullSystematics(); }, ntuple);
  }
  if(DO_SYS_JES)
    std::visit([](auto& nt) { nt->AddJESSystematics(); }, ntuple);
  if(DO_SYS_JER)
    std::visit([](auto& nt) { nt->AddJERSystematics(); }, ntuple);
  if(DO_SYS_MET)
    std::visit([](auto& nt) { nt->AddMETSystematics(); }, ntuple);
  if(DO_SYS_EES)
    std::visit([](auto& nt) { nt->AddEESSystematics(); }, ntuple);
  if(DO_SYS_MMS)
    std::visit([](auto& nt) { nt->AddMMSSystematics(); }, ntuple);
  
  if(DO_JSON)
    std::visit([&](auto& nt) { nt->AddJSONFile(string(JSONFile)); }, ntuple);
  if(DO_SMSFLAG)
    std::visit([&](auto& nt) { nt->AddSMSFlagFile(string(SMSFlagFile)); }, ntuple);

  cout << "writing output with ichunk=" << ICHUNK << " nchunk=" << NCHUNK << endl;
  bool passedDASCheck = std::visit([&](auto& nt) -> bool { return nt->WriteNtuple(string(outputFileName), ICHUNK, NCHUNK, DO_slim, NDAS, string(DAS_datasetname), string(DAS_filename), DO_HISTS, true); }, ntuple);
  if(!passedDASCheck) return 1;
  else return 0;

}
