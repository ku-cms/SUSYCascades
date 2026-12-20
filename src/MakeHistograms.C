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
  std::string inputFileName;
  std::string inputListName;
  std::string inputFolderName;
  std::string outputFileName;
  std::string TreeName;
  std::string DataSet;
  std::string FileTag;
  string JMEFOLD;
  string JECFILE;
  string JVMFILE;

  bool DO_FILE = false;
  bool DO_LIST = false;
  bool DO_FOLDER = false;
  bool DO_TREE = false;
  bool DO_SMS = false;
  bool DO_LLP = false;
  bool IS_FASTSIM = false;
  bool DO_CASCADES = false;
  bool DO_PRIVATEMC = false;
  bool DO_JME = false;
  bool DO_JEC = false;
  bool DO_JVM = false;

  int ICHUNK = 1;
  int NCHUNK = 1;

  if ( argc < 2 ){
    cout << "Error at Input: please specify an input file name, a list of input ROOT files and/or a folder path"; 
    cout << " and an output filename:" << endl; 
    cout << "  Example:      ./MakeHistograms.x -ifile=input.root -ofile=output.root -dataset=dataset_name -filetag=sample_tag [--sms] [--llp] [--fastsim] [--cascades] [--privateMC]"  << endl;
    
    return 1;
  }
  for (int i=0;i<argc;i++){
    if (GetArg(argv[i], "-ifile", inputFileName)) DO_FILE = true;
    if (GetArg(argv[i], "-ilist", inputListName)) DO_LIST = true;
    if (GetArg(argv[i], "-ifold", inputFolderName)) DO_FOLDER = true;
    if (GetArg(argv[i], "-tree", TreeName)) DO_TREE = true;
    GetArg(argv[i], "-ofile", outputFileName);

    GetArg(argv[i], "-dataset", DataSet);
    GetArg(argv[i], "-filetag", FileTag);
    if (GetArg(argv[i], "-jme", JMEFOLD)) DO_JME = true;
    if (GetArg(argv[i], "-jec", JECFILE)) DO_JEC = true;
    if (GetArg(argv[i], "-jvm", JVMFILE)) DO_JVM = true;
    
    if (strncmp(argv[i],"--sms",5)==0)  DO_SMS = true;
    if (strncmp(argv[i],"--llp",5)==0)  DO_LLP = true;
    if (strncmp(argv[i],"--fastsim",9)==0)  IS_FASTSIM = true;
    if (strncmp(argv[i],"--cascades",10)==0)  DO_CASCADES = true;
    if (strncmp(argv[i],"--privatemc",11)==0)  DO_PRIVATEMC = true;
    if (strncmp(argv[i],"--private",9)==0)  DO_PRIVATEMC = true;

    if (strncmp(argv[i],"-split",6)==0)  sscanf(argv[i],"-split=%d,%d", &ICHUNK, &NCHUNK);
  }

  if ((DO_JME && JMEFOLD.empty()) || (DO_JEC && JECFILE.empty()) || (DO_JVM && JVMFILE.empty())) {
    cerr << "Error: JME helper paths must not be empty" << endl;
    return 1;
  }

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
    closedir(dpdf);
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
          std::cerr << "[attempt " << attempt << "] GetEntries timed out previously; retrying with redirector: "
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
  
      if (NTOT >= 0) {
          success = true;
          if (attempt != 0)
              std::cout << "Got entries with prefix: " << redirectors[attempt] << std::endl;
          else
              std::cout << "Got entries with prefix: " << srcPrefix << std::endl;
          break;
      } else {
          std::cerr << "GetEntries() attempt " << attempt << " timed out after " << timeoutSeconds << " seconds." << std::endl;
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

  Long64_t N1, N0;
  std::visit([&](auto& nt) { nt->GetChunks(NDAS, N1, N0, ICHUNK, NCHUNK); }, ntuple);
  NDAS = N0 - N1;

  if(DO_SMS) std::visit([](auto& nt) { nt->DoSMS(); }, ntuple);
  if(DO_LLP) std::visit([](auto& nt) { nt->DoLLP(); }, ntuple);
  if(IS_FASTSIM) std::visit([](auto& nt) { nt->DoFastSim(); }, ntuple);
  if(DO_CASCADES) std::visit([](auto& nt) { nt->DoCascades(); }, ntuple);
  if(DO_PRIVATEMC) std::visit([](auto& nt) { nt->DoPrivateMC(); }, ntuple);

  std::visit([&](auto& nt) { nt->AddLabels(string(DataSet),string(FileTag),string(DAS_filename)); }, ntuple);
  std::visit([&](auto& nt) { nt->SetupBtagWP(); }, ntuple);
  if(DO_JEC) std::visit([&](auto& nt) { nt->AddJECFile(JECFILE); }, ntuple);
  if(DO_JVM) std::visit([&](auto& nt) { nt->AddJVMFile(JVMFILE); }, ntuple);
  if(DO_JME) std::visit([&](auto& nt) { nt->AddJMEFolder(JMEFOLD); }, ntuple);

  cout << "writing output with ichunk=" << ICHUNK << " nchunk=" << NCHUNK << endl;
  bool passedDASCheck = std::visit([&](auto& nt) -> bool { return nt->WriteNtuple(string(outputFileName), ICHUNK, NCHUNK, false, NDAS, string(DAS_datasetname), string(DAS_filename), true, false); }, ntuple);
  if(!passedDASCheck){
    std::cout << "JOB FAILED DAS CHECK!" << std::endl;
    return 1;
  }
  else return 0;
}
