#ifndef MakeReducedNtupleCLI_hh
#define MakeReducedNtupleCLI_hh

#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct MakeReducedNtupleArgs {
  std::string inputFileName;
  std::string inputListName;
  std::string inputFolderName;
  std::string outputFileName;
  std::string TreeName;
  std::string DataSet;
  std::string FileTag;
  std::string EventCount;
  std::string FilterEff;
  std::string JSONFile;
  std::string SMSFlagFile;
  std::string PUFOLD;
  std::string BTAGFOLD;
  std::string LEPFOLD;
  std::string JMEFOLD;
  std::string JECFILE;
  std::string JVMFILE;
  std::string METTRIGFILE;
  std::string PREFIREFILE;
  std::string XSJSONFILE;
  std::string XSCSVFILE;

  bool DO_FILE = false;
  bool DO_LIST = false;
  bool DO_FOLDER = false;
  bool DO_TREE = false;
  bool DO_SMS = false;
  bool DO_LLP = false;
  bool DO_CASCADES = false;
  bool DO_PRIVATEMC = false;
  bool DO_JSON = false;
  bool DO_SMSFLAG = false;
  bool IS_DATA = false;
  bool IS_FASTSIM = false;

  bool DO_SYS = false;
  bool DO_SYS_JES = false;
  bool DO_SYS_JES_REDUCED = false;
  bool DO_SYS_JES_FULL = false;
  bool DO_SYS_JER = false;
  bool DO_SYS_MET = false;
  bool DO_SYS_MMS = false;
  bool DO_SYS_EES = false;

  bool DO_slim = false;
  bool DO_HISTS = false;

  int ICHUNK = 1;
  int NCHUNK = 1;
};

inline bool GetArg(const char* arg, const char* key, std::string& out) {
  const size_t keyLen = std::strlen(key);
  if (std::strncmp(arg, key, keyLen) == 0 && arg[keyLen] == '=') {
    out.assign(arg + keyLen + 1);
    return true;
  }
  return false;
}

inline void ParseMakeReducedNtupleArgs(int argc, char* argv[], MakeReducedNtupleArgs& opts) {
  for (int i = 0; i < argc; i++) {
    if (GetArg(argv[i], "-ifile", opts.inputFileName)) opts.DO_FILE = true;
    if (GetArg(argv[i], "-ilist", opts.inputListName)) opts.DO_LIST = true;
    if (GetArg(argv[i], "-ifold", opts.inputFolderName)) opts.DO_FOLDER = true;
    if (GetArg(argv[i], "-tree", opts.TreeName)) opts.DO_TREE = true;
    if (GetArg(argv[i], "-json", opts.JSONFile)) opts.DO_JSON = true;
    if (GetArg(argv[i], "-smsflag", opts.SMSFlagFile)) opts.DO_SMSFLAG = true;
    GetArg(argv[i], "-ofile", opts.outputFileName);

    GetArg(argv[i], "-dataset", opts.DataSet);
    GetArg(argv[i], "-filetag", opts.FileTag);
    GetArg(argv[i], "-eventcount", opts.EventCount);
    GetArg(argv[i], "-filtereff", opts.FilterEff);
    GetArg(argv[i], "-pu", opts.PUFOLD);
    GetArg(argv[i], "-btag", opts.BTAGFOLD);
    GetArg(argv[i], "-lep", opts.LEPFOLD);
    GetArg(argv[i], "-jme", opts.JMEFOLD);
    GetArg(argv[i], "-jec", opts.JECFILE);
    GetArg(argv[i], "-jvm", opts.JVMFILE);
    GetArg(argv[i], "-metfile", opts.METTRIGFILE);
    GetArg(argv[i], "-prefirefile", opts.PREFIREFILE);
    GetArg(argv[i], "-xsjsonfile", opts.XSJSONFILE);
    GetArg(argv[i], "-xscsvfile", opts.XSCSVFILE);

    if (std::strcmp(argv[i], "--sms") == 0) opts.DO_SMS = true;
    if (std::strcmp(argv[i], "--llp") == 0) opts.DO_LLP = true;
    if (std::strcmp(argv[i], "--data") == 0) opts.IS_DATA = true;
    if (std::strcmp(argv[i], "--fastsim") == 0) opts.IS_FASTSIM = true;
    if (std::strcmp(argv[i], "--cascades") == 0) opts.DO_CASCADES = true;
    if (std::strcmp(argv[i], "--privatemc") == 0) opts.DO_PRIVATEMC = true;
    if (std::strcmp(argv[i], "--privateMC") == 0) opts.DO_PRIVATEMC = true;
    if (std::strcmp(argv[i], "--private") == 0) opts.DO_PRIVATEMC = true;

    if (std::strcmp(argv[i], "--slim") == 0) opts.DO_slim = true;
    if (std::strcmp(argv[i], "--hists") == 0) opts.DO_HISTS = true;

    if (std::strcmp(argv[i], "--sys") == 0) opts.DO_SYS = true;
    if (std::strcmp(argv[i], "--sysJES") == 0) opts.DO_SYS_JES = true;
    if (std::strcmp(argv[i], "--JESreduced") == 0) opts.DO_SYS_JES_REDUCED = true;
    if (std::strcmp(argv[i], "--JESfull") == 0) opts.DO_SYS_JES_FULL = true;
    if (std::strcmp(argv[i], "--sysJER") == 0) opts.DO_SYS_JER = true;
    if (std::strcmp(argv[i], "--sysMET") == 0) opts.DO_SYS_MET = true;
    if (std::strcmp(argv[i], "--sysMMS") == 0) opts.DO_SYS_MMS = true;
    if (std::strcmp(argv[i], "--sysEES") == 0) opts.DO_SYS_EES = true;

    if (std::strncmp(argv[i], "-split", 6) == 0) {
      std::sscanf(argv[i], "-split=%d,%d", &opts.ICHUNK, &opts.NCHUNK);
    }
  }
}

inline bool ValidateMakeReducedNtupleArgs(const MakeReducedNtupleArgs& opts, std::string& errorMsg) {
  if (opts.DO_SYS_JES_REDUCED && opts.DO_SYS_JES_FULL) {
    errorMsg = "ERROR: --JESreduced and --JESfull are mutually exclusive; specify at most one.";
    return false;
  }
  if ((opts.DO_SYS_JES_REDUCED || opts.DO_SYS_JES_FULL) && !opts.DO_SYS) {
    errorMsg = "ERROR: --JESreduced and --JESfull require --sys to be specified.";
    return false;
  }
  errorMsg.clear();
  return true;
}

inline void ReadFileList(const std::string& inputListName, std::vector<std::string>& filenames) {
  std::ifstream inputFile(inputListName);
  std::string line;
  while (std::getline(inputFile, line)) {
    if (line.find('#') != std::string::npos) continue;
    std::istringstream iss(line);
    std::string rootFile;
    if (iss >> rootFile) {
      filenames.push_back(rootFile);
    }
  }
}

#endif
