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

    if (std::strncmp(argv[i], "--sms", 5) == 0) opts.DO_SMS = true;
    if (std::strncmp(argv[i], "--llp", 5) == 0) opts.DO_LLP = true;
    if (std::strncmp(argv[i], "--data", 6) == 0) opts.IS_DATA = true;
    if (std::strncmp(argv[i], "--fastsim", 9) == 0) opts.IS_FASTSIM = true;
    if (std::strncmp(argv[i], "--cascades", 10) == 0) opts.DO_CASCADES = true;
    if (std::strncmp(argv[i], "--privatemc", 11) == 0) opts.DO_PRIVATEMC = true;
    if (std::strncmp(argv[i], "--private", 9) == 0) opts.DO_PRIVATEMC = true;

    if (std::strncmp(argv[i], "--slim", 6) == 0) opts.DO_slim = true;
    if (std::strncmp(argv[i], "--hists", 7) == 0) opts.DO_HISTS = true;

    if (std::strncmp(argv[i], "--sys", 5) == 0) opts.DO_SYS = true;
    if (std::strncmp(argv[i], "--sysJES", 8) == 0) opts.DO_SYS_JES = true;
    if (std::strncmp(argv[i], "--sysJER", 8) == 0) opts.DO_SYS_JER = true;
    if (std::strncmp(argv[i], "--sysMET", 8) == 0) opts.DO_SYS_MET = true;
    if (std::strncmp(argv[i], "--sysMMS", 8) == 0) opts.DO_SYS_MMS = true;
    if (std::strncmp(argv[i], "--sysEES", 8) == 0) opts.DO_SYS_EES = true;

    if (std::strncmp(argv[i], "-split", 6) == 0) {
      std::sscanf(argv[i], "-split=%d,%d", &opts.ICHUNK, &opts.NCHUNK);
    }
  }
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
