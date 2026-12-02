#ifndef NeventTool_h
#define NeventTool_h

#include <iostream>
#include <string>
#include <fstream>
#include <map>
#include <future>
#include <chrono>
#include <thread>
#include <vector>
#include <cmath>
#include <unistd.h>     // fork, pipe, read, write, close
#include <sys/wait.h>   // waitpid
#include <signal.h>     // kill
#include <sys/select.h> // select()

#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include "TChain.h"
#include "TError.h"

bool check_dataset_file(std::string dataset_name);
std::string get_str_between_two_str(const std::string &s, const std::string &start_delim, const std::string &stop_delim);

class NeventTool {

public:
  NeventTool();
  virtual ~NeventTool();

  void BuildMap(const std::string& rootfile);
  void BuildFilterEffMap(const std::string& rootfile);

  double GetNevent_BKG(const std::string& dataset, const std::string& filetag) const;
  double GetNevent_Cascades(const std::string& dataset, const std::string& filetag) const;
  double GetNevent_SMS(const std::string& dataset, const std::string& filetag, int MP, int MC) const;
  double GetNevent_SMS_code(const std::string& dataset, const std::string& filetag, int MP, int MC, int Code) const;
  double GetNweight_BKG(const std::string& dataset, const std::string& filetag) const;
  double GetNweight_Cascades(const std::string& dataset, const std::string& filetag) const;
  double GetNweight_SMS(const std::string& dataset, const std::string& filetag, int MP, int MC) const;
  double GetNweight_SMS_code(const std::string& dataset, const std::string& filetag, int MP, int MC, int Code) const;
  double GetFilterEff(const std::string& dataset, const std::string& filetag, int lumiblock = -1) const;

  bool DatasetIsFastSim(const std::string& infile);
  int EventsInDAS(const std::string& u_file = "");
  std::string Get_DASdatasetname(const std::string& u_file);
  std::string Get_DASfilename(const std::string& u_file);

private:
  static std::map<std::pair<std::string,std::string>,double> m_Label2Nevent_BKG;
  static std::map<std::pair<std::string,std::string>,double> InitMap_Nevent_BKG();
  static std::map<std::pair<std::string,std::string>,double> m_Label2Nweight_BKG;
  static std::map<std::pair<std::string,std::string>,double> InitMap_Nweight_BKG();
  static std::map<std::pair<std::string,std::string>,double> m_Label2Nevent_Cascades;
  static std::map<std::pair<std::string,std::string>,double> InitMap_Nevent_Cascades();
  static std::map<std::pair<std::string,std::string>,double> m_Label2Nweight_Cascades;
  static std::map<std::pair<std::string,std::string>,double> InitMap_Nweight_Cascades();
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,int>,double> > m_Label2Nevent_SMS;
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,int>,double> > InitMap_Nevent_SMS();
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,int>,double> > m_Label2Nweight_SMS;
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,int>,double> > InitMap_Nweight_SMS();
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,std::pair<int,int>>,double>> m_Label2Nevent_SMS_code;
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,std::pair<int,int>>,double>> InitMap_Nevent_SMS_code();
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,std::pair<int,int>>,double>> m_Label2Nweight_SMS_code;
  static std::map<std::pair<std::string,std::string>,std::map<std::pair<int,std::pair<int,int>>,double>> InitMap_Nweight_SMS_code();

  static std::map<std::string,std::map<int,double> > InitMap_FilterEff();
  static std::map<std::string,std::map<int,double> > m_Label2FilterEff;

  std::string m_RootFile;
  TFile* m_File;
  TTree* m_Tree;
  std::string m_RootFile_FE;
  TFile* m_File_FE;
  TTree* m_Tree_FE;

  int m_lumiblock;
  double m_efficiency;
  
  double m_Nevent;
  int m_NDAS;
  double m_Nweight;
  std::string* m_dataset;
  std::string* m_filetag;
  int m_MP;
  int m_MC;
  int m_Code;
  TBranch* b_m_lumiblock;  
  TBranch* b_m_efficiency; 
  TBranch* b_m_NDAS;  
  TBranch* b_m_Nevent;  
  TBranch* b_m_Nweight; 
  TBranch* b_m_dataset;
  TBranch* b_m_filetag;
  TBranch* b_m_MP;
  TBranch* b_m_MC;
  TBranch* b_m_Code;

  void Initialize_BKG(const std::string& dataset, const std::string& filetag) const;
  void Initialize_Cascades(const std::string& dataset, const std::string& filetag) const;
  void Initialize_SMS(const std::string& dataset, const std::string& filetag) const;
  void Initialize_SMS_code(const std::string& dataset, const std::string& filetag) const;
  void Initialize_FE(const std::string& dataset, const std::string& filetag) const;
  
};

// Helper: build a new TChain and add files, optionally replacing a src prefix with dstPrefix.
inline TChain* buildChain(const std::vector<std::string>& filenames,
                          const std::string& srcPrefix,
                          const std::string& dstPrefix,
                          const char* treeName,
                          bool useTree)
{
    TChain* tmp = nullptr;
    if (useTree) tmp = new TChain(treeName);
    else tmp = new TChain("Events");

    for (const auto& f : filenames) {
        std::string fname = f;
        if (!dstPrefix.empty() && !srcPrefix.empty()) {
            auto pos = fname.find(srcPrefix);
            if (pos != std::string::npos) {
                fname.replace(pos, srcPrefix.size(), dstPrefix);
            }
        }
        tmp->Add(fname.c_str());
        std::cout << "   Added file " << fname << std::endl;
    }
    return tmp;
}

// Helper: run chain->GetEntries() in a subprocess with timeout (seconds).
// Returns -1 on timeout or error, otherwise the entry count.
inline Long64_t tryGetEntriesSubproc(TChain* chain, int timeoutSeconds = 60)
{
    int prevErrLevel = gErrorIgnoreLevel;
    gErrorIgnoreLevel = kFatal;

    int pipefd[2];
    if (pipe(pipefd) != 0) {
        perror("pipe");
        gErrorIgnoreLevel = prevErrLevel;
        return -1;
    }

    pid_t pid = fork();
    if (pid < 0) {
        perror("fork");
        gErrorIgnoreLevel = prevErrLevel;
        return -1;
    }

    if (pid == 0) {
        // Child process
        close(pipefd[0]); // close read end
        Long64_t entries = chain->GetEntries();
        if (write(pipefd[1], &entries, sizeof(entries)) < 0) {
            // ignore write error
        }
        close(pipefd[1]);
        _exit(0);
    }

    // Parent process
    close(pipefd[1]); // close write end
    Long64_t result = -1;

    fd_set set;
    FD_ZERO(&set);
    FD_SET(pipefd[0], &set);

    struct timeval tv;
    tv.tv_sec = timeoutSeconds;
    tv.tv_usec = 0;

    int rv = select(pipefd[0] + 1, &set, nullptr, nullptr, &tv);
    if (rv > 0) {
        ssize_t nread = read(pipefd[0], &result, sizeof(result));
        if (nread != sizeof(result)) {
            result = -1;
        }
        int status = 0;
        waitpid(pid, &status, 0);
    } else {
        // timeout or error
        kill(pid, SIGKILL);
        int status = 0;
        waitpid(pid, &status, 0);
        result = -1;
    }

    close(pipefd[0]);
    gErrorIgnoreLevel = prevErrLevel;
    return result;
}

// Extra helpers for LLPs

#include <regex>
#include <algorithm>

struct LLPBranchInfo {
  std::string name;
  bool value;
  int MP;
  int MC;
  int ctau;
};

inline bool ParseLLPBranchName(const std::string& name,
                        int& MP,
                        int& MC,
                        int& ctau)
{
    // Example:
    // GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p00

    static const std::regex re(
        R"(GenModel_.*_higgsino_mN2([0-9]+(?:p[0-9]+)?)_mN1([0-9]+(?:p[0-9]+)?)_ctau([0-9]+(?:p[0-9]+)?))"
    );

    std::smatch match;
    if (!std::regex_match(name, match, re))
        return false;

    auto convert = [](std::string s) -> int {
        std::replace(s.begin(), s.end(), 'p', '.');
        return std::stoi(s);
    };

    MP  = convert(match[1]);
    MC  = convert(match[2]);
    ctau = convert(match[3]);

    return true;
}

inline bool InitializeLLPBranches(TTree* tree,
                           std::vector<LLPBranchInfo>& branches)
{
    branches.clear();

    if (!tree)
        return false;

    TObjArray* branchList = tree->GetListOfBranches();
    branches.reserve(branchList->GetEntries());

    for (int i = 0; i < branchList->GetEntries(); ++i) {
        auto* branch = dynamic_cast<TBranch*>(branchList->At(i));
        if (!branch)
            continue;
        LLPBranchInfo info;
        if (!ParseLLPBranchName(branch->GetName(),info.MP,info.MC,info.ctau))
            continue;
        // Only keep prompt samples
        if (info.ctau != 0.f)
            continue;

        info.name = branch->GetName();
        info.value = false;
        branches.push_back(info);
        tree->SetBranchAddress(branches.back().name.c_str(), &branches.back().value);
    }

    return !branches.empty();
}
inline bool PassPromptLLPSelection(
    const std::vector<LLPBranchInfo>& branches)
{
    for (const auto& info : branches) {
        if (info.value)
            return true;
    }
    return false;
}

// Pack a mass in GeV as centi-GeV.
inline int QuantizeMass(const float& massGeV)
{
    return static_cast<int>(std::lround(massGeV * 100.f));
}

// Snap the parent mass and mass splitting to the generated SMS grid, then
// encode both masses in centi-GeV.
inline void QuantizeMass(const float& MP, const float& MC, int& Q_MP, int& Q_MC)
{
    static const std::vector<float> allowed_DMs = {0.3, 0.4, 0.5, 0.6, 0.75, 0.8, 1, 1.5, 2, 2.5, 3, 3.75, 5, 7.5,
        10, 12.5, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100, 110, 120, 140
    };
    const float snapped_MP = int((MP + 12.5f) / 25.f) * 25.f;
    const float dm = MP - MC;

    // Find closest allowed DM
    float closest_DM = allowed_DMs[0];
    float closest_diff = std::fabs(dm - closest_DM);
    for (size_t i = 1; i < allowed_DMs.size(); i++) {
        const float diff = std::fabs(dm - allowed_DMs[i]);
        if (diff < closest_diff) {
            closest_DM = allowed_DMs[i];
            closest_diff = diff;
        }
    }

    Q_MP = QuantizeMass(snapped_MP);
    Q_MC = QuantizeMass(snapped_MP - closest_DM);
}

#endif
