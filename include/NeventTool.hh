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
#include <memory>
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

// Fast lazy reader for exact Higgsino SMS mass points from GenModel_SMS_Higgsino_* branches.
// Uses a 1-branch fast-path cache (98-99.9% hit rate within lumis) so only the active branch
// is read on each event, avoiding float16 GenPart_mass rounding and Breit-Wigner smearing.
class SMSGenModelReader {
public:
    struct Entry {
        TBranch* branch = nullptr;
        int Q_MP = 0;
        int Q_MC = 0;
    };

    bool Init(TTree* tree) {
        m_tree = tree;
        m_treeNum = -1;
        m_lastIdx = -1;
        m_entries.clear();
        m_vals.reset();
        if (!m_tree) return false;
        if (m_tree->LoadTree(0) < 0) return false;
        return RefreshBranches();
    }

    bool HasBranches() const { return !m_entries.empty(); }

    bool GetQuantizedMasses(Long64_t entry, float hint_MP, float hint_MC, int& Q_MP, int& Q_MC) {
        if (!m_tree) return false;
        Long64_t localEntry = m_tree->LoadTree(entry);
        if (localEntry < 0) return false;
        const int curTreeNum = m_tree->GetTreeNumber();
        if (curTreeNum != m_treeNum) {
            if (!RefreshBranches()) return false;
        }
        const int n = static_cast<int>(m_entries.size());
        if (n == 0) return false;

        auto tryIdx = [&](int idx) -> bool {
            m_vals[idx] = false;
            TBranch* br = m_entries[idx].branch;
            br->SetStatus(1);
            br->GetEntry(localEntry);
            br->SetStatus(0);
            if (m_vals[idx]) {
                m_lastIdx = idx;
                Q_MP = m_entries[idx].Q_MP;
                Q_MC = m_entries[idx].Q_MC;
                return true;
            }
            return false;
        };

        // 1. Fast path: check last active branch first (98-99.9% hit rate within lumis)
        if (m_lastIdx >= 0 && m_lastIdx < n && tryIdx(m_lastIdx)) {
            return true;
        }

        // 2. Hint-guided path: check the 1-4 branches nearest (hint_MP, hint_MC) first
        //    so lumi transitions touch ~1 branch over XRootD instead of scanning all ~390.
        if (hint_MP > 0.f || hint_MC > 0.f) {
            std::vector<std::pair<float, int>> near;
            near.reserve(8);
            for (int i = 0; i < n; ++i) {
                if (i == m_lastIdx) continue;
                const float dmp = m_entries[i].Q_MP * 0.01f - hint_MP;
                const float dmc = m_entries[i].Q_MC * 0.01f - hint_MC;
                if (std::fabs(dmp) <= 6.f && std::fabs(dmc) <= 6.f) {
                    near.emplace_back(dmp * dmp + dmc * dmc, i);
                }
            }
            std::sort(near.begin(), near.end());
            for (const auto& kv : near) {
                if (tryIdx(kv.second)) return true;
            }
        }

        // 3. Safety fallback: scan remaining branches if hint did not match
        for (int i = 0; i < n; ++i) {
            if (i == m_lastIdx) continue;
            if (hint_MP > 0.f || hint_MC > 0.f) {
                const float dmp = m_entries[i].Q_MP * 0.01f - hint_MP;
                const float dmc = m_entries[i].Q_MC * 0.01f - hint_MC;
                if (std::fabs(dmp) <= 6.f && std::fabs(dmc) <= 6.f) continue; // already tried
            }
            if (tryIdx(i)) return true;
        }
        return false;
    }

    bool GetQuantizedMasses(Long64_t entry, int& Q_MP, int& Q_MC) {
        return GetQuantizedMasses(entry, 0.f, 0.f, Q_MP, Q_MC);
    }

private:
    bool RefreshBranches() {
        m_entries.clear();
        m_vals.reset();
        m_lastIdx = -1;
        if (!m_tree) return false;
        TTree* curTree = m_tree->GetTree();
        if (!curTree) return false;
        m_treeNum = m_tree->GetTreeNumber();

        static const std::regex re(
            R"(GenModel_SMS_Higgsino_.*_mN2([0-9]+(?:p[0-9]+)?)(?:_mC1[0-9]+(?:p[0-9]+)?)?_mN1([0-9]+(?:p[0-9]+)?)(?:_ctau([0-9]+(?:p[0-9]+)?))?)"
        );
        auto parseMass = [](std::string s) -> int {
            std::replace(s.begin(), s.end(), 'p', '.');
            return QuantizeMass(std::stof(s));
        };

        TObjArray* branchList = curTree->GetListOfBranches();
        if (!branchList) return false;
        const int nBranches = branchList->GetEntries();
        for (int i = 0; i < nBranches; ++i) {
            auto* br = dynamic_cast<TBranch*>(branchList->At(i));
            if (!br) continue;
            const std::string name = br->GetName();
            if (name.rfind("GenModel_SMS_Higgsino_", 0) != 0) continue;
            std::smatch match;
            if (!std::regex_match(name, match, re)) continue;
            Entry e;
            e.branch = br;
            e.Q_MP = parseMass(match[1].str());
            e.Q_MC = parseMass(match[2].str());
            m_entries.push_back(e);
        }

        if (m_entries.empty()) return false;
        m_vals.reset(new Bool_t[m_entries.size()]);
        for (size_t i = 0; i < m_entries.size(); ++i) {
            m_vals[i] = false;
            m_entries[i].branch->SetStatus(1);
            curTree->SetBranchAddress(m_entries[i].branch->GetName(), &m_vals[i]);
            m_entries[i].branch->SetStatus(0);
        }
        return true;
    }

    TTree* m_tree = nullptr;
    int m_treeNum = -1;
    int m_lastIdx = -1;
    std::vector<Entry> m_entries;
    std::unique_ptr<Bool_t[]> m_vals;
};

// Snap the parent mass and mass splitting to the generated SMS grid, then
// encode both masses in centi-GeV.
inline void QuantizeMass(const float& MP, const float& MC, int& Q_MP, int& Q_MC)
{
    static const std::vector<float> allowed_DMs = {0.3, 0.4, 0.5, 0.6, 0.75, 0.8, 1, 1.5, 2, 2.5, 3, 3.75, 5, 6, 7.5,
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
