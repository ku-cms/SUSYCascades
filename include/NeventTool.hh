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

  mutable std::map<std::string, long long> m_FEFallbackCount;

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
  double ctau;
};

inline bool ParseLLPBranchName(const std::string& name,
                        int& MP,
                        int& MC,
                        double& ctau)
{
    // Example:
    // GenModel_SMS_N2C1_higgsino_mN2250_mN1249p20_ctau0p00

    static const std::regex re(
        R"(GenModel_.*_higgsino_mN2([0-9]+(?:p[0-9]+)?)_mN1([0-9]+(?:p[0-9]+)?)_ctau([0-9]+(?:p[0-9]+)?))"
    );

    std::smatch match;
    if (!std::regex_match(name, match, re))
        return false;

    auto convert = [](std::string s) -> double {
        std::replace(s.begin(), s.end(), 'p', '.');
        return std::stod(s);
    };

    MP   = static_cast<int>(convert(match[1]));
    MC   = static_cast<int>(convert(match[2]));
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
        if (info.ctau != 0.0)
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

// Nearest-GeV rounding encoded in centi-GeV (for legacy 102X / SUSYNANOBase SMS samples).
inline void QuantizeMassNearestGeV(const float& MP, const float& MC, int& Q_MP, int& Q_MC)
{
    Q_MP = static_cast<int>(std::lround(MP)) * 100;
    Q_MC = static_cast<int>(std::lround(MC)) * 100;
}

// Snap the parent mass and mass splitting to the generated SMS grid, then
// encode both masses in centi-GeV. (Fallback for Run3/UL files without GenModel_* branches.)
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

// Fast lazy reader for exact SMS mass points from GenModel_* branches in NANORun3 and NANOULBase.
// Supports:
//   - Higgsino Run3 & UL LLP: GenModel_SMS_*_mN2<MP>[_mC1<MC1>]_mN1<MC>[_ctau<CT>]
//   - Tagged parent+LSP:      GenModel_*_(mN2|mC1|mNLSP|mStop|mSbottom|mGluino|mSquark|mSlep)_<MP>_(mN1|mLSP)_<MC>
//   - Model_MP_MC suffix:     GenModel_<Model>_<MP>_<MC> (e.g. TChiWWpm_350_349, TChiWZ_ZToLL_500_460, T2tt_..._400_390)
// Uses a 1-branch fast-path cache (98-99.9% hit rate within lumis) + hint-guided lumi-transition lookup.
// Respects pre-bound branches (e.g. InitializeLLPBranches) without overwriting addresses or branch status.
class SMSGenModelReader {
public:
    struct Entry {
        TBranch* branch = nullptr;
        const bool* extVal = nullptr; // non-null if branch was already bound externally (e.g. LLP)
        int Q_MP = 0;
        int Q_MC = 0;
    };

    bool Init(TTree* tree) {
        m_tree = tree;
        m_treeNum = -1;
        m_lastIdx = -1;
        m_hasFractionalBranches = false;
        m_entries.clear();
        m_vals.reset();
        if (!m_tree) return false;
        if (m_tree->LoadTree(0) < 0) return false;
        return RefreshBranches();
    }

    bool HasBranches() const { return !m_entries.empty(); }

    static bool ParseGenModelBranchName(const std::string& name, int& Q_MP, int& Q_MC, bool& hasFrac) {
        if (name.rfind("GenModel_", 0) != 0) return false;

        // Pattern 1: Higgsino Run3 & UL LLP (e.g. GenModel_SMS_Higgsino_N2C1_mN2203p75_mC1200_mN1196p25_ctau0p00,
        //            GenModel_SMS_N2C1_higgsino_mN2475_mN1445p00_ctau100p00)
        static const std::regex re_higgsino(
            R"(^GenModel_.*_mN2_?([0-9]+(?:p[0-9]+)?)(?:_mC1_?[0-9]+(?:p[0-9]+)?)?_mN1_?([0-9]+(?:p[0-9]+)?)(?:_ctau_?[0-9]+(?:p[0-9]+)?)?$)",
            std::regex::icase
        );
        // Pattern 2: Tagged parent + LSP (e.g. GenModel_TChiWWpm_UL_mC1_225_mLSP_212,
        //            GenModel_TChiWZ_mn2_500_mlsp_490, GenModel_TSlepSlep_mnlsp_350_mlsp_325)
        static const std::regex re_tagged(
            R"(^GenModel_.*_(?:mN2|mC1|mNLSP|mStop|mSbottom|mGluino|mSquark|mSlep)_?([0-9]+(?:p[0-9]+)?)_(?:mN1|mLSP)_?([0-9]+(?:p[0-9]+)?)(?:_ctau_?[0-9]+(?:p[0-9]+)?)?$)",
            std::regex::icase
        );
        // Pattern 3: Generic trailing _<MP>_<MC> (e.g. GenModel_TChiWWpm_350_349,
        //            GenModel_TChiWZ_ZToLL_500_460, GenModel_T2tt_..._400_390)
        static const std::regex re_pair(
            R"(^GenModel_.+_([0-9]+(?:p[0-9]+)?)_([0-9]+(?:p[0-9]+)?)$)"
        );

        std::smatch match;
        if (!std::regex_match(name, match, re_higgsino) &&
            !std::regex_match(name, match, re_tagged) &&
            !std::regex_match(name, match, re_pair)) {
            return false;
        }

        std::string sMP = match[1].str();
        std::string sMC = match[2].str();
        hasFrac = (sMP.find('p') != std::string::npos || sMC.find('p') != std::string::npos);

        auto parseMass = [](std::string tok) -> int {
            std::replace(tok.begin(), tok.end(), 'p', '.');
            return QuantizeMass(std::stof(tok));
        };
        const int mp = parseMass(sMP);
        const int mc = parseMass(sMC);
        if (mp <= 0 || mc < 0 || mc > mp) return false;
        Q_MP = mp;
        Q_MC = mc;
        return true;
    }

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

        auto finalizeMass = [&](int idx) {
            m_lastIdx = idx;
            Q_MP = m_entries[idx].Q_MP;
            Q_MC = m_entries[idx].Q_MC;

            // For CMS datasets whose GenModel branch names truncate fractional LSP masses to integers
            // (e.g. TChiWZ_mn2_200_mlsp_187 for mLSP=187.5 or mlsp_199 for 199.0/199.2/199.4),
            // refine the fractional part of Q_MC within [mc_int, mc_int + 1) using the stable LSP hint_MC.
            if (!m_hasFractionalBranches && hint_MC > 0.f) {
                const float mp_gev = Q_MP * 0.01f;
                const float mc_int = Q_MC * 0.01f;
                const float frac = hint_MC - mc_int;
                if (frac > 0.1f && frac < 0.99f) {
                    static const std::vector<float> allowed_DMs = {
                        0.3f, 0.4f, 0.5f, 0.6f, 0.75f, 0.8f, 1.f, 1.5f, 2.f, 2.5f, 3.f, 3.75f,
                        5.f, 6.f, 7.5f, 10.f, 12.5f, 15.f, 20.f, 25.f, 30.f, 35.f, 40.f, 45.f,
                        50.f, 60.f, 70.f, 80.f, 90.f, 100.f, 110.f, 120.f, 140.f
                    };
                    float best_mc = -1.f;
                    float best_diff = 0.35f;
                    for (float dm : allowed_DMs) {
                        const float cand_mc = mp_gev - dm;
                        if (std::floor(cand_mc + 1e-4f) != mc_int) continue;
                        const float diff = std::fabs(cand_mc - hint_MC);
                        if (diff < best_diff) {
                            best_diff = diff;
                            best_mc = cand_mc;
                        }
                    }
                    if (best_mc > 0.f) {
                        Q_MC = QuantizeMass(best_mc);
                    }
                }
            }
        };

        auto tryIdx = [&](int idx) -> bool {
            if (m_entries[idx].extVal != nullptr) {
                if (*(m_entries[idx].extVal)) {
                    finalizeMass(idx);
                    return true;
                }
                return false;
            }
            m_vals[idx] = false;
            TBranch* br = m_entries[idx].branch;
            br->SetStatus(1);
            br->GetEntry(localEntry);
            br->SetStatus(0);
            if (m_vals[idx]) {
                finalizeMass(idx);
                return true;
            }
            return false;
        };

        // 1. Fast path: check last active branch first (98-99.9% hit rate within lumis)
        if (m_lastIdx >= 0 && m_lastIdx < n && tryIdx(m_lastIdx)) {
            return true;
        }

        // 2. Hint-guided path: check the 1-8 branches nearest (hint_MP, hint_MC) first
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
        m_hasFractionalBranches = false;
        if (!m_tree) return false;
        TTree* curTree = m_tree->GetTree();
        if (!curTree) return false;
        m_treeNum = m_tree->GetTreeNumber();

        TObjArray* branchList = curTree->GetListOfBranches();
        if (!branchList) return false;
        const int nBranches = branchList->GetEntries();
        for (int i = 0; i < nBranches; ++i) {
            auto* br = dynamic_cast<TBranch*>(branchList->At(i));
            if (!br) continue;
            const std::string name = br->GetName();
            int qmp = 0, qmc = 0;
            bool hasFrac = false;
            if (!ParseGenModelBranchName(name, qmp, qmc, hasFrac)) continue;
            if (hasFrac) m_hasFractionalBranches = true;
            Entry e;
            e.branch = br;
            e.Q_MP = qmp;
            e.Q_MC = qmc;
            if (br->GetAddress() != nullptr) {
                e.extVal = reinterpret_cast<const bool*>(br->GetAddress());
            }
            m_entries.push_back(e);
        }

        if (m_entries.empty()) return false;
        m_vals.reset(new Bool_t[m_entries.size()]);
        for (size_t i = 0; i < m_entries.size(); ++i) {
            m_vals[i] = false;
            if (m_entries[i].extVal != nullptr) continue; // preserve existing external binding (e.g. LLP)
            m_entries[i].branch->SetStatus(1);
            curTree->SetBranchAddress(m_entries[i].branch->GetName(), &m_vals[i]);
            m_entries[i].branch->SetStatus(0);
        }
        return true;
    }

    TTree* m_tree = nullptr;
    int m_treeNum = -1;
    int m_lastIdx = -1;
    bool m_hasFractionalBranches = false;
    std::vector<Entry> m_entries;
    std::unique_ptr<Bool_t[]> m_vals;
};

#endif
