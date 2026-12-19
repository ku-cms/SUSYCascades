// SOURCES:
// Audit harness (A14): CLI argument and list parsing must handle >400-char paths
// and >2000-char list entries without fixed-size stack buffer overflows.
#include "MakeReducedNtupleCLI.hh"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

struct TempDir {
  std::string path;
  std::vector<std::string> files;

  TempDir() {
    char tmpl[] = "/tmp/test_a14_cli_args_XXXXXX";
    char* d = mkdtemp(tmpl);
    if (!d) throw std::runtime_error("mkdtemp failed");
    path = d;
  }

  std::string make_file(const std::string& name) {
    std::string full = path + "/" + name;
    files.push_back(full);
    return full;
  }

  ~TempDir() {
    for (const auto& f : files) std::remove(f.c_str());
    if (!path.empty()) rmdir(path.c_str());
  }
};

int main() {
  int fail = 0;

  const std::string longIfile = "/store/mc/" + std::string(600, 'a') + "/input.root";
  const std::string longOfile = "/ospool/out/" + std::string(550, 'b') + "/output.root";
  const std::string longJson  = "/cvmfs/cfg/" + std::string(520, 'c') + "/GRL_JSON.json";
  const std::string longDs    = "SMS_" + std::string(480, 'd');

  std::string a0 = "./MakeReducedNtuple_NANO.x";
  std::string a1 = "-ifile=" + longIfile;
  std::string a2 = "-ofile=" + longOfile;
  std::string a3 = "-json=" + longJson;
  std::string a4 = "-dataset=" + longDs;
  std::string a5 = "-tree=Events";
  std::string a6 = "-split=3,25";
  std::string a7 = "--privateMC";
  std::string a8 = "--sys";
  std::string a9 = "--slim";
  std::string a10 = "-pu=/cvmfs/pu/";
  std::string a11 = "-push=ignored";

  std::vector<char*> argv = {
    a0.data(), a1.data(), a2.data(), a3.data(), a4.data(), a5.data(),
    a6.data(), a7.data(), a8.data(), a9.data(), a10.data(), a11.data()
  };

  MakeReducedNtupleArgs opts;
  ParseMakeReducedNtupleArgs(static_cast<int>(argv.size()), argv.data(), opts);

  if (!opts.DO_FILE || opts.inputFileName != longIfile) {
    std::printf("FAIL -ifile mismatch (len=%zu)\n", opts.inputFileName.size());
    fail++;
  }
  if (opts.outputFileName != longOfile) {
    std::printf("FAIL -ofile mismatch (len=%zu)\n", opts.outputFileName.size());
    fail++;
  }
  if (!opts.DO_JSON || opts.JSONFile != longJson) {
    std::printf("FAIL -json mismatch (len=%zu)\n", opts.JSONFile.size());
    fail++;
  }
  if (opts.DataSet != longDs) {
    std::printf("FAIL -dataset mismatch (len=%zu)\n", opts.DataSet.size());
    fail++;
  }
  if (!opts.DO_TREE || opts.TreeName != "Events") {
    std::printf("FAIL -tree mismatch\n");
    fail++;
  }
  if (opts.ICHUNK != 3 || opts.NCHUNK != 25) {
    std::printf("FAIL -split mismatch (%d,%d)\n", opts.ICHUNK, opts.NCHUNK);
    fail++;
  }
  if (!opts.DO_PRIVATEMC || !opts.DO_SYS || !opts.DO_slim) {
    std::printf("FAIL boolean flags mismatch\n");
    fail++;
  }
  if (opts.PUFOLD != "/cvmfs/pu/") {
    std::printf("FAIL -pu overwritten by -push (%s)\n", opts.PUFOLD.c_str());
    fail++;
  }

  // Long list entries (>500 and >2000 chars) + comments + blank lines
  TempDir tmp;
  const std::string listPath = tmp.make_file("test_a14_long.list");
  const std::string longLine = "root://cmsxrootd.fnal.gov//store/" + std::string(2400, 'x') + ".root";
  {
    std::ofstream out(listPath);
    out << "# comment line\n";
    out << "   \n";
    out << "  " << longLine << "   \n";
    out << "short.root\n";
  }
  std::vector<std::string> files;
  ReadFileList(listPath, files);
  if (files.size() != 2 || files[0] != longLine || files[1] != "short.root") {
    std::printf("FAIL ReadFileList mismatch (size=%zu)\n", files.size());
    fail++;
  }

  // Exact boolean flag matching: --sysJES alone must NOT set DO_SYS
  {
    std::string b0 = "./MakeReducedNtuple_NANO.x";
    std::string b1 = "--sysJES";
    std::vector<char*> argv_jes = {b0.data(), b1.data()};
    MakeReducedNtupleArgs opts_jes;
    ParseMakeReducedNtupleArgs(static_cast<int>(argv_jes.size()), argv_jes.data(), opts_jes);
    if (!opts_jes.DO_SYS_JES || opts_jes.DO_SYS) {
      std::printf("FAIL --sysJES alone: DO_SYS_JES=%d DO_SYS=%d (expected 1, 0)\n",
                  int(opts_jes.DO_SYS_JES), int(opts_jes.DO_SYS));
      fail++;
    }
  }
  {
    std::string c0 = "./MakeReducedNtuple_NANO.x";
    std::string c1 = "--sys";
    std::vector<char*> argv_sys = {c0.data(), c1.data()};
    MakeReducedNtupleArgs opts_sys;
    ParseMakeReducedNtupleArgs(static_cast<int>(argv_sys.size()), argv_sys.data(), opts_sys);
    if (!opts_sys.DO_SYS || opts_sys.DO_SYS_JES) {
      std::printf("FAIL --sys alone: DO_SYS=%d DO_SYS_JES=%d (expected 1, 0)\n",
                  int(opts_sys.DO_SYS), int(opts_sys.DO_SYS_JES));
      fail++;
    }
  }

  std::printf(fail ? "test_a14_cli_args: %d FAILURES\n" : "test_a14_cli_args: PASS\n", fail);
  return fail ? 1 : 0;
}
