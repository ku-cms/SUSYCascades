// Audit A1: variable-length NanoAOD branches are read into fixed arrays; a file whose counter
// can exceed the array size must stop the job before any event is read.
// SOURCES:
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>

#include "NanoArrayGuard.hh"

static int failures = 0;
#define CHECK(cond, what) do { if(!(cond)){ std::printf("FAIL %s\n", what); failures++; } } while(0)

// Writes a tree shaped like NanoAOD: a counter and an array whose length it gives.
static void WriteFile(const std::string& path, int nmax){
  TFile f(path.c_str(), "RECREATE");
  TTree t("Events", "Events");
  static Float_t pt[6000];
  Int_t n = 0;
  Float_t met = 0.;
  t.Branch("nJet", &n, "nJet/I");
  t.Branch("Jet_pt", pt, "Jet_pt[nJet]/F");
  t.Branch("MET_pt", &met, "MET_pt/F");
  for(int i = 0; i < 20; i++){
    n = (i == 7) ? nmax : 3;
    for(int j = 0; j < n; j++) pt[j] = 1.f + j;
    t.Fill();
  }
  t.Write();
}

static bool Throws(TTree* tree, int capacity, std::string* msg = nullptr){
  try { CheckNanoArrayCapacity(tree, capacity); }
  catch(const std::runtime_error& e){ if(msg) *msg = e.what(); return true; }
  return false;
}

int main(){
  const std::string dir = std::string(std::getenv("TMPDIR") ? std::getenv("TMPDIR") : "/tmp") + "/";
  const std::string small = dir + "nano_guard_small.root";
  const std::string large = dir + "nano_guard_large.root";
  WriteFile(small, 24);    // more than the old Jet[17], well inside the new capacity
  WriteFile(large, 5000);  // more than kNanoArrayCapacity

  CHECK(kNanoArrayCapacity == 4096, "capacity is 4096");
  CHECK(!Throws(nullptr, 10), "null tree is ignored");

  {
    TFile f(small.c_str());
    TTree* t = static_cast<TTree*>(f.Get("Events"));
    CHECK(!Throws(t, kNanoArrayCapacity), "file with nJet <= 24 passes the default capacity");
    std::string msg;
    CHECK(Throws(t, 17, &msg), "file with nJet = 24 is refused for capacity 17 (the old Jet[17])");
    CHECK(msg.find("nJet") != std::string::npos && msg.find("24") != std::string::npos,
          "message names the counter and its maximum");
    CHECK(!Throws(t, 24), "capacity equal to the maximum is accepted");
  }
  {
    TFile f(large.c_str());
    TTree* t = static_cast<TTree*>(f.Get("Events"));
    CHECK(Throws(t, kNanoArrayCapacity), "file with nJet = 5000 is refused");
  }
  {
    // As in AnalysisBase::LoadEntry: one check per file of a chain, before its first event.
    TChain chain("Events");
    chain.Add(small.c_str());
    chain.Add(large.c_str());
    int checked = -1, nthrow = 0, nfiles = 0;
    for(Long64_t e = 0; e < chain.GetEntries(); e++){
      chain.LoadTree(e);
      if(chain.GetTreeNumber() != checked){
        nfiles++;
        if(Throws(chain.GetTree(), kNanoArrayCapacity)) nthrow++;
        checked = chain.GetTreeNumber();
      }
    }
    CHECK(nfiles == 2 && nthrow == 1, "chain: both files checked once, only the second refused");
  }

  std::remove(small.c_str());
  std::remove(large.c_str());
  if(failures == 0) std::printf("test_nano_array_guard: PASS\n");
  else std::printf("test_nano_array_guard: %d FAILURES\n", failures);
  return failures != 0;
}
