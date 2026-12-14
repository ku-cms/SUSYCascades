// SOURCES: src/Particle.cc src/ParticleList.cc
// Audit harness (A6): the comparator handed to std::sort must be a strict weak
// ordering: comp(a,a) is false, and comp(a,b) && comp(b,a) never both hold.
#include "ParticleList.hh"
#include <cstdio>

int main(){
  int fail = 0;
  Particle a, b, c;
  a.SetPtEtaPhiM(50., 0.1, 0.2, 0.);
  b.SetPtEtaPhiM(50., -1.3, 2.0, 0.);   // same pT as a
  c.SetPtEtaPhiM(30., 0.5, -1.0, 0.);
  if(sortbypt(a, a)){ std::printf("FAIL irreflexivity: sortbypt(a,a) is true\n"); fail++; }
  if(sortbypt(a, b) && sortbypt(b, a)){ std::printf("FAIL asymmetry: equal-pT pair compares true both ways\n"); fail++; }
  if(!sortbypt(a, c) || sortbypt(c, a)){ std::printf("FAIL ordering: 50 GeV must sort before 30 GeV\n"); fail++; }

  // Many equal-pT entries: with a non-strict comparator std::sort may walk off
  // the end of the range (caught by AddressSanitizer).
  ParticleList list;
  for(int i = 0; i < 200; i++){
    Particle p;
    p.SetPtEtaPhiM((i % 3 == 0) ? 40. : 25., 0.01*i, 0., 0.);
    list.push_back(p);
  }
  list.SortByPt();
  for(size_t i = 1; i < list.size(); i++)
    if(list[i-1].Pt() < list[i].Pt()){ std::printf("FAIL not descending at %zu\n", i); fail++; break; }
  std::printf(fail ? "test_sortbypt: %d FAILURES\n" : "test_sortbypt: PASS\n", fail);
  return fail ? 1 : 0;
}
