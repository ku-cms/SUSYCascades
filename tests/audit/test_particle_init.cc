// SOURCES: src/Particle.cc src/ParticleList.cc
// Audit harness (A3/A4): every Particle member must have a defined value after
// default construction. Poisons the storage first so an unset member is visible
// without relying on a sanitizer.
#include "Particle.hh"
#include <cstring>
#include <cstdio>
#include <new>

int main(){
  int fail = 0;
  for(unsigned char poison : {0x00, 0xA5, 0xFF}){
    alignas(Particle) unsigned char buf[sizeof(Particle)];
    std::memset(buf, poison, sizeof(buf));
    Particle* p = new (buf) Particle();
    #define CHECK(expr, want) \
      if(!((expr) == (want))){ std::printf("FAIL poison=0x%02X %s = %g, want %g\n", poison, #expr, double(expr), double(want)); fail++; }
    CHECK(p->Index(), -1);
    CHECK(p->GenIndex(), -1);
    CHECK(p->GenMomIndex(), -1);
    CHECK(p->TightCharge(), 0);
    CHECK(p->ProbB(), 0.);
    CHECK(p->ProbC(), 0.);
    CHECK(p->jetID(), 0);
    CHECK(p->ChEmEF(), 0.);
    CHECK(p->NeEmEF(), 0.);
    p->~Particle();
  }
  std::printf(fail ? "test_particle_init: %d FAILURES\n" : "test_particle_init: PASS\n", fail);
  return fail ? 1 : 0;
}
