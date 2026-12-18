// SOURCES: src/Particle.cc src/ParticleList.cc
// Audit harness (B11): Particle::Merge must preserve the heaviest jet flavor
// (|PDGID| == 5 > |PDGID| == 4 > light) in both argument orders, while keeping
// four-vector addition and maximum b-tag score/ID behavior.
#include "Particle.hh"

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {

Particle make_jet(double pt, double eta, double phi, double mass,
                  int pdgid, double btag, ParticleIDType btag_id) {
  Particle p;
  p.SetPtEtaPhiM(pt, eta, phi, mass);
  p.SetPDGID(pdgid);
  p.SetBtag(btag);
  p.SetBtagID(btag_id);
  return p;
}

} // namespace

int main() {
  int fail = 0;

  auto check_merge = [&](const char* label, int idA, int idB, int wantAbsOrExact, bool exact) {
    Particle a = make_jet(40.0, 0.2, 0.1, 5.0, idA, 0.1, kNothing);
    Particle b = make_jet(30.0, 0.3, 0.2, 4.0, idB, 0.8, kMedium);
    Particle m = a.Merge(b);

    const bool ok = exact ? (m.PDGID() == wantAbsOrExact)
                          : (std::abs(m.PDGID()) == wantAbsOrExact);
    if (!ok) {
      std::printf("FAIL [B11] %s: Merge(%d, %d).PDGID() = %d, want %d\n",
                  label, idA, idB, m.PDGID(), wantAbsOrExact);
      fail++;
    }
    if (std::fabs(m.Btag() - 0.8) > 1e-12 || m.BtagID() != kMedium) {
      std::printf("FAIL [B11] %s: Btag/BtagID not preserved (%.3f, %d)\n",
                  label, m.Btag(), int(m.BtagID()));
      fail++;
    }
    const TLorentzVector sum = TLorentzVector(a) + TLorentzVector(b);
    if (std::fabs(m.Pt() - sum.Pt()) > 1e-9) {
      std::printf("FAIL [B11] %s: merged pT=%.6f != sum pT=%.6f\n",
                  label, m.Pt(), sum.Pt());
      fail++;
    }
  };

  // Unsigned hadronFlavour (0, 4, 5)
  check_merge("light + b", 0, 5, 5, true);
  check_merge("b + light", 5, 0, 5, true);
  check_merge("c + b",     4, 5, 5, true);
  check_merge("b + c",     5, 4, 5, true);
  check_merge("light + c", 0, 4, 4, true);
  check_merge("c + light", 4, 0, 4, true);

  // Signed partonFlavour (-5, -4, 1, 21)
  check_merge("gluon + bbar",  21, -5, -5, true);
  check_merge("bbar + gluon",  -5, 21, -5, true);
  check_merge("d + cbar",       1, -4, -4, true);
  check_merge("cbar + b",      -4,  5,  5, true);
  check_merge("bbar + c",      -5,  4, -5, true);
  check_merge("u + gluon",      2, 21,  2, true); // equal rank -> keep *this

  std::printf(fail ? "test_b11_particle_merge: %d FAILURES\n" : "test_b11_particle_merge: PASS\n", fail);
  return fail ? 1 : 0;
}
