#include "Particle.hh"
#include "ParticleList.hh"

Particle::Particle() : TLorentzVector() {
  m_Charge = 0;
  m_PDGID = 0;
  m_MomPDGID = 0;
  m_SourceID = 0;
  // -1 = "no index / no gen match"; consumers test >= 0 (e.g. L_Cand.hh)
  m_Index = -1;
  m_GenIndex = -1;
  m_GenMomIndex = -1;
  m_ParticleID = kNothing;

  m_RelIso = 0.;
  m_MiniIso = 0.;
  m_Dxy = 0.;
  m_DxyErr = 0.;
  m_Dz = 0.;
  m_DzErr = 0.;
  m_IP3D = 0.;
  m_SIP3D = 0.;
  m_dt_VSe_2p1_tau = 0;
  m_dt_VSjet_2p1_tau = 0;
  m_dt_VSmu_2p1_tau = 0;
  m_dt_VSe_2p5_tau = 0;
  m_dt_VSjet_2p5_tau = 0;
  m_dt_VSmu_2p5_tau = 0;
  m_DecayMode = 0;
  m_DecayModePNet = 0;
  m_genPartFlav = 0;

  m_D3d = 0.;
  m_D3dSig = 0.;
  m_CosTheta = 0.;
  m_Ndof = 0.;
  m_ProbB = 0.;
  m_ProbC = 0.;
  m_Btag = 0.;
  m_BtagID = kNothing;
  m_LepQual = kGold;
  m_IsLowPt = false;
  m_TightCharge = 0;

  // jet quantities read by PassesJVM(); 0 = "no jet ID bits set"
  m_jetID = 0;
  m_ChEmEF = 0.;
  m_NeEmEF = 0.;
}
    
Particle::~Particle() {}

int Particle::Charge() const {
  return m_Charge;
}

void Particle::SetCharge(int charge){
  m_Charge = charge;
}

int Particle::MomPDGID() const {
  return m_MomPDGID;
}

void Particle::SetMomPDGID(int pdgid){
  m_MomPDGID = pdgid;
}

int Particle::SourceID() const {
  return m_SourceID;
}

void Particle::SetSourceID(int sourceid){
  m_SourceID = sourceid;
}

int Particle::Index() const {
  return m_Index;
}

void Particle::SetIndex(int index){
  m_Index = index;
}

int Particle::GenIndex() const {
  return m_GenIndex;
}

void Particle::SetGenIndex(int genindex){
  m_GenIndex = genindex;
}

int Particle::GenMomIndex() const {
  return m_GenMomIndex;
}

void Particle::SetGenMomIndex(int genmomindex){
  m_GenMomIndex = genmomindex;
}

int Particle::PDGID() const {
  return m_PDGID;
}

void Particle::SetPDGID(int pdgid){
  m_PDGID = pdgid;
}

ParticleIDType Particle::ParticleID() const {
  return m_ParticleID;
}

void Particle::SetParticleID(ParticleIDType id){
  m_ParticleID = id;
}

ParticleIDType Particle::BtagID() const {
  return m_BtagID;
}

void Particle::SetBtagID(ParticleIDType id){
  m_BtagID = id;
}

LepID Particle::LepQual() const {
  return m_LepQual;
}

void Particle::SetLepQual(LepID qual){
  m_LepQual = qual;
}

bool Particle::IsLowPt() const {
  return m_IsLowPt;
}

void Particle::SetIsLowPt(bool is_low_pt) {
  m_IsLowPt = is_low_pt;
}

int Particle::TightCharge() const {
  return m_TightCharge;
}

void Particle::SetTightCharge(int tightCharge) {
  m_TightCharge = tightCharge;
}

double Particle::RelIso() const {
  return m_RelIso;
}

double Particle::MiniIso() const {
  return m_MiniIso;
}

double Particle::Dxy() const {
  return m_Dxy;
}

double Particle::DxyErr() const {
  return m_DxyErr;
}

double Particle::Dz() const {
  return m_Dz;
}

double Particle::DzErr() const{
  return m_DzErr;
}

double Particle::IP3D() const {
  return m_IP3D;
}

double Particle::SIP3D() const {
  return m_SIP3D;
}

int Particle::dt_VSe_2p1_tau() const {
  return m_dt_VSe_2p1_tau;
}

int Particle::dt_VSjet_2p1_tau() const {
  return m_dt_VSjet_2p1_tau;
}

int Particle::dt_VSmu_2p1_tau() const {
  return m_dt_VSmu_2p1_tau;
}

int Particle::dt_VSe_2p5_tau() const {
  return m_dt_VSe_2p5_tau;
}

int Particle::dt_VSjet_2p5_tau() const {
  return m_dt_VSjet_2p5_tau;
}

int Particle::dt_VSmu_2p5_tau() const {
  return m_dt_VSmu_2p5_tau;
}

int Particle::DecayMode() const {
  return m_DecayMode;
}

void Particle::SetDecayMode(int decaymode){
  m_DecayMode = decaymode;
}

int Particle::DecayModePNet() const {
  return m_DecayModePNet;
}

void Particle::SetDecayModePNet(int decaymode){
  m_DecayModePNet = decaymode;
}

int Particle::GenPartFlav() const {
  return m_genPartFlav;
}

void Particle::SetGenPartFlav(int genpartflav){
  m_genPartFlav = genpartflav;
}

double Particle::D3d() const {
  return m_D3d;
}

double Particle::D3dSig() const {
  return m_D3dSig;
}

double Particle::CosTheta() const {
  return m_CosTheta;
}

double Particle::Ndof() const {
  return m_Ndof;
}

double Particle::ProbB() const {
  return m_ProbB;
}

double Particle::ProbC() const {
  return m_ProbC;
}

int Particle::jetID() const {
  return m_jetID;
}

double Particle::ChEmEF() const {
  return m_ChEmEF;
}

double Particle::NeEmEF() const {
  return m_NeEmEF;
}

void Particle::SetDxy(const double& val){
  m_Dxy = val;
}

void Particle::SetDxyErr(const double& val){
  m_DxyErr = val;
}

void Particle::SetDz(const double& val){
  m_Dz = val;
}

void Particle::SetDzErr(const double& val){
  m_DzErr = val;
}

void Particle::SetIP3D(const double& val){
  m_IP3D = val;
}

void Particle::SetSIP3D(const double& val){
  m_SIP3D = val;
}

// adding taus
void Particle::Set_dt_VSe_2p1_tau(const int& val){
  m_dt_VSe_2p1_tau = val;
}

void Particle::Set_dt_VSjet_2p1_tau(const int& val){
  m_dt_VSjet_2p1_tau = val;
}

void Particle::Set_dt_VSmu_2p1_tau(const int& val){
  m_dt_VSmu_2p1_tau = val;
}

void Particle::Set_dt_VSe_2p5_tau(const int& val){
  m_dt_VSe_2p5_tau = val;
}

void Particle::Set_dt_VSjet_2p5_tau(const int& val){
  m_dt_VSjet_2p5_tau = val;
}

void Particle::Set_dt_VSmu_2p5_tau(const int& val){
  m_dt_VSmu_2p5_tau = val;
}

void Particle::SetD3d(const double& val){
  m_D3d = val;
}

void Particle::SetD3dSig(const double& val){
  m_D3dSig = val;
}

void Particle::SetCosTheta(const double& val){
  m_CosTheta = val;
}

void Particle::SetNdof(const double& val){
  m_Ndof = val;
}

void Particle::SetProbB(const double& val){
  m_ProbB = val;
}

void Particle::SetProbC(const double& val){
  m_ProbC = val;
}

void Particle::SetjetID(const int& val){
  m_jetID = val;
}

void Particle::SetChEmEF(const double& val){
  m_ChEmEF = val;
}

void Particle::SetNeEmEF(const double& val){
  m_NeEmEF = val;
}

void Particle::SetRelIso(double iso){
  m_RelIso = iso;
}

void Particle::SetMiniIso(double iso){
  m_MiniIso = iso;
}

double Particle::Btag() const {
  return m_Btag;
}

void Particle::SetBtag(double btag){
  m_Btag = btag;
}

Particle Particle::Merge(const Particle& p) const {
  Particle part = *this;
  if(p.Btag() > part.Btag())
    part.SetBtag(p.Btag());
  if(p.BtagID() > part.BtagID())
    part.SetBtagID(p.BtagID());
  const auto flavorRank = [](int id) {
    id = std::abs(id);
    return id == 5 ? 2 : (id == 4 ? 1 : 0);
  };
  if(flavorRank(p.PDGID()) > flavorRank(part.PDGID()))
    part.SetPDGID(p.PDGID());
  
  part += p;

  return part;
}

Particle::operator ParticleList() const {
  ParticleList list;
  list.push_back(*this);
  return list;
}

ParticleList Particle::operator + (const Particle& part) const {
  ParticleList list;
  list.push_back(*this);
  list.push_back(part);
  return list;
}

ParticleList Particle::operator + (const ParticleList& parts) const {
  ParticleList list = parts;
  list.push_back(*this);
  return list;
}

bool sortbypt(const Particle& p1, const Particle& p2){
  // strict '>' : std::sort requires comp(a,a) == false
  return (p1.Pt() > p2.Pt());
}
