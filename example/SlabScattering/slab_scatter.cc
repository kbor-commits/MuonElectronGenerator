// SlabScattering: cosmic-ray muons from MuonElectronGenerator ("Reyna" recipe,
// vertical) sent along the normal of a slab in vacuum. Records, per primary muon,
// incident momentum, exit momentum vector and exit position.
//
// Usage: slab_scatter <G4_material> <nEvents> <thickness_cm> <out.bin> [seed]
// Environment switches:
//   SLAB_MAXSTEP_MM   >0 : G4UserLimits max step inside the slab (mm); 0/unset: none
//   MUHAD_LATDISP     1  : G4EmParameters::SetMuHadLateralDisplacement(true)
//   MUHAD_STEPLIMIT   name of G4MscStepLimitType for mu/hadrons (fMinimal,
//                         fUseSafety, fUseDistanceToBoundary, fUseSafetyPlus)
//   EMOPT             0 (FTFP_BERT default EM), 3 or 4 (G4EmStandardPhysics_option3/4)
//   PMIN, PMAX        GeV/c window for the incident momentum (rejection sampling)
//   SLAB_ANGLE        angle of incidence in degrees, in the x-z plane (default 0)
//   EM_VERBOSE        1 : print the electromagnetic parameters and models
// CPU time is counted from the first event, so start-up is not included.
//
// Output: float32 records of 9 values:
//   p_in [GeV/c], p_out [GeV/c], ux, uy, uz (exit direction), x, y [mm] (exit
//   position), flag (0 = left through downstream face, 1 = stopped/decayed in
//   slab, 2 = left through another face), nsteps in slab.

#include "MuonElectronGenerator.hh"
#include "MT_Random.hh"

#include "FTFP_BERT.hh"
#include "G4Box.hh"
#include "G4EmParameters.hh"
#include "G4EmStandardPhysics_option3.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4RunManagerFactory.hh"
#include "G4Step.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4UImanager.hh"
#include "G4UserEventAction.hh"
#include "G4UserLimits.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <string>

extern int LIST_OUT;

namespace {
std::string gMat;
G4double gThick = 1 * cm;
G4double gMaxStep = 0;
G4double gPmin = 0, gPmax = 1e9;
G4double gAngle = 0;
std::clock_t gClock0 = 0;
FILE* gOut = nullptr;
G4VPhysicalVolume* gSlabPV = nullptr;

struct Rec { float pin, pout, ux, uy, uz, x, y, flag, nsteps; } gRec;
}

class Detector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto nist = G4NistManager::Instance();
    auto vac = nist->FindOrBuildMaterial("G4_Galactic");
    auto mat = nist->FindOrBuildMaterial(gMat);
    G4double half = 50 * cm;
    G4double wz = std::max(1 * m, gThick);
    auto wS = new G4Box("World", 1 * m, 1 * m, wz);
    auto wL = new G4LogicalVolume(wS, vac, "World");
    auto wP = new G4PVPlacement(nullptr, {}, wL, "World", nullptr, false, 0);
    auto sS = new G4Box("Slab", half, half, gThick / 2);
    auto sL = new G4LogicalVolume(sS, mat, "Slab");
    if (gMaxStep > 0) sL->SetUserLimits(new G4UserLimits(gMaxStep));
    gSlabPV = new G4PVPlacement(nullptr, {}, sL, "Slab", wL, false, 0);
    G4cout << "Slab " << gMat << " X0 = " << mat->GetRadlen() / cm << " cm, thickness "
           << gThick / cm << " cm, density " << mat->GetDensity() / (g / cm3) << G4endl;
    return wP;
  }
};

class Primary : public G4VUserPrimaryGeneratorAction {
 public:
  explicit Primary(unsigned long seed) {
    LIST_OUT = 0;
    fRng.init_random(seed, 0);
    fGen = new MuonElectronGenerator(&fRng, "Reyna");
    fGun = new G4ParticleGun(1);
  }
  ~Primary() override { delete fGen; delete fGun; }
  void GeneratePrimaries(G4Event* ev) override {
    if (ev->GetEventID() == 0) gClock0 = std::clock();
    G4double p;
    do {
      fGen->GenerateMuon("Reyna", 0.0);
      p = fGen->GetEnergy();  // GeV/c
    } while (p < gPmin || p > gPmax);
    auto part = fGen->GetType();
    G4double pm = p * GeV, m = part->GetPDGMass();
    fGun->SetParticleDefinition(part);
    const G4ThreeVector dir(std::sin(gAngle), 0, std::cos(gAngle));
    fGun->SetParticleMomentumDirection(dir);
    fGun->SetParticleEnergy(std::sqrt(pm * pm + m * m) - m);
    // aimed at the centre of the upstream face, starting 1 mm before it
    fGun->SetParticlePosition(G4ThreeVector(0, 0, -gThick / 2) - 1 * mm * dir);
    fGun->GeneratePrimaryVertex(ev);
    gRec = Rec{float(p), 0, 0, 0, 0, 0, 0, 1, 0};
  }
 private:
  MT_Random fRng;
  MuonElectronGenerator* fGen;
  G4ParticleGun* fGun;
};

class Stepping : public G4UserSteppingAction {
 public:
  void UserSteppingAction(const G4Step* s) override {
    auto t = s->GetTrack();
    if (t->GetTrackID() != 1) return;
    auto pre = s->GetPreStepPoint();
    if (pre->GetPhysicalVolume() != gSlabPV) return;
    gRec.nsteps += 1;
    auto post = s->GetPostStepPoint();
    if (post->GetStepStatus() == fGeomBoundary) {
      auto pos = post->GetPosition();
      auto d = post->GetMomentumDirection();
      gRec.pout = post->GetMomentum().mag() / GeV;
      gRec.ux = d.x(); gRec.uy = d.y(); gRec.uz = d.z();
      gRec.x = pos.x() / mm; gRec.y = pos.y() / mm;
      gRec.flag = (pos.z() > gThick / 2 - 1e-6 * mm) ? 0 : 2;
    }
  }
};

class EventAct : public G4UserEventAction {
 public:
  void EndOfEventAction(const G4Event*) override { fwrite(&gRec, sizeof(Rec), 1, gOut); }
};

class Actions : public G4VUserActionInitialization {
 public:
  explicit Actions(unsigned long s) : fSeed(s) {}
  void Build() const override {
    SetUserAction(new Primary(fSeed));
    SetUserAction(new Stepping);
    SetUserAction(new EventAct);
  }
 private:
  unsigned long fSeed;
};

static double envd(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }

int main(int argc, char** argv) {
  if (argc < 5) { std::cerr << "usage: slab_scatter mat N thick_cm out.bin [seed]\n"; return 1; }
  gMat = argv[1];
  long N = atol(argv[2]);
  gThick = atof(argv[3]) * cm;
  unsigned long seed = argc > 5 ? strtoul(argv[5], nullptr, 10) : 1759319UL;
  gMaxStep = envd("SLAB_MAXSTEP_MM", 0) * mm;
  gPmin = envd("PMIN", 0); gPmax = envd("PMAX", 1e9);
  gAngle = envd("SLAB_ANGLE", 0) * deg;
  int emopt = int(envd("EMOPT", 0));
  gOut = fopen(argv[4], "wb");
  G4Random::setTheSeed(seed);

  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
  rm->SetUserInitialization(new Detector);
  auto phys = new FTFP_BERT(0);
  if (emopt == 3) phys->ReplacePhysics(new G4EmStandardPhysics_option3());
  if (emopt == 4) phys->ReplacePhysics(new G4EmStandardPhysics_option4());
  phys->RegisterPhysics(new G4StepLimiterPhysics());
  rm->SetUserInitialization(phys);
  rm->SetUserInitialization(new Actions(seed));

  auto ep = G4EmParameters::Instance();
  if (envd("MUHAD_LATDISP", 0) > 0) ep->SetMuHadLateralDisplacement(true);
  if (const char* sl = getenv("MUHAD_STEPLIMIT")) {
    std::string s = sl;
    if (s == "fMinimal") ep->SetMscMuHadStepLimitType(fMinimal);
    if (s == "fUseSafety") ep->SetMscMuHadStepLimitType(fUseSafety);
    if (s == "fUseDistanceToBoundary") ep->SetMscMuHadStepLimitType(fUseDistanceToBoundary);
    if (s == "fUseSafetyPlus") ep->SetMscMuHadStepLimitType(fUseSafetyPlus);
  }
  auto ui = G4UImanager::GetUIpointer();
  ui->ApplyCommand("/control/verbose 0");
  ui->ApplyCommand("/run/verbose 0");
  ui->ApplyCommand(envd("EM_VERBOSE", 0) > 0 ? "/process/em/verbose 1" : "/process/em/verbose 0");
  rm->Initialize();
  G4cout << "MuHadLateralDisplacement=" << ep->MuHadLateralDisplacement()
         << " MscMuHadStepLimitType=" << int(ep->MscMuHadStepLimitType())
         << " MscMuHadRangeFactor=" << ep->MscMuHadRangeFactor()
         << " EMOPT=" << emopt << " maxstep_mm=" << gMaxStep / mm << G4endl;
  rm->BeamOn(N);
  double cpu = double(std::clock() - gClock0) / CLOCKS_PER_SEC;
  G4cout << "CPU_SECONDS " << cpu << " PER_MUON_US " << 1e6 * cpu / N << G4endl;
  fclose(gOut);
  delete rm;
  return 0;
}
