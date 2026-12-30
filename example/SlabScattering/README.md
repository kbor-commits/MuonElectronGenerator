# SlabScattering

Muon scattering in a homogeneous slab, and the analysis used in
K.N. Borozdin, "Geant4 simulation of muon scattering tomography: cosmic-ray muon
source, scattering physics and applications", J. Adv. Instrum. Sci. (JAIS-683).
Tested with Geant4 11.4.3.

## Build

    cmake -S . -B build && cmake --build build
    ./build/slab_scatter G4_Pb 100000 1 out.bin 1234      # material, muons, thickness (cm), output, seed

## Settings (environment variables)

| Variable | Meaning | Default |
|---|---|---|
| `SLAB_MAXSTEP_MM` | maximum step in the slab (mm) | no limit |
| `MUHAD_LATDISP` | 1: lateral displacement of muons on | Geant4 default (off) |
| `MUHAD_STEPLIMIT` | `fMinimal`, `fUseSafety`, `fUseDistanceToBoundary`, `fUseSafetyPlus` | Geant4 default |
| `EMOPT` | 3 or 4: G4EmStandardPhysics_option3/4 (both switch the displacement on) | standard |
| `PMIN`, `PMAX` | momentum range (GeV/c) | full spectrum |
| `SLAB_ANGLE` | angle of incidence (degrees) | 0 |

Recommended: `MUHAD_LATDISP=1` and `SLAB_MAXSTEP_MM` = thickness/10.

Output: float32 records of nine values: p_in, p_out (GeV/c), direction cosines
ux, uy, uz, exit x, y (mm), exit flag (0 = downstream face), number of steps.

## Reproducing the paper

    B=$PWD/build/slab_scatter GEN=/path/to/cosmic_muons ./run_all.sh runs
    mkdir -p out
    python analysis/make_main.py    runs out          # Tables 3 and 5, Fig. 4
    python analysis/make_results.py runs runs out     # generator test, Tables 4 and 6
    python analysis/make_figures.py runs out          # Figs 2, 3 and 5

`analysis/ana.py` holds the Highland and Lynch-Dahl widths, the fit of the Gaussian
core, the expected lateral displacement and the point of closest approach.
Python 3 with numpy, pandas and matplotlib.
