#!/usr/bin/env bash
# All simulation runs of the JAIS-683 paper. Usage:
#   B=/path/to/slab_scatter GEN=/path/to/cosmic_muons ./run_all.sh OUTDIR
# The Geant4 environment (data sets) must be set. The timing runs should be
# started on an idle machine; everything else runs NP (default 2) at a time.
set -eu
: "${B:?path of slab_scatter}" "${GEN:?path of cosmic_muons (example/CosmicMuonSim)}"
O=$(mkdir -p "$1" && cd "$1" && pwd); NP=${NP:-2}
mkdir -p $O/main $O/phys $O/scan $O/gen $O/runs/grid $O/runs/time
mm() { awk "BEGIN{print $1}"; }
opts() { # configuration, thickness (cm) -> environment settings
  case $1 in
    default) ;;                 latdisp) echo MUHAD_LATDISP=1;;
    dtb) echo MUHAD_STEPLIMIT=fUseDistanceToBoundary;;
    dtblat) echo MUHAD_STEPLIMIT=fUseDistanceToBoundary MUHAD_LATDISP=1;;
    x10lat) echo MUHAD_LATDISP=1 SLAB_MAXSTEP_MM=$(mm "$2");;
    x*) echo SLAB_MAXSTEP_MM=$(mm "$2*10/${1#x}");;
  esac; }
CFG="default latdisp dtb dtblat x3 x10 x10lat x30 x100 x300 x1000"
{
  # Table 3, Fig. 4: 1e6 muons, full vertical spectrum, 1 cm, 0.1 mm step
  for m in G4_Al G4_Fe G4_Pb; do echo "cd $O/main; SLAB_MAXSTEP_MM=0.1 $B $m 1000000 1 $m.bin 1759319 > $m.log 2>&1"; done
  # Table 5: option3, option4
  for o in 3 4; do for m in G4_Al G4_Fe G4_Pb; do echo "cd $O/phys; EMOPT=$o SLAB_MAXSTEP_MM=0.1 $B $m 200000 1 opt${o}_$m.bin 3003 > opt${o}_$m.log 2>&1"; done; done
  # Table 6, Fig. 5: step control, 1-3 GeV/c
  for m in G4_Fe G4_Pb; do for t in 0.3 1 10; do for c in $CFG; do
    n=${m}_${t}cm_$c; echo "cd $O/scan; env PMIN=1 PMAX=3 $(opts $c $t) $B $m 100000 $t $n.bin 4004 > $n.log 2>&1"; done; done; done
  # Table 4: six materials, 1-30 GeV/c, thickness_angle
  for m in G4_WATER G4_BONE_CORTICAL_ICRP G4_Al G4_Fe G4_Pb G4_U; do
    for g in "0.3 0" "1 0" "10 0" "1 30" "1 60"; do set -- $g; n=${m}_$1_$2_rec
      echo "cd $O/runs/grid; env PMIN=1 PMAX=30 $(opts x10lat $1) SLAB_ANGLE=$2 $B $m 200000 $1 $n.bin 6006 > $n.log 2>&1"; done
    for t in 1 10; do n=${m}_${t}_0_def; echo "cd $O/runs/grid; env PMIN=1 PMAX=30 $B $m 200000 $t $n.bin 6006 > $n.log 2>&1"; done
  done
  # Figs 2-3
  echo "cd $O/gen; $GEN Reyna 1000000 muons_Reyna 1759319 > log.txt 2>&1"
} > $O/jobs.txt
wc -l < $O/jobs.txt
[ "${DRY:-0}" = 1 ] && exit 0
xargs -P $NP -I{} bash -c '{}' < $O/jobs.txt
# CPU time per muon (start-up excluded), one process at a time
cd $O/runs/time
for r in 1 2 3; do for m in G4_Fe G4_Pb; do for t in 0.3 1 10; do for c in $CFG; do
  u=$(env PMIN=1 PMAX=3 $(opts $c $t) $B $m 20000 $t t.bin $((5000+r)) 2>&1 | grep -o "PER_MUON_US.*" | awk '{print $2}')
  echo "$r,$m,$t,$c,0,$u"
done; done; done; done > timing.csv
