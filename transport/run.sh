#!/bin/bash
# run.sh <sample dir> <rep> <ch> <M> "<Lambda eV list>" : patched QuirkPheno transport of a prepared sample (prep/ufo_hepmc.py output), one run per Lambda.
# Output <sample dir>/out_ufo/<rep>_<ch>_M<M>/L<Lambda>_c<ctau>.{mac,log,root}; finished runs (.done) are skipped. Needs QSIM = built quirksim (see README, default build/).
SD=$(realpath $1); REP=$2; CH=$3; M=$4; HERE=$(cd $(dirname $0)/.. && pwd); QSIM=${QSIM:-$HERE/build}; CARD=${CARD:-$HERE/cards/atlas_like.card}
export LD_LIBRARY_PATH=$QSIM/quirkcore:$LD_LIBRARY_PATH
# dm (GeV -> MeV) and c*tau (mm) of the lifetime table for this M and multiplet
read DMEV CT < <(awk -v m="M=$M" -v r=$REP '$1==m && $2==r{split($3,a,"=");split($5,b,"=");printf "%.6f %s\n", a[2]*1000, b[2]}' $HERE/data/ms_params.txt)
HEPMC=$SD/M$M/$REP/rec_$CH.hepmc3; TAB=$HERE/data/tab_${REP}_M$M.txt
[ -n "$CT" ] && [ -f $HEPMC ] && [ -f $TAB ] || { echo "missing ms_params row, $HEPMC or $TAB" >&2; exit 1; }
OD=$SD/out_ufo/${REP}_${CH}_M$M; mkdir -p $OD; NEV=$(grep -c "^E " $HEPMC)
for L in $5; do
  TAG=L${L}_c${CT}; [ -f $OD/$TAG.done ] && continue
  cat > $OD/$TAG.mac <<EOM
/quirk/mass $M GeV
/quirk/lambda $L eV
/quirk/decayCtau $CT mm
/quirk/decayDelta $DMEV MeV
/quirk/decayTable $TAB
/qsim/card $CARD
/qsim/gen/mode hepmc
/qsim/gen/hepmcFile $HEPMC
/qsim/gen/quirksOnly true
/qsim/out/printEvery 100000
/run/initialize
/run/beamOn $NEV
EOM
  (cd $OD && $QSIM/quirksim/quirksim -m $TAG.mac -t 1 -s 7 -o $TAG.root > $TAG.log 2>&1 && touch $TAG.done) || { echo "quirksim failed: $OD/$TAG.log" >&2; exit 1; }
done
