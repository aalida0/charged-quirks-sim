#!/bin/bash
# ufo_xsec.sh <triplet|doublet> <dy|w|nn> <M> : LO (nn23lo1) and fixed-order NLO-QCD (nn23nlo) cross section of one channel of the FeynRules models, same process set and
# EW inputs, K = NLO/LO; appends "rep,ch,M_GeV,sigma_LO_fb,sigma_NLO_fb,err_NLO_fb,K" to data/ufo_sigma_K.csv. No NLL resummation (3-7% below the public NLO+NLL wino table).
# Process = one half of the Dirac multiplet: triplet dy q1+q1-, w q1+q0~ + q1-q0; doublet dy qd+qd-, w qd+qd0~ + qd-qd0, nn qd0qd0~ (Z-mediated, doublet only).
# Needs mg5_aMC (env MG5). Build the first process directories one at a time: parallel first-time builds collide.
REP=$1; CH=$2; M=$3; HERE=$(cd $(dirname $0)/.. && pwd); WORK=${WORK:-$PWD/xsec_work}; MG5=${MG5:-mg5_aMC}; OUT=$HERE/data/ufo_sigma_K.csv; mkdir -p $WORK
case $REP/$CH in
  triplet/dy) MOD=$HERE/models/DiracTripletEW_FR_NLO_UFO; MP=MQT; A="p p > q1+ q1-"; B="";;
  triplet/w)  MOD=$HERE/models/DiracTripletEW_FR_NLO_UFO; MP=MQT; A="p p > q1+ q0~"; B="p p > q1- q0";;
  doublet/dy) MOD=$HERE/models/DiracDoubletEW_FR_NLO_UFO; MP=MQD; A="p p > qd+ qd-"; B="";;
  doublet/w)  MOD=$HERE/models/DiracDoubletEW_FR_NLO_UFO; MP=MQD; A="p p > qd+ qd0~"; B="p p > qd- qd0";;
  doublet/nn) MOD=$HERE/models/DiracDoubletEW_FR_NLO_UFO; MP=MQD; A="p p > qd0 qd0~"; B="";;
  *) echo "usage: $0 triplet|doublet dy|w|nn M (nn: doublet only)" >&2; exit 2;;
esac
build() { # <dir> <process suffix: '' (LO) or ' [QCD]' (NLO)>
  [ -d $1 ] && return; { echo "import model $MOD"; echo "generate $A$2"; [ -n "$B" ] && echo "add process $B$2"; echo "output $1 -f"; } > $1.gen.mg5
  $MG5 $1.gen.mg5 > $1.gen.log 2>&1 || { echo "build of $1 failed, see $1.gen.log" >&2; exit 1; }; }
LO=$WORK/lo_${REP}_$CH; NL=$WORK/nlo_${REP}_$CH; build $LO ""; build $NL " [QCD]"
printf 'launch %s -n M%s\nset nevents 500\nset iseed 5\nset systematics_program none\nset ebeam1 6500\nset ebeam2 6500\nset %s %s\n' $LO $M $MP $M > $LO.M$M.mg5
printf 'launch %s -n M%s\nfixed_order=ON\nset ebeam1 6500\nset ebeam2 6500\nset %s %s\nset req_acc_FO 0.003\n' $NL $M $MP $M > $NL.M$M.mg5
$MG5 $LO.M$M.mg5 > $LO.M$M.log 2>&1; $MG5 $NL.M$M.mg5 > $NL.M$M.log 2>&1
S=$(grep "Cross-section" $LO.M$M.log | tail -1 | awk '{print $3*1000}')                                  # pb -> fb
read N E < <(grep "Total cross section" $NL.M$M.log | tail -1 | awk '{print $4*1000, $6*1000}')
[ -n "$S" ] && [ -n "$N" ] || { echo "no cross section found, see $WORK/*_${REP}_$CH.M$M.log" >&2; exit 1; }
[ -f $OUT ] || echo "rep,ch,M_GeV,sigma_LO_fb,sigma_NLO_fb,err_NLO_fb,K" > $OUT
awk -v r=$REP -v c=$CH -v m=$M -v lo=$S -v n=$N -v e=$E 'BEGIN{printf "%s,%s,%s,%.5g,%.5g,%.3g,%.4f\n", r,c,m,lo,n,e,n/lo}' | tee -a $OUT
