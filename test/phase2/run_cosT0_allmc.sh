#!/bin/bash
# 15-dic-2026: validación del BDT con cósmicos con T0 usando TODO el MC de la pasada (antes, solo v100-v105 para los tres
# periodos: 98 candidatos de MC sobre el corte, +-15 %). Cada periodo de datos con el MC de su periodo (smearing por periodo):
# 3 GeV con 3GeV_v100to102, 6 GeV con v100-v109, 7 GeV con 7GeV; y los tres periodos juntos frente a todo el MC.
#   cd ~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees
#   PASS=d01l BDT=opt_bdt_l_cal T1=0.23 T2=0.20 ~/Public/highland/highlandPD/test/phase2/run_cosT0_allmc.sh
M=$(cd "$(dirname "$0")" && pwd)/dataMC_bdtcontrol.C
PASS=${PASS:?}; BDT=${BDT:?}; T1=${T1:?}; T2=${T2:?}; OUT=${OUT:-bdtvar_${PASS}_cosall}; NPAR=${NPAR:-4}
W1=mc/$BDT/dataset/weights/bdt0_BDT.weights.xml; W2=mc/${BDT}_h1/dataset/weights/bdt0_BDT.weights.xml
KF=mc/xs_v100to105$PASS.root
MC6=$(for v in 100 101 102 103 104 105 106 107 108 109; do printf "mc/xs_v${v}d01_$PASS.root,"; done); MC6=${MC6%,}
MC3=mc/xs_3GeV_v100to102_$PASS.root; MC7=mc/xs_7GeV_$PASS.root
D3=data/xs_data_3GeV_$PASS.root; D6=data/xs_data_6GeV_$PASS.root; D7=data/xs_data_7GeV_$PASS.root
mkdir -p $OUT/jobs; rm -f $OUT/jobs/*.sh
root -l -b -q -e ".L ${M}+" > $OUT/compile.log 2>&1 || { echo "no compila"; exit 1; }
job(){ # tag MC DA P
  echo "root -l -b -q '${M}+(\"$2\", \"$3\", \"$W1\", \"$W2\", \"$KF\", \"$OUT/bdtctl_$1\", $T1, $T2, 3.0, true, false, $4, 0.10, 1.0, \"\", 0, 4357, true, 0, 0, false, true, 0, \"\", \"\", 1, 1e9, 1e9)' > $OUT/$1.log 2>&1" > $OUT/jobs/$1.sh; }
job t0_3GeV $MC3 $D3 3
job t0_6GeV $MC6 $D6 6
job t0_7GeV $MC7 $D7 7
job t0_all "$MC3,$MC6,$MC7" "$D3,$D6,$D7" 6
ls $OUT/jobs/*.sh | xargs -P $NPAR -n 1 bash
for t in 3GeV 6GeV 7GeV all; do printf "%-5s " $t; grep -m1 "fracción BDT > corte" $OUT/t0_$t.log; done
