#!/bin/bash
# 11-dic-2026: validación del BDT reentrenado con la d01j (opt_bdt_j_cal 0,19 / _h1 0,16). La corrección del MC en carga y las
# unidades de carga de los datos ya van en el código (d01j): sin corrección en la macro (corrFile vacío, ccalUnits false).
# Por periodo: cósmicos con T0 (MC de 6 GeV d01j, que ya lleva cand_t0), protones con su MC, protones limpios (hseg, chi2p).
#   cd ~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees
#   OUT=bdtvar_d01j ~/Public/highland/highlandPD/test/phase2/run_bdtcontrol_pass.sh 3 6 [7]
M=$(cd "$(dirname "$0")" && pwd)/dataMC_bdtcontrol.C
# Otra pasada (14-dic): PASS=d01k BDT=opt_bdt_k_cal T1=<umbral> T2=<umbral del gemelo> (por defecto, la d01j)
PASS=${PASS:-d01j}; BDT=${BDT:-opt_bdt_j_cal}; T1=${T1:-0.19}; T2=${T2:-0.16}
OUT=${OUT:-bdtvar_$PASS}; NPAR=${NPAR:-4}
W1=mc/$BDT/dataset/weights/bdt0_BDT.weights.xml; W2=mc/${BDT}_h1/dataset/weights/bdt0_BDT.weights.xml
KF=mc/xs_v100to105$PASS.root; M6=mc/xs_v100to105$PASS.root
mkdir -p $OUT/jobs; rm -f $OUT/jobs/*.sh
root -l -b -q -e ".L ${M}+" > $OUT/compile.log 2>&1 || { echo "no compila"; exit 1; }
job(){ # tag MC DA P cosT0 hseg chi2p
  echo "root -l -b -q '${M}+(\"$2\", \"$3\", \"$W1\", \"$W2\", \"$KF\", \"$OUT/bdtctl_$1\", $T1, $T2, 3.0, true, false, $4, 0.10, 1.0, \"\", 0, 4357, true, 0, 0, false, $5, 0, \"\", \"\", 1, $6, $7)' > $OUT/$1.log 2>&1" > $OUT/jobs/$1.sh; }
for P in "$@"; do
  DA=data/xs_data_${P}GeV_$PASS.root
  case $P in 3) MC=mc/xs_3GeV_v100to102_$PASS.root;; 6) MC=$M6;; 7) MC=mc/xs_7GeV_$PASS.root;; esac
  job t0_${P}GeV    $M6 $DA $P true 1e9 1e9
  job prot_${P}GeV  $MC $DA $P false 1e9 1e9
  job hseg_${P}GeV  $MC $DA $P false 10 1e9
  job chi2p_${P}GeV $MC $DA $P false 1e9 10
done
ls $OUT/jobs/*.sh | xargs -P $NPAR -n 1 bash
echo "Hecho: $(ls $OUT/*GeV.log | wc -l) logs en $OUT"
