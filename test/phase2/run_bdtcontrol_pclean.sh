#!/bin/bash
# 10-dic-2026 (pclean): protones de control limpios de piones (hseg_max < 10 sin calorimetría; chi2p < 10), cada periodo con su MC y con el de 6 GeV.
# Derivado de run_bdtcontrol_t0rw.sh. (A) validación del BDT con cósmicos solo con T0 en cada periodo (3, 6, 7 GeV), con el MC d01i de 6 GeV como
# referencia (único con cand_t0; los cósmicos del MC no dependen del momento del haz); (B) nominal de cada periodo con su
# propio MC (como run_bdtcontrol_var2.sh) para el repesado entrada a entrada (dataMC_bdtcontrol.C lo imprime siempre).
#   cd ~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees
#   OUT=bdtvar_t0rw ~/Public/highland/highlandPD/test/phase2/run_bdtcontrol_t0rw.sh
M=$(cd "$(dirname "$0")" && pwd)/dataMC_bdtcontrol.C
OUT=${OUT:-bdtvar_pclean}; NPAR=${NPAR:-4}; CORR=figs_stopping_protons/all_q_b6_2c.root
TRK="0.047,0.043,0.036,0.028,0.028"
W1=mc/opt_bdt_h_cal/dataset/weights/bdt0_BDT.weights.xml; W2=mc/opt_bdt_h_cal_h1/dataset/weights/bdt0_BDT.weights.xml
KF=mc/xs_v100to105d01h.root
mkdir -p $OUT/jobs; rm -f $OUT/jobs/*.sh
root -l -b -q -e ".L ${M}+" > $OUT/compile.log 2>&1 || { echo "no compila"; exit 1; }
job(){ # tag MC DA P corrFile smear seed ccal cosT0 anchor hseg chi2p
  local md=$([ -n "$5" ] && echo 1 || echo 0)
  echo "root -l -b -q '${M}+(\"$2\", \"$3\", \"$W1\", \"$W2\", \"$KF\", \"$OUT/bdtctl_$1\", 0.18, 0.23, 3.0, true, false, $4, 0.10, 1.0, \"$5\", $6, $7, true, 0, $md, $8, $9, ${10}, \"$TRK\", \"\", 1, ${11}, ${12})' > $OUT/$1.log 2>&1" > $OUT/jobs/$1.sh; }
for P in 3 6 7; do
  DA=data/xs_data_${P}GeV_d01i.root
  case $P in 3) MC=mc/xs_3GeV_v100to102_d01h.root;; 6) MC=mc/xs_v100to105d01h.root;; 7) MC=mc/xs_7GeV_d01h.root;; esac
  M6=mc/xs_v100to105d01h.root
  for c in "hseg 10 1e9" "chi2p 1e9 10"; do set -- $c
    job ${1}_${P}GeV_own $MC $DA $P $CORR 1 4357 true false 1.00 $2 $3
    [ $P != 6 ] && job ${1}_${P}GeV_mc6 $M6 $DA $P $CORR 1 4357 true false 1.00 $2 $3
  done
  [ $P != 6 ] && job none_${P}GeV_mc6 $M6 $DA $P $CORR 1 4357 true false 1.00 1e9 1e9
done
ls $OUT/jobs/*.sh | xargs -P $NPAR -n 1 bash
echo "Hecho: $(ls $OUT/*.log | wc -l) logs en $OUT"
