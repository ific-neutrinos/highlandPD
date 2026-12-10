#!/bin/bash
# Variaciones de la corrección en carga del MC en la validación del BDT, con tamaños sacados de las medidas (10-dic-2026;
# sustituye a los factores a mano x0,5/x1,5 y 0/x1,5 de run_bdtcontrol_var.sh). Protones que paran a 6 GeV,
# stopping_protons_all_q_b6_2c{,_s}.log y stopping_protons_all_q_ss.log:
#   - por traza: nominal por intervalo de theta_XZ = exceso coherente datos/MC (rr 3-30 cm, media antes y después del
#     smearing por hit) 0,047 0,043 0,036 0,028 (45-90); variación +-0,005 = dispersión entre rr 3-10, 10-30 y 3-30 cm.
#   - por hit: nominal = a del ajuste sigma_G (0,0317 0,0349 0,0381 0,0468); alternativa = exceso por hit de la
#     descomposición de u (0,048 0,047 0,046 0,034); variaciones = alternativa y su espejo (2 nominal - alternativa).
#   - escala r_Q: +-0,5 % (dispersión del cierre de la MPV tras la corrección).
#   - ancla de MIP: +-0,7 % (cósmicos con T0).
#   - semillas: NSEED.
#   cd ~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees
#   OUT=bdtvar_q2 ~/Public/highland/highlandPD/test/phase2/run_bdtcontrol_var2.sh 3 6 7
M=$(cd "$(dirname "$0")" && pwd)/dataMC_bdtcontrol.C
CORR=${CORR:-figs_stopping_protons/all_q_b6_2c.root}; OUT=${OUT:-bdtvar_q2}; NSEED=${NSEED:-5}; NPAR=${NPAR:-4}
ANCHOR=${ANCHOR:-1.00}; ANCERR=${ANCERR:-0.007}
TRK=${TRK:-"0.047,0.043,0.036,0.028,0.028"}; TRKUP="0.052,0.048,0.041,0.033,0.033"; TRKDN="0.042,0.038,0.031,0.023,0.023"
HITALT="0.048,0.047,0.046,0.034,0.034"; HITMIR="0.0154,0.0228,0.0302,0.0596,0.0596"
mkdir -p $OUT/jobs; rm -f $OUT/jobs/*.sh
W1=mc/opt_bdt_h_cal/dataset/weights/bdt0_BDT.weights.xml; W2=mc/opt_bdt_h_cal_h1/dataset/weights/bdt0_BDT.weights.xml
KF=mc/xs_v100to105d01h.root
root -l -b -q -e ".L ${M}+" > $OUT/compile.log 2>&1 || { echo "no compila: $OUT/compile.log"; exit 1; }
for P in "$@"; do
  case $P in 3) MC=mc/xs_3GeV_v100to102_d01h.root;; 6) MC=mc/xs_v100to105d01h.root;; 7) MC=mc/xs_7GeV_d01h.root;; esac
  DA=data/xs_data_${P}GeV_d01i.root
  # tag | corrFile | smearScale | seed | ccalUnits | mipAnchor | trkAng | aHit | rQscale
  vars=("raw||0|4357|false|0|||1" "ccal||0|4357|true|0|||1")
  for s in $(seq 0 $((NSEED-1))); do vars+=("nom_s$s|$CORR|1|$((4357+1000*s))|true|$ANCHOR|$TRK||1"); done
  vars+=("trk_up|$CORR|1|4357|true|$ANCHOR|$TRKUP||1" "trk_dn|$CORR|1|4357|true|$ANCHOR|$TRKDN||1")
  vars+=("hit_alt|$CORR|1|4357|true|$ANCHOR|$TRK|$HITALT|1" "hit_mir|$CORR|1|4357|true|$ANCHOR|$TRK|$HITMIR|1")
  vars+=("scl_up|$CORR|1|4357|true|$ANCHOR|$TRK||1.005" "scl_dn|$CORR|1|4357|true|$ANCHOR|$TRK||0.995")
  vars+=("anc_up|$CORR|1|4357|true|$(echo "$ANCHOR+$ANCERR" | bc -l)|$TRK||1" "anc_dn|$CORR|1|4357|true|$(echo "$ANCHOR-$ANCERR" | bc -l)|$TRK||1")
  for v in "${vars[@]}"; do
    IFS='|' read tag cf sm sd cc ma tk ah rs <<< "$v"
    md=$([ -n "$cf" ] && echo 1 || echo 0)
    echo "root -l -b -q '${M}+(\"$MC\", \"$DA\", \"$W1\", \"$W2\", \"$KF\", \"$OUT/bdtctl_${P}GeV_$tag\", 0.18, 0.23, 3.0, true, false, $P, 0.10, 1.0, \"$cf\", $sm, $sd, true, 0, $md, $cc, false, $ma, \"$tk\", \"$ah\", $rs)' > $OUT/${P}GeV_$tag.log 2>&1" > $OUT/jobs/${P}GeV_$tag.sh
  done
done
ls $OUT/jobs/*.sh | xargs -P $NPAR -n 1 bash
echo "Hecho: $(ls $OUT/*GeV_*.log | wc -l) logs en $OUT"
