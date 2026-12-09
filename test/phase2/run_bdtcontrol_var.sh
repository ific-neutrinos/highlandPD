#!/bin/bash
# Variaciones de la corrección del dE/dx del MC en la validación del BDT (dataMC_bdtcontrol.C), 9-dic-2026.
# Para cada momento: sin corrección (raw), nominal (escala + anclaje de muones + smearing por hit x1 + por traza TRK) con
# NSEED semillas, smearing por hit x0,5 y x1,5, por traza 0 y x1,5. La tabla sale de bdtcontrol_table.py.
#
#   cd ~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees
#   CORR=figs_stopping_protons/lg_b6_2c.root OUT=bdtvar ~/Public/highland/highlandPD/test/phase2/run_bdtcontrol_var.sh 3 6 7
#
# Variables: CORR (fichero de la corrección), OUT (directorio de logs y figuras), TRK (por traza nominal, 0.045),
# NSEED (semillas del nominal, 5), NPAR (procesos a la vez, 4), MODE (0: corrección en dE/dx; 1: en carga, con la carga
# calibrada de datos y MC en las mismas unidades, ccalUnits; añade la variación "ccal": solo el cambio de unidades),
# ANCHOR (MODE 1: ancla de MIP plana datos/MC, 0 = la vieja de todos los cósmicos; con ANCHOR > 0 añade las variaciones
# anc_up/anc_dn con +-ANCERR, 0.007 por defecto).
M=$(cd "$(dirname "$0")" && pwd)/dataMC_bdtcontrol.C
CORR=${CORR:-figs_stopping_protons/lg_b6_2c.root}; OUT=${OUT:-bdtvar}; TRK=${TRK:-0.045}; NSEED=${NSEED:-5}; NPAR=${NPAR:-4}
ANCHOR=${ANCHOR:-0}; ANCERR=${ANCERR:-0.007}
MODE=${MODE:-0}; CC=$([ "$MODE" = 1 ] && echo true || echo false)
mkdir -p $OUT
W1=mc/opt_bdt_h_cal/dataset/weights/bdt0_BDT.weights.xml; W2=mc/opt_bdt_h_cal_h1/dataset/weights/bdt0_BDT.weights.xml
KF=mc/xs_v100to105d01h.root
# compilar una vez (los procesos en paralelo cargan la misma librería)
root -l -b -q -e ".L ${M}+" > $OUT/compile.log 2>&1 || { echo "no compila: $OUT/compile.log"; exit 1; }
mkdir -p $OUT/jobs; rm -f $OUT/jobs/*.sh
for P in "$@"; do
  case $P in 3) MC=mc/xs_3GeV_v100to102_d01h.root;; 6) MC=mc/xs_v100to105d01h.root;; 7) MC=mc/xs_7GeV_d01h.root;; esac
  DA=data/xs_data_${P}GeV_d01i.root
  # tag corrFile smear seed anchor trk ccalUnits
  vars=("raw||0|4357|true|0|false")
  [ "$MODE" = 1 ] && vars+=("ccal||0|4357|true|0|true")
  for s in $(seq 0 $((NSEED-1))); do vars+=("nom_s$s|$CORR|1|$((4357+1000*s))|true|$TRK|$CC"); done
  vars+=("hit05|$CORR|0.5|4357|true|$TRK|$CC" "hit15|$CORR|1.5|4357|true|$TRK|$CC")
  vars+=("trk0|$CORR|1|4357|true|0|$CC" "trk15|$CORR|1|4357|true|$(echo "1.5*$TRK" | bc -l)|$CC")
  # tag corrFile smear seed anchor trk ccalUnits mipAnchor (último campo opcional)
  if [ "$MODE" = 1 ] && [ "$ANCHOR" != 0 ]; then
    vars+=("anc_up|$CORR|1|4357|true|$TRK|$CC|$(echo "$ANCHOR+$ANCERR" | bc -l)" "anc_dn|$CORR|1|4357|true|$TRK|$CC|$(echo "$ANCHOR-$ANCERR" | bc -l)")
  fi
  for v in "${vars[@]}"; do
    IFS='|' read tag cf sm sd an tk cc ma <<< "$v"; ma=${ma:-$ANCHOR}
    md=$([ -n "$cf" ] && echo $MODE || echo 0)
    echo "root -l -b -q '${M}+(\"$MC\", \"$DA\", \"$W1\", \"$W2\", \"$KF\", \"$OUT/bdtctl_${P}GeV_$tag\", 0.18, 0.23, 3.0, true, false, $P, 0.10, 1.0, \"$cf\", $sm, $sd, $an, $tk, $md, $cc, false, $ma)' > $OUT/${P}GeV_$tag.log 2>&1" > $OUT/jobs/${P}GeV_$tag.sh
  done
done
ls $OUT/jobs/*.sh | xargs -P $NPAR -n 1 bash
echo "Hecho: $(ls $OUT/*GeV_*.log | wc -l) logs en $OUT"
