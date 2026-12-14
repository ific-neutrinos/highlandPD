#!/bin/bash
# Lo de después de una pasada del análisis (14-dic-2026, para la d01k): traer de FNAL, juntar, reentrenar el BDT y su gemelo,
# validar. Mismo procedimiento que con la d01j (notas, "11-dic"). Cada paso se salta lo que ya está hecho: se puede repetir.
#
#   cd ~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees
#   PASS=d01k ~/Public/highland/highlandPD/test/phase2/after_pass.sh fetch      # trae lo acabado (repetir hasta tenerlo todo)
#   PASS=d01k .../after_pass.sh merge                                           # v100-v105, 3 GeV MC, datos de 3 y 6 GeV
#   PASS=d01k .../after_pass.sh train                                           # opt_flat + opt_bdt_<x>_cal y _h1 (umbrales en el log)
#   PASS=d01k T1=<umbral> T2=<umbral del gemelo> .../after_pass.sh validate     # run_bdtcontrol_pass.sh 3 6 7
#
# fetch solo LEE en FNAL (ssh y scp): un fichero se trae cuando el log de su cola dice que el hadd salió bien ("trozos de
# <fichero> borrados", run_d01k.sh) y su copia local no tiene ya el mismo tamaño.
set -u
PASS=${PASS:?PASS=d01k}
STEP=${1:?paso: fetch, merge, train o validate}
H=$(cd "$(dirname "$0")" && pwd)
FNAL=${FNAL:-miagarc@dunegpvm01.fnal.gov}
FDIR=/exp/dune/app/users/miagarc/larsoft/dunesw_v09_56_00d00/localProducts_larsoft_v09_56_00_e20_prof/highland/highlandPD
L=${PASS: -1}                                    # d01k -> k
BDT=${BDT:-opt_bdt_${L}_cal}
[[ -d mc && -d data ]] || { echo "hay que estar en .../files/minitrees (con mc/ y data/)"; exit 1; }

case $STEP in
fetch)
  # salidas con el hadd bien hecho, con su tamaño en FNAL
  ssh -o BatchMode=yes "$FNAL" "cd $FDIR && for f in \$(grep -h 'trozos de .* borrados' ${PASS}_gpvm*.log | sed 's/.*trozos de \(.*\) borrados/\1/'); do echo \$f \$(stat -c %s \$f); done" > /tmp/after_pass_$$.txt || exit 1
  n=0
  while read f s; do
    d=mc; [[ $f == xs_data_* ]] && d=data
    [[ "$(stat -c %s $d/$f 2>/dev/null)" == "$s" ]] && continue
    echo "$(date +%H:%M) trae $f ($s bytes) a $d/"
    scp -q "$FNAL:$FDIR/$f" $d/$f.part && mv $d/$f.part $d/$f && n=$((n+1))
    [[ "$(stat -c %s $d/$f)" == "$s" ]] || echo "  ¡tamaño distinto en $d/$f!"
  done < /tmp/after_pass_$$.txt
  echo "$(wc -l < /tmp/after_pass_$$.txt) acabadas en FNAL, $n traídas ahora"
  ssh -o BatchMode=yes "$FNAL" "cd $FDIR && grep -h 'empieza\|acabada' ${PASS}_gpvm*.log | tail -30" | sed 's/^/  FNAL: /'
  rm -f /tmp/after_pass_$$.txt;;
merge)
  m(){ # destino fuentes... (en este orden: el k-fold va por paridad de la clave, no del orden, pero se mantiene el de la d01j)
    local o=$1; shift
    [[ -f $o ]] && { echo "ya está $o"; return; }
    for s in "$@"; do [[ -f $s ]] || { echo "falta $s: no junto $o"; return; }; done
    hadd -f $o "$@" > ${o%.root}.hadd.log 2>&1 && echo "hecho $o" || echo "falló el hadd de $o (${o%.root}.hadd.log)"
  }
  m mc/xs_v100to105$PASS.root $(for v in 100 101 102 103 104 105; do echo mc/xs_v${v}d01_$PASS.root; done)
  m mc/xs_3GeV_v100to102_$PASS.root $(for v in 100 101 102; do echo mc/xs_3GeV_v${v}_$PASS.root; done)
  for p in 3 6; do m data/xs_data_${p}GeV_$PASS.root $(for k in 00 01 02; do echo data/xs_data_${p}GeV_p${k}_$PASS.root; done); done;;
train)
  F=mc/opt_flat_v100to105$PASS.root
  [[ -f $F ]] || root -l -b -q "$H/opt_flat.C+(\"mc/xs_v100to105$PASS.root\",\"$F\")" > ${F%.root}.log 2>&1 || { echo "falló opt_flat ($F)"; exit 1; }
  VARS="+as_mean5_cal,k_dedx,k_n,cnn_michel,michel_own,nmich10,cosbeam,dedx_stop,ar_charge10_cal,intpeak"
  OPT="!H:!V:NTrees=400:MinNodeSize=1%:MaxDepth=4:BoostType=AdaBoost:AdaBoostBeta=0.3:nCuts=40"
  root -l -b -q -e ".L $H/opt_bdt2.C+" > /dev/null 2>&1   # compilar una vez antes de los dos en paralelo (ACLiC)
  ( cd mc && for h in 0 1; do
      n=$BDT; [[ $h == 1 ]] && n=${BDT}_h1
      [[ -f $n/dataset/weights/bdt0_BDT.weights.xml ]] && { echo "ya está $n"; continue; }
      root -l -b -q "$H/opt_bdt2.C+(\"$PWD/../$F\",\"$n\",0,\"$VARS\",\"$OPT\",$h,1,210,245)" > $n.log 2>&1 &
    done; wait )
  for n in $BDT ${BDT}_h1; do echo "== $n"; grep -A3 "error de B, mitad" mc/$n.log; done
  echo "Umbrales para la d01j: 0,19 / 0,16 (\"elegido en la mitad 1\" del de entrenamiento 0 y del gemelo); los decide el usuario";;
validate)
  : ${T1:?T1=<umbral del BDT>} ${T2:?T2=<umbral del gemelo>}
  PASS=$PASS BDT=$BDT T1=$T1 T2=$T2 "$H/run_bdtcontrol_pass.sh" 3 6 7;;
*) echo "paso desconocido: $STEP"; exit 1;;
esac
