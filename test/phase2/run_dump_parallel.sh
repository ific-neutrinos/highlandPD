#!/bin/bash
# Corre dump_stopping_hits.C (volcado de hits de los candidatos de la beam slice, para los protones que paran) sobre una
# lista de minitrees partida en N trozos en paralelo y junta las salidas (9-dic-2026).
#
#   test/phase2/run_dump_parallel.sh <lista.txt> <salida.root> [N trozos, por defecto 3] [primera línea] [última línea]
#
# Con el entorno de highland y highlandPD cargado (y el de dunesw para el proxy de xrootd: setup_larsoft.sh), desde
# highlandPD y dentro de tmux. Primera/última línea (opcionales, contando desde 1): solo ese tramo de la lista.
# Compila la macro (ACLiC) antes de lanzar los trozos: si se lanza en varias dunegpvm a la vez, lanzar una primero y las
# demás cuando diga "trozos lanzados" (la compilación de test/phase2 la comparten todas las máquinas).
# Mientras corre, renueva el proxy de justIN cada 50 min (xrootd lee con él; si caduca, los trozos acaban sin salida).
set -u
LIST=${1:?uso: run_dump_parallel.sh <lista.txt> <salida.root> [N] [primera] [última]}
OUT=${2:?uso: run_dump_parallel.sh <lista.txt> <salida.root> [N] [primera] [última]}
N=${3:-3}   # no más de 3-4 procesos de ROOT por dunegpvm
FIRST=${4:-1}
LAST=${5:-}
[[ -n "${HIGHLANDPDPATH:-}" ]] || { echo "Carga antes el entorno de highland y highlandPD"; exit 1; }
DIR=${OUT%.root}_trozos
mkdir -p "$DIR"
grep -v '^\s*#' "$LIST" | grep -v '^\s*$' | sed -n "${FIRST},${LAST:-\$}p" > "$DIR/lista_entera.txt"
echo "$(wc -l < "$DIR/lista_entera.txt") ficheros (líneas ${FIRST}-${LAST:-fin} de $LIST)"
split -n l/$N -d -a 2 "$DIR/lista_entera.txt" "$DIR/lista_"
# compilar una vez
root -l -b -q -e "gSystem->AddIncludePath(\"-I$HIGHLANDPDPATH/include -I$HIGHLANDPATH/include\"); gSystem->Load(\"libhighlandPD\"); gROOT->ProcessLine(\".L test/phase2/dump_stopping_hits.C+\")" > "$DIR/compilar.log" 2>&1 \
  || { echo "Falló la compilación: mira $DIR/compilar.log"; exit 1; }
# renovación del proxy mientras corren los trozos
RENEW=""
if command -v justin > /dev/null; then
  ( while true; do justin get-token > /dev/null 2>&1; sleep 3000; done ) & RENEW=$!
fi
for l in "$DIR"/lista_[0-9][0-9]; do
  k=${l##*_}
  rm -f "$DIR/prot_$k.root"
  root -l -b -q "test/phase2/run_dump_stopping_hits.C(\"$l\",\"$DIR/prot_$k.root\")" > "$DIR/prot_$k.log" 2>&1 &
done
echo "$N trozos lanzados (logs en $DIR); esperando..."
wait $(jobs -p | grep -v "^${RENEW:-x}$")
[[ -n "$RENEW" ]] && kill "$RENEW" 2> /dev/null
bad=0
for l in "$DIR"/lista_[0-9][0-9]; do
  k=${l##*_}
  grep -q "^eventos" "$DIR/prot_$k.log" || { echo "trozo $k sin acabar: mira $DIR/prot_$k.log"; bad=1; }
done
(( bad )) && exit 1
rm -f "$OUT"
hadd -f "$OUT" "$DIR"/prot_[0-9][0-9].root > "$DIR/hadd.log" 2>&1 && echo "Hecho: $OUT" || echo "Falló hadd: mira $DIR/hadd.log"
