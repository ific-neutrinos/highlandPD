#!/bin/bash
# Pasada d01j del análisis (10-dic-2026): secondaryKaonProductionXS con la corrección del MC en carga (dEdxMCCorrection,
# ApplydEdxCorrection = 1), la recombinación de datos también en las trazas forzadas y el dQdx de datos en unidades del MC.
# Una cola de muestras por dunegpvm, una detrás de otra, cada una en 3 trozos (run_xs_parallel.sh): 3 procesos de ROOT por
# máquina. Primero el MC de 6 GeV v1_00-v1_05 (reentrenar el BDT), luego datos y el resto.
#
#   (dentro de tmux, con el entorno de highland y highlandPD cargado, en el directorio de highlandPD)
#   test/phase2/run_d01j.sh <máquina: 01 ... 09>
#
# Salidas xs_<muestra>_d01j.root con los mismos nombres que la d01i. Log de la cola: d01j_gpvm<NN>.log
set -u
M=${1:?uso: run_d01j.sh <01-09>}
D=$(cd "$(dirname "$0")" && pwd)
case $M in
  01) Q="mc_v100d01.txt:xs_v100d01_d01j.root data_6GeV_p00.txt:xs_data_6GeV_p00_d01j.root mc_v106d01.txt:xs_v106d01_d01j.root";;
  02) Q="mc_v101d01.txt:xs_v101d01_d01j.root data_6GeV_p01.txt:xs_data_6GeV_p01_d01j.root mc_v107d01.txt:xs_v107d01_d01j.root";;
  03) Q="mc_v102d01.txt:xs_v102d01_d01j.root data_6GeV_p02.txt:xs_data_6GeV_p02_d01j.root mc_v108d01.txt:xs_v108d01_d01j.root";;
  04) Q="mc_v103d01.txt:xs_v103d01_d01j.root data_7GeV.txt:xs_data_7GeV_d01j.root";;
  05) Q="mc_v104d01.txt:xs_v104d01_d01j.root data_3GeV_p00.txt:xs_data_3GeV_p00_d01j.root";;
  06) Q="mc_v105d01.txt:xs_v105d01_d01j.root data_3GeV_p01.txt:xs_data_3GeV_p01_d01j.root";;
  07) Q="mc_3GeV_v100.txt:xs_3GeV_v100_d01j.root data_3GeV_p02.txt:xs_data_3GeV_p02_d01j.root";;
  08) Q="mc_7GeV.txt:xs_7GeV_d01j.root";;
  09) Q="mc_3GeV_v101.txt:xs_3GeV_v101_d01j.root mc_3GeV_v102.txt:xs_3GeV_v102_d01j.root mc_v109d01.txt:xs_v109d01_d01j.root";;
  *) echo "máquina $M desconocida"; exit 1;;
esac
P=$(grep -h "xsAnalysis.ApplydEdxCorrection" "$HIGHLANDPDPATH"/src/secondaryKaonAnalysis/parameters/*.dat | tr -d ' <>')
[[ "$P" == *"=1"* ]] || { echo "ApplydEdxCorrection no está a 1 ($P): no lanzo"; exit 1; }
LOG=d01j_gpvm$M.log
echo "$(date) cola de gpvm$M: $Q" | tee -a "$LOG"
for s in $Q; do
  L=${s%%:*}; O=${s##*:}
  [[ -f "$L" ]] || { echo "$(date) falta la lista $L" | tee -a "$LOG"; continue; }
  echo "$(date) empieza $O ($(wc -l < "$L") ficheros)" | tee -a "$LOG"
  R=$("$D/run_xs_parallel.sh" "$L" "$O" 3 2>&1); echo "$R" >> "$LOG"
  echo "$(date) acaba $O ($(ls -l "$O" 2>/dev/null | awk '{print $5}') bytes)" | tee -a "$LOG"
  # cuota de /exp (110 GiB): si el hadd salió bien, se borran los .root de los trozos (quedan sus logs)
  if [[ "$R" == *"Hecho: $O"* ]]; then rm -f "${O%.root}_trozos"/xs_[0-9][0-9].root; echo "$(date) trozos de $O borrados" | tee -a "$LOG"; fi
done
echo "$(date) cola de gpvm$M acabada" | tee -a "$LOG"
