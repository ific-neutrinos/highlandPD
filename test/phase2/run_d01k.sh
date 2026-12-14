#!/bin/bash
# Pasada d01k del análisis (14-dic-2026): como la d01j, con la calibración de la carga revisada:
#  - MC: dEdxMCCorrection MODEL 2 (recombinación datos/simulación, término de detector, saturación con la densidad local de
#    los vecinos, smearing coherente por traza de cada periodo según NominalBeamMom), tabla dEdxMC_charge.dat;
#  - datos: escala de la carga por run y deriva (RecombinationDataCorrection con dataChargeScale.dat, ApplyDataChargeScale = 1).
# Hay que repetir también los datos (la escala de la carga cambia los de 7 GeV hasta un 12 %; 3 y 6 GeV, < 1 %).
# Una cola de muestras por dunegpvm, una detrás de otra, cada una en 3 trozos (run_xs_parallel.sh): 3 procesos de ROOT por
# máquina. Primero el MC de 6 GeV v1_00-v1_05 (reentrenar el BDT), luego datos y el resto.
#
#   (dentro de tmux, con el entorno de highland y highlandPD cargado, en el directorio de highlandPD)
#   test/phase2/run_d01k.sh <máquina: 01 ... 09>
#
# Salidas xs_<muestra>_d01k.root con los mismos nombres que la d01i. Log de la cola: d01k_gpvm<NN>.log
set -u
M=${1:?uso: run_d01k.sh <01-09>}
D=$(cd "$(dirname "$0")" && pwd)
case $M in
  01) Q="mc_v100d01.txt:xs_v100d01_d01k.root data_6GeV_p00.txt:xs_data_6GeV_p00_d01k.root mc_v106d01.txt:xs_v106d01_d01k.root";;
  02) Q="mc_v101d01.txt:xs_v101d01_d01k.root data_6GeV_p01.txt:xs_data_6GeV_p01_d01k.root mc_v107d01.txt:xs_v107d01_d01k.root";;
  03) Q="mc_v102d01.txt:xs_v102d01_d01k.root data_6GeV_p02.txt:xs_data_6GeV_p02_d01k.root mc_v108d01.txt:xs_v108d01_d01k.root";;
  04) Q="mc_v103d01.txt:xs_v103d01_d01k.root data_7GeV.txt:xs_data_7GeV_d01k.root";;
  05) Q="mc_v104d01.txt:xs_v104d01_d01k.root data_3GeV_p00.txt:xs_data_3GeV_p00_d01k.root";;
  06) Q="mc_v105d01.txt:xs_v105d01_d01k.root data_3GeV_p01.txt:xs_data_3GeV_p01_d01k.root";;
  07) Q="mc_3GeV_v100.txt:xs_3GeV_v100_d01k.root data_3GeV_p02.txt:xs_data_3GeV_p02_d01k.root";;
  08) Q="mc_7GeV.txt:xs_7GeV_d01k.root";;
  09) Q="mc_3GeV_v101.txt:xs_3GeV_v101_d01k.root mc_3GeV_v102.txt:xs_3GeV_v102_d01k.root mc_v109d01.txt:xs_v109d01_d01k.root";;
  *) echo "máquina $M desconocida"; exit 1;;
esac
for k in ApplydEdxCorrection ApplyRecombinationCorrection ApplyDataChargeScale; do
  P=$(grep -h "xsAnalysis.$k " "$HIGHLANDPDPATH"/src/secondaryKaonAnalysis/parameters/*.dat | cut -d'/' -f1 | tr -d ' <>')
  [[ "$P" == *"=1" ]] || { echo "$k no está a 1 ($P): no lanzo"; exit 1; }
done
T="$HIGHLANDPDPATH"/src/pdCorrections/data
grep -q "^MODEL 2" "$T/dEdxMC_charge.dat" && grep -q "^TRKSMEARP 7" "$T/dEdxMC_charge.dat" || { echo "dEdxMC_charge.dat no es la del 14-dic (MODEL 2 con TRKSMEARP): no lanzo"; exit 1; }
[[ $(grep -c "^RUN" "$T/dataChargeScale.dat") -ge 43 ]] || { echo "falta dataChargeScale.dat (43 runs): no lanzo"; exit 1; }
LOG=d01k_gpvm$M.log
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
