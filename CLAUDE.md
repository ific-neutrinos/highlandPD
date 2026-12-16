# highlandPD: contexto para trabajar en este repo

Paquete ProtoDUNE de HighLAND. Depende de `../highland` (HighLAND base, ver su `CLAUDE.md`).
Remoto: `github.com/ific-neutrinos/highlandPD`. Rama de integración: `develop`. El usuario escribe en español.

Este fichero es corto a propósito (se carga en cada turno). El detalle está en `notes/`: **leer la nota del tema solo cuando haga falta** (no enlazarlas con `@`, que las cargaría siempre). Al apuntar algo nuevo, el detalle va a su nota y aquí solo el resumen. Versión anterior completa: `~/Public/highland/backup/highlandPD/CLAUDE.md.pre-split-20261123` y el historial de git.

## Notas (leer bajo demanda)

- `notes/analisis_produccion.md`: análisis de producción de K+ (`secondaryKaonProductionXS`, medidas A y B): estado detallado del 23-nov, resultados de selección, ajuste, viabilidad de A, macros `mu_cand_*`, `xs_*`, `kaon_*`, nota técnica, definición de la señal.
- `notes/recetas.md`: lo rutinario paso a paso, con los comandos (estado del workflow, collect, summarize, validar, persistent, análisis en FNAL, traer ficheros, lanzar producción, tags). Para el usuario y para mí.
- `notes/grid_produccion.md`: justIN y scripts de `highlandAnalysis/justin/`, workflows (23322 ... 23480), muestras en scratch y persistent, tokens, prestage, receta de mrb y compilación del módulo en FNAL, recuentos de `count_module`, criterio de cósmicos (i).
- `notes/modulo_minitrees.md`: módulo `CreateHighlandMiniTree` (flags del fcl, eventos marcados, hits), miembros nuevos de `pdDataClasses`, cómo se leen los minitrees (`Clone()`, `RedoLinks`).
- `notes/limpieza.md`: Fase 1 y Fase 2 de la limpieza, auditoría del 16-nov, cómo recuperar lo eliminado, **test de regresión** (comandos, muestras, referencias en `~/Public/highland/backup/regression_ref/`, actual `cleanup/`).
- `notes/servicios.md`: `pd::services()` (SCE, calorimetría, PID), SCE en los toys (global y por vóxel), `pd::DataFile`, masas.
- `notes/fase4.md`: reestructuración pendiente de highlandPD tras la de highland.
- `notes/pesos_modelos.md`: propuesta de pesos por evento para los modelos hadrónicos (producción y transporte de K+), para las predicciones de cada modelo y su sistemático (27-nov).
- `notes/mapa_proyecto.md`: estado, valoración y plan de acción del 15-dic (fases 0–4 para A, B y C, con criterios de cierre). Leer antes de decidir qué hacer a continuación.
- `notes/congelacion_B.md`: congelación de B antes de desblindar (15-dic): selección, BDT, ajuste, sistemáticos, regla de 1 GeV y lo que falta decidir.
- `notes/camino_prd.md`: hoja de ruta hasta mandar A, B y C a PRD (27-nov): qué falta, por dependencias, camino crítico y alcance del primer artículo.

## Estado actual (16-dic-2026; detalle en las notas)

- **HANDOFF PARA EL 17-DIC (16-dic noche; lo primero).** Pregunta del usuario: ¿la caída de datos/MC con el umbral del BDT
  es por entrenar solo a 6 GeV? **No** (BDT entrenado a 3 GeV: igual, +0,005 +- 0,081 a 3 GeV). Sin las variables del Michel:
  6/7 GeV iguales, **3 GeV 0,945 -> 0,767 (-2,2 sigma)** (variables de la K a 3 GeV). 1 GeV en local: pasada xs, escala de carga de
  sus 26 runs (0,984-1,005, en `dataChargeScale.dat`, `8308bf7`), control del BDT con mu/pi del haz: la cola baja en datos con
  los tres BDT (1,11 -> 0,79); queda el MC cerca de la parada (dedx_stop 0,95, carga 0,87-0,89). Detalle y ficheros:
  `analisis_produccion.md` (final, 16-dic). **Sistemático de eficiencia: puse 17 / 4 / 6 % (máximo de 12 comparaciones con la
  estadística restada en cuadratura) y está en la nota técnica (`c152166`, `sec:syst:bdtalt`, tabla de estado, resumen de B);
  el usuario lo RECHAZA ("una barbaridad, sobreestimado"): hay que reevaluarlo.** Ya visto: las 12 juntas chi2 13,8/12 (p 0,32;
  correladas, aproximado); sigma_sys para chi2/ndf = 1: 3 GeV 8,7 % (p 0,05), 6 y 7 GeV 0, todas 2,8 %; una a 2,2 sigma de 12 pasa
  el 31 % de las veces. **Propuesta (sin decidir):** (1) Barlow: barrido, BDT alternativos y haz de K = comprobaciones, no el
  número; (2) tamaño = entradas del BDT variadas según las muestras de control (cósmicos con T0, protones, mu de 1 GeV) y
  propagadas con toys; (3) la tensión de 3 GeV (variables de la K) como pendiente con nombre, y solo lo que no cubra (2).
  Pregunta abierta al usuario: quitar el 17 / 4 / 6 % de la nota y dejar esas pruebas como comprobaciones con el chi2.
  Herramientas nuevas: `bdt_reader_vars.h` (entradas del BDT del fichero de pesos; `measB_data.C`, `dataMC_bdtcontrol.C`),
  `measB_thr.C` con `cand2` (dos BDT en el mismo bootstrap), `measB_techplots_1216b.C`. Commits sin subir: highlandPD hasta el
  de este handoff (desde `0353406`), nota técnica hasta `c152166`.
- **16-dic (notas del usuario sobre B, `technote/notes_B.txt`):** nota técnica `01b1aa0`: capítulo nuevo de sistemáticos
  (`8_syst/syst.tex`, tras A y C; la calorimetría sale del cap. 5) y B revisada (fondo contado no se resta, calidad del haz y
  clasificación con datos, ajustes a datos, peso del momento antes/después, fig. 40 como datos - MC). Macros `technote_B_1216.C`
  y `measB_techplots_1216.C`; `MEASB_FITOUT` en `measB_data.C` (`aea5287`). Visto: calidad del haz datos/MC 0,87-0,94; final
  del haz con ~20-30 % más piones en datos tras el primer hueco (el factor 1,7 de los mu puede estar inflado).
- **HANDOFF PARA EL 16-DIC (actualizado 15-dic, ~23:30 CST; lo primero).** Plan: `notes/mapa_proyecto.md` (fases 0-4).
  Detalle de hoy: `analisis_produccion.md` (entrada "Pendiente de 3 GeV con el umbral", puntos 1-11) y `congelacion_B.md`
  (sección 9: pesos del haz). Estado de las fases: 0.1 y 0.2 hechas; 0.3 (push, remoto de la nota, CERNBox) del usuario;
  0.4 (`CLAUDE.md` a ~5 KB, handoffs a `notes/`) sin hacer; 1.1 hecha (sesgo cubierto por el sistemático del fondo, usuario);
  1.2 a medias (pesos del haz hechos; faltan sigma(pi+Ar) con el final en z, pileup y cósmicos); 1.3 abierta (3 GeV); 1.4-1.6 sin empezar.
  **B nominal = con los pesos del haz (decisión del usuario, 15-dic noche):** `measB_nominal.cfg` con `beamW = 2` y MC d01lw
  (justIN 24118, 650/650; reproduce la d01l sin pesos). Datos/MC (pi): 0,977 +- 0,097 / 0,927 +- 0,075 / 0,907 +- 0,101
  (sin pesos 0,945 / 0,894 / 0,889); cocientes 6/3 0,949, 7/3 0,928; sistemático del haz (100 toys) 0,8 / 0,7 / 0,6 %, cocientes
  ~1 % (`measB_beamsyst.C`, toyOut por p). Composición +4,7 / +3,5 / +2,2 % domina. Nota técnica `tab:measB:beamw`.
  **Pendiente de 3 GeV con el umbral (1.3), abierta:** con pureza alta hay menos mu de K en datos en los tres periodos
  (cuenta sin ajuste en 220-245 a d +0,17: 0,76 / 0,79 / 0,60); a 6 y 7 GeV el ajuste lo absorbe en el fondo, a 3 GeV no.
  Hipótesis "K no reconstruida (k_n = 0)": el repeso con la muestra de la medida está RETIRADO (usuario: no se corrige el MC
  con la muestra en la que se mide; solo diagnóstico). Hipótesis del usuario (K de baja energía en el MC de 3 GeV): NO (el MC
  de 3 GeV pierde menos la K en cada intervalo de KE). Control independiente con el haz de K (3 GeV con TOF 95-97,5 ns,
  6/7 GeV con Cherenkov; fondo = haz de protones de datos): fracción sin K datos/MC 0,09 / 0,22, 0,38 / 0,26, 0,38 / 0,38
  (`measB_kbeam_kn.C`): no confirma. Eficiencia del BDT datos/MC con el haz de K (`measB_kbeam_eff.C` + volcado
  `MEASB_KDUMP` de `measB_data.C`): 1,33 +- 0,34 / 0,87 +- 0,23 / 0,97 +- 0,40, media 1,01 +- 0,17: sin déficit, pero
  precisión 20-40 %: ni confirma ni excluye. **Siguiente propuesto (sin decidir; el usuario paró aquí):** controles por
  variable (cósmicos que paran y mu de 1 GeV para las variables del mu; haz de K para las de la K), ajuste por intervalos
  del BDT; si no, sistemático de eficiencia con la precisión del haz de K (~17 %, mayor que el estadístico).
  Otros pendientes de B: selección en datos `beam_nmomenta == 1` y, a 6 GeV, x en [0,835, 1,165] (con los dos resultados);
  exceso de trazas cortas a 7 GeV; run 5146; tabla 6c de la congelación. 1 GeV: copia local completa
  (`claude/files/minitrees/1GeV_dump`), cadena sin empezar. C aparcada (umbrales del BDT de fuera 0,24 / 0,29: usuario).
  **Traer pasadas de justIN: NUNCA directamente de /pnfs** (usuario): xrdcp del usuario a `/exp/dune/data/users/miagarc/<pasada>_<wf>`
  (comando en la conversación del 15-dic), rsync y `NOFETCH=1 fetch_ana.sh`. La d01lw está en `/exp/dune/data/users/miagarc/d01lw_24118`.
  `measB_data.C`: no sacar el cálculo de las variables a una lambda (desborda la pila de 8 MB; probado el 15-dic).
  **Nota técnica al día (`24b3b73`, 15-dic ~23:10):** nominal con la corrección del haz (tabla de datos, figuras
  `B_Y_w`/`B_Y_double_w`, resumen e introducción), toys del haz (`B_beamtoys`), barrido del umbral con cuenta sin ajuste
  (`B_thr`, `sec:measB:effthr`), control con el haz de K (`B_kbeam_tof`, `_knfit`, `_kn`, `_eff`), tablas de estado y de
  pendientes. Figuras: `test/phase2/measB_techplots_1215.C` (de logs y volcados; salida `claude/plots/measB_1215/`).
  **Commits sin subir:** highlandPD hasta el de este handoff (desde `0353406`), highlandAnalysis `6aa4d33`, nota técnica hasta
  `24b3b73` (sin remoto). `notes/mapa_proyecto.md` modificado por el usuario, sin commit (suyo). Push: el usuario.
- **15-dic (hecho, resumen):** nota técnica al día (modelo 2, resultado de B en datos, estado de sistemáticos); fase 0.2
  (`measB_nominal.cfg` + `measB_run.C`); fase 1.1 toys de sesgo y cobertura (`measB_toys.C`: cobertura 0,93-1,00); fase 1.3
  barrido del umbral (`measB_thr.C`); B desblindada con d01l/d01k (BDT `opt_bdt_l_cal` 0,23 / `_h1` 0,20, `bkgMode 4`).
- **15-dic (hecho, resumen; el handoff del 15-dic quedó cumplido):** d01l traída (650/650) y comparada con la d01k: TRUESAT
  se queda (k_dedx 1,05-1,08, dedx_stop ~0,97); BDT reentrenado; validación d01l (cósmicos con T0 0,94 +- 0,09 combinado,
  protones 0,96 / 1,02 / 1,06, chi2p ~1); prueba limpia: la corrección arregla los protones (1,13 / 1,23 -> 1,02 / 1,06).

- **14-dic, ~10:50 CST: d01k MATADA entera** tras un aviso de los admins de FNAL (24 trabajos = 30 % de las gpvm de la
  colaboración, riesgo de ban). Comprobado: 0 procesos nuestros en gpvm01-09. Acabadas antes: v101, v102 y v105; el resto, a
  medias (trozos perdidos). **Se acabaron las pasadas en las gpvm: van a justIN** (jobscript del análisis por preparar; Andrew
  McNab, autor de justIN, en Manchester). Para matar por ssh, patrones con corchetes (`pkill -f "[s]econdaryKaon"`): sin ellos
  `pkill -f` mata la propia shell remota. **d01k relanzada en justIN: workflow 24071** (700 trabajos, trozos de 200
  minitrees, tarball `ana_d01k.tar.gz` = highland `238e653` + highlandPD `8c61dde`, el código de la d01k; prueba de un trozo:
  684 s, 1,3 GB). Traer con `fetch_ana.sh 24071 ana_d01k_index.txt d01k` desde `claude/files/minitrees` (índice ya en local);
  v101, v102 y v105 de las gpvm traídas a `mc/`. Luego `after_pass.sh merge` y `train`.
- **14-dic, tarde-noche: d01k traída y validada (k_dedx no cierra: la saturación del modelo 2 recorta los solapes del
  vértice; ver notas). Último intento (usuario): TRUESAT (saturación solo en el Bragg true), `0353406`. d01l SOLO MC en justIN:
  workflow 24099** (650 trozos; índice en local `ana_d01l_index.txt`; datos = d01k). Al acabar: el usuario copia a
  `/exp/dune/data/users/miagarc/d01l_24099` con xrdcp; rsync + `NOFETCH=1 fetch_ana.sh 24099 ana_d01l_index.txt d01l`, merge y
  `cmp_corr_pass.C` (MC d01l frente a datos d01k, 3/6/7 GeV). Criterio (usuario): si k_dedx <= ~1,04-1,06 y dedx_stop ~0,97 se
  queda; si no, MC sin corregir + sistemático ("a pastar").

- **14-dic, mañana (handoff viejo, SUPERADO por el de arriba: la d01k de las gpvm se mató; detalle en `analisis_produccion.md`, final de "14-dic"). d01k LANZADA a las 08:31 CST**
  en gpvm01-09 (`run_d01k.sh`, `8c61dde`; logs `d01k_gpvmNN.log`). A las 10:32 CST acabados v101, v102 y v105, sin errores;
  el más lento, el MC de 7 GeV en gpvm08. Máquinas: 3 procesos nuestros por máquina, sin colapsarlas (la carga alta es de otros).
  **Lo primero mañana:** `grep -H "acaba\|trozos\|Falló" d01k_gpvm*.log` (solo lectura) y, desde `claude/files/minitrees`,
  `PASS=d01k test/phase2/after_pass.sh fetch`, luego `merge` y `train` (BDT `opt_bdt_k_cal` y `_h1`); umbrales: decisión del
  usuario; luego `validate` (3, 6 y 7 GeV). **1 GeV:** 24053-24055 (MC v1_00, v1_04, datos) corriendo en justIN; al acabar,
  collect/summarize de los seis workflows y la cadena de la validación de 1 GeV (escala de carga de sus runs con protones del
  haz, `TRKSMEARP 1`, pasada xs de 1 GeV, `dataMC_bdtcontrol.C` con `beamMode = 1`). Preparado y probado en local: modo de
  1 GeV (`d321c47`), `after_pass.sh` (`70e83d8`), calibración de 1 GeV (`d1a6234`), validación de 1 GeV (`ce8925c`).
  **Objetivo de la semana (usuario): validar el BDT y desblindear B.** Pregunta abierta: si 1 GeV se retrasa, ¿desblindar con
  3/6/7 GeV y el sistemático o esperar? Commits sin subir: `d321c47`, `70e83d8`, `d1a6234`, `ce8925c` y este (el push lo hace
  el usuario; los volcados de 1 GeV en FNAL lo necesitan).
- **14-dic, tarde. Calibración cerrada, d01k preparada (lanzada después, ver arriba).**
  MC: `dEdxMCCorrection` MODEL 2 (recombinación datos/simulación + saturación de la carga de datos en el pico de Bragg con la
  densidad local de los vecinos; smearing por traza por periodo `TRKSMEARP`), tabla `dEdxMC_charge.dat` (la de la d01j en
  `_d01j.dat`). Datos: escala de la carga por run y deriva (`dataChargeScale.dat`, `ApplyDataChargeScale`; 7 GeV deriva hasta
  12 %). Librería = macro; figuras `claude/plots/calib_final/`. **Siguiente:** push (usuario), en FNAL pull + compilar +
  `run_d01k.sh 01..09` (datos también); luego reentrenar el BDT y validar. Commits sin subir desde `819b5b0`.
- **14-dic (reinicio; detalle en `analisis_produccion.md`, "14-dic"). UN FRENTE: la corrección del dQdx y del dE/dx del MC.**
  El BDT no empeoró con la corrección (muestras limpias iguales dentro de errores); la corrección tiene fallos. Principio:
  carga común Q = dQdx/C_cal, el MC como generador de carga corregido y UNA conversión (la de datos); rr solo para medir el
  mapa. Cierre completo exigido en hits de traza (`dedx_stop`, `intpeak`, `k_dedx`); actividad y `cnn_michel` con muestras de
  control. En curso: revisión del código de `dEdxMCCorrection`.
- **11-dic (handoff para el 12-dic; detalle en `analisis_produccion.md`, "11-dic"). Objetivo: validar el BDT para desblindar B.**
  Cadena: A, B y C necesitan los mu de K -> mu nu; los selecciona el BDT; validándolo vimos el dE/dx datos/MC distinto y
  corregimos el MC (d01j). **Ahora: comprobar que la corrección está bien hecha.** Mapa conceptual: `notes/mapa_proyecto.md`.
  Hecho: d01j 18/21 en local (faltaban v106, datos y MC de 7 GeV a las 02:55 CST: traerlos); BDT reentrenado `opt_bdt_j_cal`
  0,19 / gemelo `_h1` 0,16 (decisión del usuario); validación a 3 y 6 GeV (`bdtvar_d01j/`): cósmicos con T0 0,98-0,99,
  protones limpios 1,01-1,11, dentro de errores; sin corregir / corrección en la macro / en el código dan lo mismo en la
  fracción sobre el corte (`bdtvar_d01j_cmp/`). **Validar el BDT ≠ validar la selección de B** (usuario): el déficit de las
  bandas de B a 300-400 con el haz de pi es pendiente de B. **Corrección a nivel de candidato** (`cmp_corr_d01ij.C`,
  `claude/plots/corr_d01ij/`): se aplica donde debe; MIP bien; cuerpo de protones bien (0,99 -> 1,02); **pico de Bragg
  (`dedx_stop`, últimos 5 cm) aún alto en el MC (11,1 frente a 10,5) y más ancho que los datos; `k_dedx` peor (1,04 -> 1,08);
  `ar_charge10_cal` de datos x 0,984-0,990 en vez de 0,978.** Sistemático del BDT (propuesto, "medio bien"): se afina con las
  muestras de control de 1 GeV.
  **Plan acordado (usuario, 11-dic): NO se desblinda nada hasta** (a) arreglar la corrección del MC (diagnóstico hit a hit con
  los volcados), (b) nueva pasada (d01k) y reentrenar el BDT, (c) revalidar con secundarios (cósmicos con T0, protones limpios)
  Y con las muestras de control de 1 GeV (falta producción y un modo de análisis de 1 GeV: mu del haz fuera de `kPMax`),
  (d) desblindar (decisión del usuario). Volcados `prot_mc_v10[0-5]_corr.root` corriendo en FNAL desde ~06:12 CST (v100-v104
  en gpvm02/03/05/06/07, v105 en gpvm08).
  **Siguiente:** (1) volcado de protones del MC con la corrección (`dump_stopping_hits.C` con `applyMCCorr`, `4b751e3`,
  probado en local): comando dado al usuario para v100-v105 en FNAL; los datos no hace falta repetirlos (dE/dx igual; dQ/dx
  x 0,978 conocido). (2) Con él, `stopping_protons_angle.C` frente a los volcados de datos: MPV y anchura por rr y theta_XZ,
  rr < 5 cm incluido: ¿por qué el pico de Bragg no cierra y sale más ancho? (3) Corregir y, si cambia, nueva pasada; (4) 7 GeV;
  congelar y desblindar B (decisión del usuario). Commits sin subir: highlandPD desde `819b5b0` (último `4b751e3`).
  1 GeV: 23911 (v1_01) recogido en `pdsp/mc/20261211_1GeV_00` (nombre equivocado: es v1_01); prestage de v1_00, v1_04 y
  datos relanzado por el usuario (token de justIN renovado cada 30 min).
- **10-dic, noche (handoff para el 11-dic; detalle en `analisis_produccion.md`, "10-dic"). PASADA d01j LANZADA a las 17:02
  CST** en gpvm01-09 (highlandPD `51fedf4`, librería de las 17:01; colas de `run_d01j.sh`, logs `d01j_gpvmNN.log`, trozos en
  `xs_*_d01j_trozos/`; el script borra los `.root` de los trozos tras un hadd bueno, por la cuota de `/exp`: 67/110 GB usados).
  A las 17:04 seguían abriendo minitrees, sin errores (los `header` son ruido); **lo primero mañana: comprobar que acabó bien**
  (`grep -H "acaba\|trozos\|Falló" d01j_gpvm*.log`, logs de trozos sin `segmentation`/`exception`). Hoy: hits vecinos ->
  opción (ii), solo smearing (`09bf2fd`); el volcado de cósmicos con T0 no valió (sin `cand_savemode == 2` y con corte de eje);
  ancla provisional confirmada con `trmean_body` de la d01i (1,004 +- 0,004; `cosmic_anchor_body.C`) y decidida como nominal.
  **Mañana, en orden:** (1) comprobar y traer la d01j (MC de 6 GeV primero); (2) juntar v100-v105 en `xs_v100to105d01j.root`
  y reentrenar el BDT y su gemelo (k-fold por clave, `kfoldRef` = `xs_v100to105d01c.root`); (3) rehacer la validación con la
  d01j (protones, cósmicos con T0, bandas laterales 150-400 y 170-400, barrido del umbral; mirar si cambia el exceso de
  cascadas antes del BDT ahora que las trazas forzadas llevan la recombinación); (4) congelar (una línea en las notas) y
  desblindar B (decisión del usuario). Pendiente aparte: arreglar el volcado de cósmicos (`dump_stopping_hits.C` sample 1).
- **9-dic, noche (handoff para el 10-dic, ya hecho; detalle en `analisis_produccion.md`, desde "g con toda la estadística" hasta
  "Volcados de protones de 3 y 7 GeV"). Objetivo: validar el BDT con la corrección del MC en carga.** Hecho: cadena dQ/dx ->
  dE/dx cerrada hit a hit; `RecombinationDataCorrection` con el campo local (`6d913a7`); avisos de la C_cal del MC en
  `Calorimetry` (`023780f`); corrección del MC en CARGA r_Q(Q, theta_XZ) con protones de 6 GeV (MPV = par[1], FWHM), smearing
  por hit y por traza; carga calibrada del BDT sin C_cal (desfase 2,2 %, `ccalUnits`); **ancla de MIP = 1,00 con cósmicos con
  T0 (decisión del usuario), +-0,7 %**. **Tabla definitiva (`bdtvar_q1/tabla.txt`): protones a 6 GeV 1,10 -> 1,02 +- 0,04 +-
  0,04 (cierra); cósmicos sin T0 no valen para la calorimetría** (x mal puesta: el ancla vieja los arreglaba por la razón
  equivocada). **A 3 y 7 GeV la corrección de 6 GeV no cierra (protones 0,92 y 1,16): calibración por periodo** (escala de MIP
  con T0: 0,970 / 1,007 / 1,059, mayor junto al cátodo, tipo vida media; 7 GeV varía con el run, RMS 3,6 %); una escala
  global por periodo no basta. Nota técnica: capítulo nuevo "Detector response: corrections and systematic uncertainties"
  (`4b_corr/corr.tex`, technote `255a79e`). **En FNAL:** volcados de protones de 3 GeV (gpvm04-06) y 7 GeV (gpvm07-08); d01i de
  MC v103 (gpvm02) y v102 (gpvm03); v100, v101, v104, v105 en local. **Siguiente (10-dic):** (1) traer volcados y medir r_Q por
  periodo y en función de la x de la parada (protones; MC de referencia el de 6 GeV); por run a 7 GeV; (2) cósmicos solo con T0
  en la validación (`cosT0`), con toda la d01i juntada en `xs_v100to105d01i.root`; (3) entender `ar_charge10_cal` de protones
  (1,19-1,23 a 3 GeV); (4) después, corrección por hit en `dEdxMCCorrection`. Pendiente del usuario: borrar en FNAL lo propuesto
  (trozos y salidas ya en local). Commits sin subir desde `819b5b0` (highlandPD) y technote desde `1a11aac`.
- **9-dic (handoff; detalle en `analisis_produccion.md`, "9-dic"). Objetivo: VALIDAR EL BDT** (`opt_bdt_h_cal` 0,18 / `_h1` 0,23) con
  cósmicos y protones secundarios que paran (`dataMC_bdtcontrol.C`). **El dE/dx solo como sistemático (usuario): cubrir la
  diferencia datos/MC, no perseguir su origen.** Hecho: (1) fracción sobre el corte datos/MC sin corregir: cósmicos 1,12/1,17/1,25,
  protones 1,00/1,10/1,24 (3/6/7 GeV); 7 GeV = deriva de la calibración con el run (decisión pendiente: corregir por run o
  quitarlo). (2) dE/dx de protones que paran por rodajas de rr y theta_XZ (`stopping_protons_angle.C`: Landau⊗Gauss, par[1] = MPV
  de la Landau; etiqueta de Bragg + ajuste de dos componentes para el bulto de protones que interaccionan; sin chi2 para no sesgar):
  MPV datos/MC 0,99 -> 0,88 con theta_XZ a dE/dx bajo y hasta 0,81 a dE/dx alto; datos ~1,4 más anchos. Corrección del MC: escala
  g(dE/dx, theta_XZ) (cierra a 1 %) + smearing por hit a·min(dE/dx,8), a ~0,06 (cierra la FWHM). **Cósmicos (MIP) al revés: datos/MC
  sube con el ángulo 1,00 -> 1,06: g anclada a la MIP con muones.** (3) Anchura: ~4,5 % de escala coherente por traza (igual en rr
  3-6 y 15-30: no es el extremo) + ~6 % por hit; deriva en x explica ~1 % (datos +3 % a |x| 120-200); run no mirado (un solo run).
  (4) BDT con la corrección (aprox. por variable): cósmicos 1,17 -> 1,11, protones 1,10 -> 1,04-1,07; smearing por hit y por traza
  mueven <= 2-3 % (≈ ruido de semilla 0,02). Exceso restante de cósmicos: `k_n` (+15 %), no el dE/dx. (5) **Cósmicos de control:
  96 % SIN T0** (x mal puesta): con T0 (3,8 %, 30.505 en datos de 6 GeV) el dE/dx baja ~2 % a 0-45 grados. MC d01h sin `cand_t0`.
  **En marcha:** volcados de protones con hx/hy/hz en FNAL (MC v101, v102, v104, v105 en local `mc/prot_mc_v10X.root`; v103 en gpvm01 y
  datos 6 GeV `p00b`/`p01`/`p02` en gpvm04-06, ~80-90 % a las 07:55 CST; matching: `xs_v10Xd01_d01h` y `xs_data_6GeV_p0X_d01i`).
  **Pedido al usuario: pasada d01i del MC de 6 GeV** (v103 gpvm02; v100+v102 gpvm03; v101 gpvm07; v104 gpvm08; v105 gpvm09; salidas
  `xs_v10Xd01_d01i.root`; código compilado = d01i, sin recompilar; cuota: 31 GB libres, borrar trozos al traer).
  **Siguiente:** traer volcados y rehacer g y smearing con toda la estadística; con la d01i de MC: ancla y control de cósmicos solo
  con T0 (opción en `dataMC_bdtcontrol.C` por preparar); sistemático del dE/dx en el BDT = dispersión con variaciones (escala
  corregida/no, smearing por hit x0,5-1,5, por traza 0-x1,5, ancla todos/T0, semillas) a 3, 6 y 7 GeV; tabla de validación.
  Después: corrección por hit en `dEdxMCCorrection` (tablas nuevas, semilla por evento, términos por traza y por hit); `k_n`.

- **8-dic, noche (handoff para el 9-dic). Prioridades:** (1) FNAL (hace falta `kinit`; mi ssh dio `Permission denied`): logs de la d01i de datos (gpvm01-07), hadd a mano de 3 GeV `p00` en gpvm05, volcados de protones de gpvm08; traer a local. (2) **dE/dx con protones secundarios que paran, como en la charla del usuario** (`~/Documents/Work/talks/DUNE/protoDUNE_analysis/2023_11_15_protoDUNE_DRA_secondary_kaon_migue.pdf`, págs. 16-19: rodajas de rango residual, MPV de Landau⊗Gauss, datos/MC frente a la MPV del MC por intervalos de theta_XZ; en 2023 salió de +8 % (0-15 grados) a -14 % (60-90) a dE/dx alto): objetivo, un mapa de corrección r(dE/dx, ángulo) y un sistemático con esa dependencia en vez del 3 % plano. Probar también el ángulo con el campo de deriva (recombinación elipsoidal) además de theta_XZ (respuesta de los hilos). Dirección por hit: `Direction` del hit NO está en los minitrees (-999); usar los `TrjPoints` (Position, Direction, como `SpaceCharge.cxx`; comprobar que se guardan para los secundarios) o, si no, los hits vecinos. `dump_stopping_hits.C` ya guarda `hx,hy,hz` (sin commit hasta el 8-dic noche); hay que relanzar los volcados con la dirección y más estadística de MC. Luego: cierre con mu que paran y con el dE/dx de los candidatos a K. (3) Con la d01i de datos: `measB_data` a ciegas con el BDT calibrado (¿cambia el +14 % de 150-170 con la recombinación?). (4) Inclinación por los huecos (pendientes del 9-dic en `analisis_produccion.md`). Desblindeo del plot del momento: decisión del usuario, tras (2)-(3).
- **8-dic, ~10:10 CST: pasada d01i de DATOS lanzada** (highlandPD `0a5de42`: recombinación encendida, `cand_t0`, `cand_trueend`): 6 GeV `p00`-`p02` en gpvm01-03, 7 GeV en gpvm04, 3 GeV `p00`-`p02` en gpvm05-07, salidas `xs_data_<p>GeV[_p0X]_d01i.root`. **3 GeV `p00` (gpvm05): el script se mató con Ctrl-C; los trozos siguen, pero hay que hacer el hadd a mano** (`hadd -f xs_data_3GeV_p00_d01i.root xs_data_3GeV_p00_d01i_trozos/xs_0[0-2].root`). Protones que paran en gpvm08: `prot_data_6GeV.root` (600 primeros ficheros de `data_6GeV_p00.txt`) y `prot_mc_v100.root` (`mc_v100d01.txt`); luego `stopping_protons.C` en local. MC d01i de 6 GeV (para `cand_t0` en MC): después de los datos. En Apptainer los PID de `ps` por ssh no valen para `kill`: usar `pkill -f <patrón>`. Muestra de protones (macros, 8-dic): etiqueta media truncada rr 10-30 cm > 3,0 + sin hijas + sin Michel + parada aislada 10 cm: pureza 79 % (MC local viejo); 18 % de protones que interaccionan sin productos visibles.
- **8-dic, noche: DECISIÓN DEL USUARIO: se corre CON la corrección de recombinación de datos** (`xsAnalysis` y `pairXSAnalysis.ApplyRecombinationCorrection = 1`, como en la tesis: α 0,92, β' 0,195, C_old/C_new = 0,995; referencia de la tesis: `KINGSTON/.../secondary_kaon_analysis/files/microtrees/data/results/data_dedx_fv_0.995.root`). Solo afecta a datos (el MC d01h vale). Hay que repetir los datos de 3, 6 y 7 GeV. La comparación "hit a hit idéntica a la tesis" de abajo era contra un microtree SIN la corrección: no vale como referencia.
- **8-dic, tarde (handoff; detalle en `analisis_produccion.md`, "8-dic"):** pasos 2-3 hechos: cortes propuestos caras > 10, vértice 15, eje 80, ventana [210,245] (no en el código); **BDT nominal propuesto `opt_bdt_h_cal` (carga calibrada) 0,18 / gemelo `_h1`**, kfoldRef `xs_v100to105d01h.root`. Salida del BDT por evento casa en la cola de las bandas (1,03); el "+8 %" era la normalización; no son cósmicos. **Validación del BDT (usuario): muestras de control = mu y protones que paran del haz en runs de 1 GeV** (producción de 1 GeV por decidir); protones validan las variables del inicio (K), mu la parada y el Michel. **Siguiente: dE/dx frente a rango residual en protones secundarios que paran (selección sin dE/dx) para cuantificar el desacuerdo a dE/dx alto como sistemático** (`test/phase2/dump_stopping_hits.C`, probada; falta estadística de MC). Hechos: recombinación de datos apagada en xs (y la corrección baja el dE/dx); dE/dx de datos idéntico a la tesis hit a hit. Pasada d01i (`cand_t0`, `cand_trueend`, `039c636`) preparada y **no lanzada** (aparcada con los cósmicos). d01h de datos de 3 GeV **falló** en FNAL: **cuota de CephFS de `/exp` llena (110 GiB)**, no OOM; liberar los trozos y repetir (`recetas.md`). Commits sin subir: `039c636`, `acaa742` y el de este handoff.
- **8-dic, SCE (solo 6 GeV, decisión del usuario; detalle en `analisis_produccion.md`, "8-dic"):** paso 0 (d01g frente a d01h) y paso 1 (datos/MC corte a corte con d01h) hechos: datos y MC se mueven igual; el pico de caras ya casa (haz en 0-5 cm) y el corte de 35 cm sobra: bajarlo. **Siguiente: paso 2, reajustar caras, vértice, eje y ventana de p de rango** (prange +10 MeV/c de media); luego el BDT. highland local en `develop` (las macros de dibujo necesitan `04dab49`); `fix/loadspill-loop` sigue en FNAL.
- **8-dic (handoff):**
  - **d01h acabada, en local y juntada** (`files/minitrees/mc`: `xs_v100to105d01h`, `xs_v106to109d01h`, `xs_3GeV_v100to102_d01h`, `xs_7GeV_d01h`; `files/minitrees/data`: `xs_data_6GeV_d01h`, `xs_data_7GeV_d01h`; tamaños = FNAL, recuentos en `grid_produccion.md`). Logs sin fallos (los `Error in ... header` son ruido).
  - **Datos de 3 GeV:** 23759 recogido (`pdsp/data/20261207_3GeV`, 6.961/6.961, 928.947 eventos). **d01h lanzada a las 02:12 CST** en gpvm01/02/03 (`data_3GeV_p0{0,1,2}.txt`, 3 trozos cada una; a las 03:36 entre el 42 y el 77 %, sin fallos; fin ~05:00-05:30 CST). Al acabar: comprobar logs, traer `xs_data_3GeV_p0{0,1,2}_d01h.root` y juntar en `data/xs_data_3GeV_d01h.root`.
  - **Copia a persistent en marcha** (tmux `persist` en gpvm09, log `~/to_persistent_20261208.log`, lanzada 03:35 CST): 3 GeV MC v1_00-v1_02, datos 6 y 7 GeV (`data/<p>GeV/runset_v0`, decisión del usuario), minitrees y stats. ~50 ficheros/min (antes ~110): puede pasar de un día. Arreglado el `SSLError` de `htgettoken` (certificado nuevo de la vault, cadena DigiCert G5): `to_persistent.sh` usa `~/ca-bundle-al9.crt` (copia del bundle del AL9 de la gpvm) con `--cafile` (highlandAnalysis `a3f9601`, subido y en FNAL); renovación del fichero 100 comprobada. **Setup para copiar: `PD_TOKEN=none source setup_larsoft.sh`** (`interactive` vuelve a dar el SSLError). Faltan después: datos de 3 GeV (nombre del dataset por decidir, propuesto `runs_v0`) y el README (`justin/persistent_README_d01.txt`: falta el hash del tarball del 1-dic y ese nombre; subir como `README.txt` con `to_persistent.sh <dir> <proyecto> 'README.txt'`).
  - **Siguiente:** reajustar cortes con SCE (caras, eje, vértice, ventanas de p de rango) con la d01h de 6 GeV, reentrenar el BDT con `cand_qcal_*`; luego figuras de la nota con datos en su sitio (plan del 7-dic, abajo).
- **7-dic (handoff para el 8-dic):**
  - **Pasada d01h** (SCE geométrico encendido `1a3c641`, carga calibrada, BI; highland `fix/loadspill-loop` `238e653`, highlandPD `af44b35`) lanzada a las 04:26 CST en gpvm01-09, 3 trozos por muestra, salidas `xs_*_d01h.root` en `/exp/dune/app/users/miagarc/larsoft/dunesw_v09_56_00d00/localProducts_larsoft_v09_56_00_e20_prof/highland/highlandPD`. A las 10:59 CST, sin ningún error: hechos v100-v107 (6 GeV), 3 GeV v100 y v101, datos 6 GeV `xs_data_6GeV_p0{0,1,2}_d01h.root` (1.275.376 eventos = todos los del collect: 0 ficheros perdidos). Quedaban: 3 GeV v102 (~11:20), v108 (~11:45), datos 7 GeV `xs_data_7GeV_d01h.root` (~12:30), v109 (~13:15), **7 GeV MC `xs_7GeV_d01h.root` (~15:15, el más lento)**. Comprobar con `grep -H "Hecho\|sin salida"` en los logs de los trozos.
  - **Siguiente (8-dic):** traer a local todos los `xs_*_d01h.root` (receta 7) y juntar 6 GeV MC (v100-v105 MC, v106-v109 pseudo-datos como siempre); luego reajustar cortes con SCE (caras, eje, vértice, ventanas de p de rango; pico de B ~+7 %) y reentrenar el BDT con `cand_qcal_*` y geometría corregida; después, las figuras de la nota con datos (decisión del usuario: **sin sección datos/MC aparte**, datos en cada figura de su capítulo, caps. 2 y 4; memoria `datamc-in-place`). Pendiente menor: revisar `SCEGeometricVariation` (posible doble corrección con el SCE encendido) antes de encender ese sistemático.
  - **Datos:** 7 GeV recogido (23733, `pdsp/data/20261204_7GeV`, 4.841/4.841, 534.714 eventos, 0,817 MB/evento) y en la d01h. **3 GeV: workflow 23759** (6.961 ficheros, 1.393 trabajos, lanzado el 7-dic): al acabar, `collect.sh 23759 data 20261207_3GeV`, `summarize.sh` con `filelist_data_3GeV_runs.txt`, lista y su pasada d01h.
  - **highland:** arreglo del bucle infinito documentado en el código, en el commit `238e653` y en `highland.todo`, con prueba (borrar un minitree a mitad: salida idéntica a la de la lista sin él) y control (el código viejo se cuelga); rama `fix/loadspill-loop` subida (sin merge a `develop`), compilada en FNAL. Prueba del SCE repetida (`beam_quality_sce` idéntica). Regresión de la tesis: no hace falta (usuario). Espacio en FNAL: sin cuota, sobra. Prestage de 3 GeV acabado (tmux `prestage-0` en gpvm09: comprobar que se cerró, con la renovación del token).

- **4-dic, tarde (SCE; detalle en `notes/servicios.md`, "Revisión del uso del SCE" y "Decisión y cambios"):** revisado: nuestro mapa = el de LArSoft (diferencia 0 en los hits); en producción no se corregía nada geométrico (`Length`, extremos, direcciones, `cand_prange`). **Decisión del usuario: encender ya el SCE y reajustar los cortes; d01g = referencia sin SCE; los arreglos en código compartido valen aunque cambien la tesis (tag `dunesw_v09_56_00d01`).** Hecho en local, sin commit: TPC por extremo en `ApplyParticlePositionCorrection`, trazas forzadas y space points corregidos, `Position` en vez de `Position_NoSCE` en `muCandidateUtils`, `ApplySCECorrection = 1` en xs y pair. Prueba: el corte de caras quita ahora el ~27 % de candidatos de la slice (todo fondo que entra por la cara frontal). **Siguiente:** repetir la prueba tras el arreglo de los primarios sin `PositionEnd`, commit, pasada d01h (highland `fix/loadspill-loop`, también 3 GeV v1_02 y datos 7 GeV 23733 cuando acabe), reajustar cortes, reentrenar el BDT con carga calibrada (`cand_qcal_*`).
- **4-dic, mañana:** selección sin cortes del haz, entradas del BDT datos/MC (`dataMC_bdtinputs.C`), carga calibrada (`cand_qcal_*`, cierra as_mean5/ar_charge10), intpeak = pileup del haz en cósmicos de MC (usar x < 0), variables de la BI y `beam_dir_sce`/`beam_dir_bi` (`a21544f`), bucle infinito de highland arreglado (rama `fix/loadspill-loop`, `6729c12`). Pendientes: Michel +12 % en cósmicos, normalización fuera de la slice (0,80), muestras de control (protones que paran), apéndice "BDT validation". Prestage de 3 GeV en tmux `pre3gev`.

- **Estado 3-dic (mediodía):** d01g completa (v101 incluido, en local). 3 GeV MC: `v1_01` producido (23719) y analizado (d01g, en local; comprobaciones con v1_00+v1_01 hechas: modelos coinciden, B +1,0 sigma); `v1_02`: prestage al 98 % y lanzado por el usuario al final del 3-dic con el tarball nuevo: **workflow 23728** (`collect.sh 23728 mc 20261203_3GeV_02`); al acabar, collect + análisis d01g + comprobaciones con v1_00-v1_02. Todo a persistent cuando esté todo corrido (usuario).
- **Datos (3-dic):** listas `filelist_data_{3,6,7}GeV_runs.txt` (6 y 7 GeV con las definiciones del usuario; 3 GeV por runs); ~2 % de ficheros perdidos, no se persiguen. **6 GeV: workflow 23725 hecho (1.906/1.911 trabajos; 5 colgados, 25 ficheros, se ignoran; collect en `pdsp/data/20261203_6GeV`, 9.529 minitrees, 1.275.376 eventos, 0,56 MB/evento). Análisis d01g hecho y en local (`xs_data_6GeV_d01g.root`); datos/MC paso 1 hecho el 3-dic (ver git log y `grid_produccion.md`).** Tarball `.../e47fe8b1905031ffa86abc4df7684bbe503744f2` (mismo código que d01). **7 GeV: workflow 23733 lanzado el 4-dic** (969 trabajos x 5; al acabar `collect.sh 23733 data 20261204_7GeV`). **3 GeV: prestage relanzado el 4-dic** (el del 3-dic murió por token caducado: solo 5777, 5778 y media 5779 en disco; tmux `pre3gev` con renovación del token, logs `~/prestage3GeV/`). 3 GeV MC `v1_02` (23728) recogido en `pdsp/mc/20261203_3GeV_02` (10.259/10.260, 102.590 eventos); entra en la siguiente pasada. Eventos con slice a 6 GeV en la tesis 320.100 = **cota inferior** (k entre 1,32 y ~1,9); contar en los minitrees. Detalle en `grid_produccion.md`. **Prioridad del usuario: datos ("como el comer"). Cambio de mentalidad (3-dic): con los datos de 6 GeV, entender el acuerdo datos/MC por completo, poco a poco y en orden (producción, haz, slice, actividad, candidatos y variables en regiones de control); el pico de B a ciegas hasta tener el BDT con carga corregida y validado (desblindeo pragmático, 4-dic, `camino_prd.md`).**
- **Decisión del usuario (3-dic): MC cerrado.** Se acaba 3 GeV (v1_01, v1_02) con el tarball actual y nada más de MC. Datos con el módulo nuevo (BI completa) para ver qué aporta la BI, sobre todo a lo de fuera de la beam slice; **solo si sirve** se rehace el MC con la información extra (`SaveBeamPileupPrimaries`, etc.). Añadir miembros a `pdDataClasses` no rompe la lectura de minitrees viejos ni nuevos (comprobado el 3-dic, `modulo_minitrees.md`).
- **3-dic, tarde (B; detalle en `analisis_produccion.md`):** (1) fondo de mu de K en truth (`skim_kmubkg.C`): pileup con dt de 10 us-1 ms y x desplazada ~35 cm pero dentro del detector (hits fuera de los límites: no sirven; control = tasa datos/MC); cascada antes del TPC: >= 2 cargadas en tiempo por la cara frontal en el 86 % (señal 0 %): control de tasa. (2) Eficiencia: el denominador ya exige slice y calidad; preselección/true baja con el momento (0,51 / 0,42 / 0,37 a 3/6/7 GeV), BDT/presel ~constante: el MC debe reproducir la tendencia (comprobar en datos). Modelos: eficiencia igual a ~1 %. (3) Haz de K (`measB_kbeam_clean.C`): sin BDT no hay K->K->mu limpios (pureza 0,47 a 3 GeV, ~320 en datos; 0,24 a 6 y 0,18 a 7); con BDT sirve para escala y resolución del momento del mu. Nota técnica al día (`17d2c2f`; sin lo de la tarde). Propuesto y pendiente: preparar `dataMC_controls.C`/`measB_data.C` con los controles nuevos y probarlas con los minitrees de datos del run 5770.
- **Plan para el 3-dic (usuario):** (1) acabar 3 GeV (traer d01g, comprobaciones con `check7GeV.C`, `measB_models`/`measB_mock`: ¿coinciden los modelos con la cascada?; producir v1_01 y v1_02); (2) ampliar el módulo para datos (BI con todas las trazas, momentos, TOF y canales, triggers, tiempo de las fibras; resumen de trazas de la cara frontal con cualquier x; `SaveBeamPileupPrimaries` en MC; diseño en `notes/modulo_minitrees.md`); (3) correr en datos (definiciones `miagarc_protodune-sp_runset_{6,7}GeV_reco2_v09_30_00_v0`; 3 GeV sin definición: lista de runs de la tesis); (4) mientras tanto, C con la d01g: tabla de pureza de la unión (`measC_join.C` con las variables nuevas, dentro y fuera de la beam slice).
- **Hecho el 2-dic (detalle en `analisis_produccion.md`, `camino_prd.md`):** 7 GeV validado (slice baja por momento y actividad del haz); B a 6 y 7 GeV; transporte ~1 % (ruido común a los modelos); `measB_syst` reescrito; esquema de sistemáticos (A1-A3) y **3 GeV como punto de control con cociente doble** (decisión); **BDT nominal = `opt_bdt_all` 0,20 / gemelo 0,21** (decisión); escala del momento libre (`freeScale`); `measB_data.C` (datos, a ciegas) y `dataMC_controls.C` (cósmicos que paran como control); comprobación sin plantilla de fondo (bandas laterales) compatible con la plantilla; C: forma true del vértice (QE limpio, producción con actividad; techo 88 %), cortes ingenuos 75-80 % dentro de la beam slice, ~3.000 parejas esperadas en datos. Nota técnica: cap. 5 reestructurado solo con la comparación (corregido al apéndice), cap. 4 con el BDT nominal (`8a6e3ce`).

- **Rama de trabajo:** `phase2/minitrees` en highlandPD y `../highlandAnalysis`. Push solo cuando lo pida el usuario (lo hace él). highlandPD subido hasta `d5b39c3` (2-dic; en local más commits de macros y notas); highlandAnalysis: `9f8fbfb` (summarize.sh con find) sin subir. Nunca más de 3-4 procesos de ROOT por dunegpvm; no recompilar con ejecutables corriendo (la compilación de `/exp` la comparten todas las máquinas).
- **FNAL:** solo lectura para mí (ver "Forma de trabajar"). Autenticación: el xrootd de dunesw lee con el proxy de `justin get-token` (`/tmp/x509up_u<uid>`, por máquina); `Auth failed` = proxy caducado (`justin get-token`, no `htgettoken`). Para contar procesos por ssh: `grep -c "[s]econdaryKaon..."` (si no, se cuenta el propio comando).
- **Pool de dCache (30-nov):** cayó por la mañana (`Pool unavailable [1010]`, `IGNORED` en los logs) y volvió a mediodía. d01d y d01e perdieron ~2-3 % de minitrees; se repetirán en la próxima pasada (decisión del usuario, 1-dic). La copia a persistent se completó al reintentar.
- **Tags:** `dunesw_v09_56_00d01` (highland `50e0989`, highlandPD `5d7f3f9`, highlandAnalysis `5cf5a24`), tarball `0808ff92`. Producción `d01` (MC 6 GeV) completa: `v1_00`-`v1_05` (366.460 eventos, MC) y `v1_06`-`v1_09` (339.000, pseudo-datos). **Persistent:** v1_00-v1_09 copiados (1-dic).
- **Pasadas del análisis (`secondaryKaonProductionXS`, reparto: 01 v100 v102 v107; 02 v103; 03 v106; 04 v101 v105; 05 v104 v108; 06 v109):** d01c (10 bloques, en local, juntados `xs_v100to105d01c.root` y `xs_v106to109d01c.root`; referencia del k-fold). **d01d** (`aec268f`: pesos de modelos, `TrueKChain`, extremo lejano): 10 bloques en local, -2,8 % de eventos (pool); juntados `xs_v100to105d01d.root` y `xs_pd_v106v108v109d01d.root`. **d01e** (`df2ed7c`, acabada; ver 1-dic): FTF puro solo > 3 GeV y estadística en la tabla del modelo; verdad por proceso de C (`truekc_nhe*`, `nqe5/10`, `ncs5`, `heang/heke/qeang/qeke[5]`); unión del extremo lejano (`cand_fmc_prev*`, `farn5/10`, `farhits10`); ángulos locales con hits (`cand_hseg_*`, `cand_fmc_hseg_*`); +15 % de CPU.
- **1-dic:** d01e acabada (10 bloques, `df2ed7c`, 2,0 % de minitrees saltados por el pool; no se repiten por ahora) y en local, juntada en `xs_v100to105d01e.root` y `xs_v106to109d01e.root`. B: pi+ 0,0703 +- 9,9 % frente a 0,0721; modelos BERT 10.6 +13,7 %, FTFP_BERT 11.2 -20,1 % (FTF 10.6 ya sin artefacto); figura `figs/measB_result_d01e.png`. C (`measC_join.C`): 42 % de las uniones > 20 grados son quasi-elásticas (verdad `truekc_npieces > 1`); `farvtx` separa, `prevchi2k`/`prevdedx` no; `cand_hseg_*` no separa (cola por segmento). Copia a persistent completa (v1_00-v1_09). **7 GeV: workflow 23619** (lanzado por el usuario el 1-dic con `BEAM_MOM`, highlandAnalysis `99c79c6`: el fcl fijaba `NominalBeamMom` 6.0); comprobar en un minitree `beam_nominal_mom = 7` y eventos por fichero. Tablas de modelos con 7 GeV en la 11.2 (`1196db5`). 3 GeV: prestage falló (`RecursionError` de samweb), el usuario lo relanza. Disparos de datos a 6 GeV: pendiente.
- **k-fold:** gemelo del BDT (`opt_bdt_final_h1`, umbral 0,20) para las entradas pares; **con d01d/d01e, siempre `kfoldRef = "xs_v100to105d01c.root"`** (`kfold_keys.h`, por clave de evento).
- **Selección: BDT** (decisión del usuario; **desde el 2-dic el nominal es `opt_bdt_all` 0,20 / gemelo `opt_bdt_all_h1` 0,21, entrenado con todos los signal muons como señal**). Dentro, 10 variables (`as_mean5,k_dedx,k_n,cnn_michel,michel_own,nmich10,cosbeam,dedx_stop,ar_charge10,intpeak`), umbral 0,19. Fuera, punto dulce 13 variables (`cosmiccrit` aparcado).
- **Medida B (haz pi+; nominal: k-fold por clave, fondo modelo 2):** d01d 10 bloques (`measB_mock_d01d_10bloques.log`): 0,0701 +- 9,8 % frente a 0,0721 (-0,3 sigma); en datos con todo el MC ~8 % estadístico. **Modelos decididos (30-nov): solo los que se usan:** QGSP_BERT 10.6 (nominal, Prod4a), FTFP_BERT 11.2 (LArSoft desde feb-2026, -20,0 %), Bertini (~listas <= 10.5 y QGSP_INCLXX a 6 GeV, +13,7 %): ~3,4 sigma entre los dos extremos sin sistemáticos; INCL y FTF puros fuera (`measB_result.C` con `models = "0,5"`). En pi+ Ar -> K+ el transporte de las K no depende de esos modelos (98,7 % nacen < 3 GeV: Bertini en todas): sistemático común, tamaño pendiente. **Haz K+ (pendiente):** todas las K del haz que paran han hecho K+ -> K+ (mide la K+ delantera, FTF a ~5,5 GeV); hacen falta tablas de K+ como proyectil. Protones tras ver 7 GeV; 3 y 7 GeV sin fecha (lo que más reforzaría B). Detalle: `notes/pesos_modelos.md`.
- **Medida C:** definición revisada (abajo). Con la cadena true (d01d): el 42 % de las uniones de la K con otro trozo son quasi-elásticas (señal) y el 58 % vértice de producción; c = 0,62-0,73 en la medida con la unión (antes 0,12 con la verdad de trayectoria). Planteamiento del usuario: toda K vale para la elástica; si hay unión > 20 grados se clasifica (fiesta hadrónica o quasi-elástico) con las variables nuevas y solo cuenta como quasi-elástico en el segundo caso. Elástica (pocos grados): ajuste de los ángulos locales con hits con la dispersión múltiple modelada (calibrada con los mu); con 1.000 ficheros la cola de la resolución (1,7-4,5 %) domina: hace falta codo con posición libre, 3D y limpieza de hits. Denominador por intervalos de energía (thin slice); la energía del quasi-elástico es la de la K que llega.
- **Sistemáticos de B (2-dic, `camino_prd.md`):** sistemático = lo que hace diferir datos y MC aparte de la producción; cada uno con método (control en datos, datos externos), nunca variación a mano. Transporte: ruido común a todos los modelos (~1 % por 20 % de sigma_inel). Eficiencia: muestras de control por variable (cósmicos que paran), estabilidad con el umbral, ajuste por intervalos del BDT (el haz de K no sirve: no se para). **3 GeV = punto de control** (modelos coinciden), cociente doble con 6 y 7 GeV. Nota técnica: cap. 5 reestructurado el 2-dic solo con la comparación (rendimiento corregido al apéndice).
- **Plan (1-dic, decisiones del usuario en `camino_prd.md`):** un único artículo (B y C); nada de datos hasta cerrar los pseudo-datos; datos a ciegas. Orden: (1) revisar la nota técnica entera con lo que falta en cada sección; (2) pesos de transporte de K+ (B y C); (3) pureza de las parejas de C; 7 GeV en producción (23620).
- **En local** (`~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees/mc`): `xs_*d01`, `d01b`, `d01c`, `d01d`, `d01e`, `pair_v1XXd01.root` (10), `segang_v100_1k.root`, `opt_flat3_v100to105d01.root`, BDT `opt_bdt_final/` y `opt_bdt_final_h1/`.
- **Simulación (Prod4a):** Geant4 10.6.p01, QGSP_BERT (= FTFP_BERT a nuestras energías: BERT < 6, FTFP 3-25). Los puntos de la trayectoria true de las K llevan el proceso de Geant4 (`Process`: hadElastic, CoulombScat, ...).
- **Resultado:** K+ parados por partícula del haz frente al momento (pi+, K+), datos frente a MC nominal y modelos (pesos), a 3, 6 y 7 GeV (decisión del usuario). Prototipo a 6 GeV: `measB_result.C`.
- **Definiciones decididas (27-nov, `camino_prd.md` punto 2):** B = K+ que paran en el volumen activo por pi+ (K+) que entra en el TPC (mu de B con la K en el volumen activo / BR 0,6356; se mide con calidad del haz y se corrige con c del MC); A = multiplicidad de K+ por interacción inelástica de pi+ en el FV, definición estricta; C = dispersión hadrónica con un K+ en el estado final (elástica + quasi-elástica) a lo largo de toda la K, **theta > 20 grados, 10 y 30 variantes, sin separar elástica de quasi-elástica en el primer artículo (decisión del usuario, 1-dic: dominada por el quasi-elástico; la elástica de ángulo pequeño, fuera)**, y aparte sin actividad visible; verdad por proceso de Geant4 (`truekc_nhe*`, hadElastic: las elásticas de K+ en Ar son de pocos grados); dispersión múltiple y Coulomb como fondo modelado en el ajuste (calibrado con los mu).
- **Decisiones del usuario (26-nov):** B solo en la beam slice por ahora; el p se queda; selección = BDT; señal de A con el haz en el FV; opción a sí (marcada); `cosmiccrit` aparcado.
- **Señal:** signal muon = mu+ de K+ -> mu+ nu de una K+ en reposo. Capas: C cualquiera, B KOrigin 0-3, A 0-1. Pileup del haz (KOrigin 6) fuera de tiempo.
- **Nota técnica:** `~/Documents/Work/DUNE/analysis/PDSP/claude/technote` (git propio, en inglés; última `800e751` (2-dic: 7 GeV, §5.11 de sistemáticos nueva, 3 GeV como control); antes `2442ce3` (1-dic tarde: cap. 5 reestructurado con apéndice A, r = p/eps, B como comparación; comentarios del usuario en `notes.tex`, sin commitear, son suyos); antes `7601af5`/PDF, 1-dic: revisión con estado, decisiones y, al final de cada capítulo, pendientes en tres listas: por hacer, no sabemos, a mejorar; B y C con la d01e). Intro con QGSP_BERT 10.6 y el cierre del nominal. Datos de 6 GeV = 438.420 disparos (1,196 x seis bloques). Números siempre de los logs. Figuras apiladas con la señal abajo. Pendiente: figura de modelos de la intro con la rejilla de 10.6 (`kaonprod106.txt` ya en `tools/g4models`).
- **Recetas:** `notes/recetas.md`. Listas de minitrees en FNAL con URLs xrootd y sin glob. Comandos para FNAL en una sola línea, con el entorno cargado en la misma línea.

## Forma de trabajar (acordada)

- **FNAL: solo lectura para Claude.** Mirar (ls, logs, git log, ps, tmux capture-pane) y traer ficheros a local sí; modificar, borrar, compilar, correr o lanzar nada allí, nunca: se le da el comando al usuario.
- Trabajar en una rama creada desde `develop`, por ejemplo `cleanup/highlandPD`. No tocar `develop` ni hacer merge ni push sin que el usuario lo pida. El usuario no quiere subir nada ni abrir PR hasta tener todos los cambios hechos (fases completas), para no dejar cosas a medias en el remoto.
- Antes de crear la rama: `git status`. Si hay cambios locales sin commitear o sin subir, preguntar al usuario qué hacer con ellos.
- Commits pequeños y temáticos. Compilar después de cada uno.
- **Fase 1 (limpieza): ningún cambio de comportamiento.** Solo borrar o mover ficheros, `.gitignore`, CMake equivalente y quitar prints de depuración. Los cambios que alteran resultados de física van en commits separados y solo después de tener el test de regresión.
- Todo lo que se elimine debe quedar recuperable. Antes de borrar, crear un tag de archivo (p. ej. `archive/pre-cleanup`) o una rama de archivo.

## Compilar

```bash
source ../highland/scripts/setup.sh     # entorno de highland (ROOT, HIGHLANDPATH, ...)
source scripts/setup.sh                 # entorno de highlandPD
source scripts/INSTALL.sh               # primera vez (crea build/, compila e instala en lib/ bin/ include/)
cmake --build build && cmake -P build/cmake_install.cmake   # recompilar
```

`scripts/DOALL.sh` limpia y recompila highland y highlandPD desde cero.
`CMakeLists.txt` compila **todos** los `src/*/src/*.cxx` en una sola `libhighlandPD.so`, y luego 14 ejecutables `*.exe` con la función `highlandpd_add_executable`. Los ejecutables solo dependen de la librería, así que se puede compilar en paralelo (`cmake --build build -j8`).

## Qué hay

- **Núcleo:** `pdEventModel` (`pdDataClasses`), `pdIO` (`PDSPAnalyzerTreeConverter`, `MichelRemovingTreeConverter`, `pdBaseConverter`; `pdMiniTreeConverter` no lo usa nadie: los minitrees se leen con `HighlandMiniTreeConverter` de highland), `pdUtils` (`Calorimetry`, `SpaceCharge`, `pdAnalysisUtils`, `standardPDTree`), `pdCorrections` (11 correcciones), `pdSystematics` (variaciones y pesos), `pdBaseAnalysis`.
- **Análisis:** `secondaryKaonAnalysis` (análisis de la tesis `secondaryKaon`, `secondaryKaonProductionXS` y `secondaryProton`; incluye `coherentfit/`, que no se compila), `dEdxCalibrationAnalysis`, `stoppingProtonAnalysis`, `brokenTracksAnalysis`, `beamWeightsAnalysis`, `pdExampleAnalysis`.
- **Convención de nombres (la de highland, 20-nov-2026):** paquetes y clases de análisis y selección en minúscula (`beamWeightsAnalysis`, `beamWeightsSelection`); fichero de parámetros `<paquete>.parameters.dat` y prefijo de los parámetros = nombre del paquete (highland busca `<prefijo>.parameters.dat` en `$<PREFIJO>ROOT/parameters`: con otro prefijo no los encuentra); ejecutable = nombre del análisis sin `Analysis` (`secondaryKaon.exe`, `beamWeights.exe`, `pdExample.exe`); herramientas en mayúscula como en highland (`CreateMiniTreeKaon.exe`). `secondaryKaonXS` se llama ahora `secondaryKaonProductionXS` (es el análisis de producción).
- **No se compila:** `secondaryKaonAnalysis/src/coherentfit`. `CreateMiniTreePD.exe` y `CoherentFit.exe` están comentados en el CMake.
- **Solo en local, ignorado por git:** `src/secondaryKaonAnalysis/macros/tesis/` (macros de la tesis del usuario: no borrarlas del disco).

## Mapa del event model

Mapa interactivo de las 56 clases de datos (highland y highlandPD), con herencia y atributos:
https://claude.ai/artifact/XNknDD8vLutMiUZ3534GoQ
