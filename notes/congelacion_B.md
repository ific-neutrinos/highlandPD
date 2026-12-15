# Congelación de la medida B antes de desblindar (15-dic-2026)

Lo que se fija ANTES de ver el pico de B en datos. Tras desblindar no se cambia nada de esta lista por lo que se vea en
el pico; si aparece un error, se arregla, se documenta aquí con fecha y se dan los dos resultados (antes y después).
Detalle y números de cada comprobación: `analisis_produccion.md`, "15-dic".

## 1. Qué se mide y qué se desblinda

- **Cantidad:** Y_reco = N_K / N_haz en datos frente a la simulación con el mismo procedimiento (decisión del 1-dic: B
  como comparación datos/MC), para el haz de pi (clase pi reconstruida, `piCut = 1`) a **3, 6 y 7 GeV**; datos/MC de
  Y_reco y comparación con los modelos por pesos (QGSP_BERT 10.6 nominal, FTFP_BERT 11.2, Bertini).
- **Se desblinda:** N_K, Y_reco y datos/MC del haz de pi en los tres periodos (`measB_data.C`, `blind = 0`).
- **Haz de K: no va a la publicación** (usuario, 3-dic: no es control de la eficiencia, las K del haz no se paran). Se usa
  solo para comprobaciones dentro de la muestra: escala y resolución del momento del mu con el BDT (pico de 236 MeV/c);
  la escala ajustada ya sale a ciegas (6 GeV 1,019 +- 0,001, 7 GeV 0,993 +- 0,001; haz pi 1,013 / 1,008). A 3 GeV no hay K
  etiquetadas en datos (la BI no separa p de K; haría falta el TOF).
- **Cantidad:** el nivel reconstruido (Y_reco datos/MC y modelos), según la decisión del 1-dic (B como comparación datos/MC
  con el mismo procedimiento). La cantidad corregida (K+ parados por pi+ que entra en el TPC) queda para después.

## 2. Código y muestras

- highlandPD `phase2/minitrees` en `4c31961` (macros), pasada del MC **d01l** (código `0353406`: `dEdxMCCorrection`
  modelo 2 con TRUESAT 0,2 5, tabla `dEdxMC_charge.dat`) y datos **d01k** (código `8c61dde`: escala de la carga por run
  `dataChargeScale.dat`, recombinación de datos). Ficheros en `claude/files/minitrees`:
  MC `mc/xs_v100to105d01l.root` (6 GeV), `mc/xs_3GeV_v100to102_d01l.root`, `mc/xs_7GeV_d01l.root`;
  datos `data/xs_data_{3,6,7}GeV_d01k.root`.
- Datos usados: los runs de `filelist_data_{3,6,7}GeV_runs.txt`; a 6 GeV los 5758-5760 no tienen Cherenkov y quedan fuera
  (25 % de los eventos); a 7 GeV, 5141-5174 y 5181-5815 juntos (compatibles en las bandas, 1,4 sigma).

## 3. Selección

- Beam slice, calidad del haz con SCE (`beam_quality_sce`), haz e/mu/pi de la BI reducido a la clase pi reconstruida
  (e: CNN EM del primario > 0,8; mu: final empalmado > 550 cm).
- Candidato: `cand_level >= 1`, 0 <= chi2_mu < 20, caras > 10 cm, extremos a > 10 cm de los huecos en z (`gapCut 10`),
  guardado completo, p de rango 150-400 MeV/c.
- **BDT `opt_bdt_l_cal` > 0,23 / gemelo `opt_bdt_l_cal_h1` > 0,20** (10 entradas: `as_mean5_cal, k_dedx, k_n, cnn_michel,
  michel_own, nmich10, cosbeam, dedx_stop, ar_charge10_cal, intpeak`), k-fold por clave de evento con
  `kfoldRef = mc/xs_v100to105d01l.root`; en datos, paridad de la entrada.

## 4. Ajuste

- p de rango 150-400 MeV/c, 50 intervalos de 5 MeV/c. Señal: forma del MC del mu de K; pi de K -> pi pi0: forma del MC;
  fondo: plantilla del MC x N (1 + a u), u = (p - 150)/100 (`bkgMode 2`); escala del momento libre (`freeScale 1`).
  **Desde el 15-dic (después de desblindar, sección 9): fondo = plantilla alisada (exp(pol3)) x N (1 + a u) (`bkgMode 4`).**
- **Desde el 15-dic (fase 0.2): la configuración nominal está en `test/phase2/measB_nominal.cfg`** y se corre con
  `measB_run.C` (copia el fichero entero, las variantes y los hashes de highland, highlandPD y la nota en el log):
  `root -l -b -q '<highlandPD>/test/phase2/measB_run.C+("<highlandPD>/test/phase2/measB_nominal.cfg",<p>[,"clave=valor,..."])'`
  desde `claude/files/minitrees`. Comprobado: los tres periodos dan logs idénticos a `data/measB_data_{3,6,7}GeV_d01l_unblind.log`
  y la variante `bkgMode=2` a 7 GeV, idéntica a `_tplbkg_unblind.log` (30 s por periodo). Un cambio del nominal = un commit
  del .cfg con su entrada en la sección 9.
- Comandos antiguos (uno por periodo, MC del mismo periodo; equivalentes):
  `measB_data.C+("<MC>","data/xs_data_<p>GeV_d01k.root","mc/opt_bdt_l_cal/dataset/weights/bdt0_BDT.weights.xml",0.23,
  "mc/opt_bdt_l_cal_h1/dataset/weights/bdt0_BDT.weights.xml",0.20,"mc/xs_v100to105d01l.root",<blind>,0,1,1,2,0.8,550,10,"",0,4357,"data/measB_spectra_<p>GeV_d01l.root")`.

## 5. Comprobaciones hechas a ciegas (15-dic)

- Cierre con pseudo-datos (v106-v109 d01l): N_K -9,2 % (-1,0 sigma), pulls de anchura 1,05-1,10. chi2 de los pseudo-datos
  117/45: los chi2 de los datos (116 / 98 / 87) son normales para esta plantilla.
- Bandas laterales tras el BDT, datos/MC (150-190 / 260-400): 3 GeV 1,02 / 1,02; 6 GeV 1,17 / 1,05; 7 GeV 1,30 / 0,98.
  La banda baja (77 % pi que paran) sube con el momento; no es la BI ni el trigger; ±30 % de pi en los pseudo-datos mueve
  N_K < 5 %.
- Error estadístico esperado de N_K en datos: 8,7 % / 9,0 % / 9,9 % (3/6/7 GeV).

## 6. Sistemáticos (método fijado; el tamaño puede afinarse después sin mirar el pico)

| fuente | método | tamaño actual |
|---|---|---|
| eficiencia del BDT, lado K (inicio) | protones secundarios que paran, fracción sobre el corte datos/MC | 0,96 / 1,02 / 1,06 +- 0,05-0,07 |
| eficiencia del BDT, lado mu (parada, Michel) | cósmicos con T0, todo el MC | 0,94 +- 0,09 (plano con el umbral; Michel datos/MC 0,81-0,88) |
| forma del fondo (pi que paran) | pseudo-datos con pi x0,7 / x1,3 | < 5 % |
| modelo del ajuste (15-dic, nominal = fondo alisado) | variantes: fondo (alisado de grado 2 y 4, plantilla sin alisar), señal (CB doble, anchura libre), rango (desde 170 y 190) | Y: 4,8 / 4,5 / 10,1 % (3/6/7 GeV); cocientes dobles 6/3 3,3 %, 7/3 9,3 % (detalle abajo) |
| estadística de las plantillas del MC | réplicas | 5,3 % |
| r (MC) | estadística del MC | 3,9 % |
| transporte de las K | ruido común a los modelos | ~1 % |
| escala del momento | libre en el ajuste | dentro del estadístico |

- **Lado mu del BDT (Michel), 15-dic (usuario):** sin corrección. En Y_reco de cada periodo, sistemático del 9 % (cósmicos
  con T0, 0,94 +- 0,09), a afinar con los mu del haz de 1 GeV (sección 7). En los cocientes entre momentos (6/3 y 7/3 GeV) la
  parte común de la eficiencia datos/MC se cancela; queda solo la que cambia con el periodo (calibración por periodo, RCE
  perdidos a 6 GeV), acotada por los cósmicos de cada periodo (0,84 +- 0,16 / 1,02 +- 0,13 / 1,06 +- 0,20, compatibles
  con un valor común).
- **Modelo del ajuste, 15-dic (logs `data/measB_data_{3,6,7}GeV_d01l_{tplbkg,cb_b4,cbw1,lo170,lo190,deg2,deg4}_unblind.log`;
  pseudo-datos `mc/measB_mock_d01l_fit_*.log`).** Cambio de datos/MC (Y_reco) respecto al nominal, en %, a 3 / 6 / 7 GeV
  (las variantes con la CB usan el mismo ajuste en el MC, ajuste/ajuste):
  fondo: grado 2 +1,9 / +4,4 / +0,8; grado 4 +4,7 / +2,3 / +1,1; sin alisar +3,9 / +2,3 / +5,3. Señal: CB +0,1 / -1,1 / +2,5;
  CB con anchura libre +0,2 / +1,9 / +8,8. Rango: desde 170 -0,8 / -0,3 / +3,9; desde 190 +0,6 / -0,7 / +9,0.
  Regla: por categoría, el mayor cambio; en las variantes que quitan datos o liberan parámetros se resta en cuadratura la
  dispersión estadística esperada (Barlow: raíz de la diferencia de los cuadrados de los errores). Resultado: fondo 4,7 / 4,4 /
  5,3; señal 0,1 / 1,1 / 2,8; rango 0,8 / 0,3 / 8,1; **total 4,8 / 4,5 / 10,1 %**. En los cocientes dobles, variante a variante
  (correlados): fondo 2,5 (6/3) y 3,6 (7/3); señal 1,7 y ~3; rango 1,3 y ~8; **total 3,3 % (6/3) y 9,3 % (7/3)**, frente a
  10,9 y 12,1 % de estadística. Pseudo-datos (MC, verdad conocida), cambios respecto al nominal: CB -3,6, anchura libre -1,3,
  desde 170 -3,6, desde 190 -1,6, grado 2 +3,7, grado 4 +4,1 %: mismo orden que en datos, salvo la subida de 7 GeV al quitar
  la parte baja (en pseudo-datos no aparece): **a 7 GeV la zona de 150-190 (exceso de trazas cortas en datos, bandas 1,30)
  tira de N_K hacia abajo**. Es lo que domina el sistemático de 7 GeV; se reduciría entendiendo ese exceso.
- **3 GeV como control** (decisión del 2-dic, confirmada el 15-dic): cociente doble con 6 y 7 GeV.

### 6b. Sistemáticos del detector y del haz: pendientes (15-dic, comentario del usuario)

La tabla de arriba es sobre todo del procedimiento. Faltan, con su método (control en datos, nunca variación a mano):
- **Denominador / haz:** composición de la clase pi en datos frente a MC (mu y e que quedan, K y p mal identificados;
  eficiencia del Cherenkov por run; configuración del trigger por run): medir la fracción de mu (traza larga) y de e (CNN EM)
  en datos y MC por periodo. Espectro del momento del haz (BI). Interacciones antes del TPC (inicio del primario en z).
  No se cancela en los cocientes (depende del momento).
- **Calorimetría:** propagar el cierre que queda de la calibración (k_dedx 1,05-1,08, dedx_stop ~0,97, escala por run) a la
  eficiencia del BDT con variaciones del modelo de corrección dentro de lo medido; vida media y recombinación por periodo.
- **Reconstrucción:** trazas rotas (huecos entre APA, `brokenTracksAnalysis`), mu no separado de la K (kink perdido), mu
  como cascada; tasa datos/MC con cósmicos que paran y mu del haz de 1 GeV.
- **Estado del detector por run:** RCE perdidos (6 GeV), canales muertos: estabilidad de Y_reco por run.
- **SCE geométrico:** caras, gapCut y p de rango (`SCEGeometricVariation`, mapa con su incertidumbre).
- **Pileup y cósmicos por evento:** tasa datos/MC (fuera de la slice 0,5 a 6 y 7 GeV): afecta al fondo y a la slice.
- 3 GeV (datos/MC 0,945 +- 0,090) mide en conjunto lo que no es producción; en los cocientes solo cuenta la parte que
  cambia con el momento.

### 6c. Estado de los sistemáticos de B (15-dic, tabla viva; norma: pesos y variaciones de highland con toys)

| fuente | método | tamaño | peso/variación de highland | estado |
|---|---|---|---|---|
| modelo del ajuste | variantes del ajuste | 4,8 / 4,5 / 10,1 %; 6/3 3,3 %, 7/3 9,3 % | (variantes del ajuste) | hecho |
| sesgo del fondo alisado | toys con remuestreo del MC (`measB_toys.C`) | -0,4 a -2,4 / 0 a -1,2 / -2,7 a -5,5 %; cobertura 0,93-1,00 | (toys) | hecho: cubierto por el sistemático del fondo (decisión del usuario, 15-dic) |
| forma del fondo (pi que paran) | pi x0,7 / x1,3 | < 5 % | no | a mano: rehacer como peso |
| estadística de las plantillas | réplicas | 5,3 % | (toys) | hecho |
| r (MC) | estadística del MC | 3,9 % | no | hecho |
| escala del p del mu | libre en el ajuste | en el estadístico | no | hecho |
| BDT, lado K | protones secundarios que paran | 0,96 / 1,02 / 1,06 +- 0,05-0,07 | no | medido; pasar a variación |
| BDT, lado mu (Michel) | cósmicos con T0 | 0,94 +- 0,09 común | no | medido; afinar con 1 GeV |
| eficiencia del BDT sobre la señal | Y datos/MC frente al umbral 0,10-0,40 (`measB_thr.C`, bootstrap) | pendiente 3 GeV -2,1 sigma, 6 y 7 GeV planas | no | medido; decidir sistemático |
| calorimetría | residuos de la calibración (modelo 2, escala por run) | — | `dEdxVariation`, `RecombinationVariation` (tamaños de la tesis) | por hacer |
| vida media | escala por run | — | `LifetimeVariation` (no registrada en xs) | por hacer |
| trazas rotas | huecos de las APA (`beam_endz`) | — | `BrokenTrackWeight` (tesis) | por revisar |
| traza y emparejamiento del haz | truncamiento (nota de 1 GeV) | c = 1,71 +- 0,26 | `BeamPartIdEffWeight` (meanMCANA en %) | por arreglar/rehacer |
| SCE geométrico | ±8 % del mapa | — | `SCEGeometricVariation` | por revisar (doble corrección) |
| mu en la clase pi | subclases y final en z | mu x1,65-1,75; Y_reco x0,96 en los tres | `BeamCompositionWeight` (inútil tal cual) | medido; falta el peso |
| sección eficaz de los pi del haz | final en z | por cuantificar | no existe (tipo Geant4Reweight) | visto; por hacer |
| raspado del tapón | región XY | 0,30 MC / 0,35 datos (1 GeV) | no existe | por hacer |
| momento del haz | BI | — | `NominalBeamMomWeight` (tesis) | por revisar |
| e en la clase pi | CNN EM | x1,17 / 0,94 / 1,09 | (peso de composición) | medido |
| pileup y cósmicos | tasa datos/MC | fuera de la slice 0,5 (6, 7 GeV) | no | por hacer |
| estado del detector por run | estabilidad de Y por run (run 5146) | — | no | por hacer |
| transporte de las K | pesos por trayectoria | ~1 % | pesos en la macro | tamaño por fijar |
| modelos de producción | pesos | (lo que se mide) | `KaonProductionModels` | hecho |

## 7. Regla para 1 GeV (fijada antes de desblindar)

Las muestras de control de 1 GeV (mu y protones del haz) solo pueden cambiar el **tamaño** del sistemático de la
eficiencia del BDT. Si dan un cociente datos/MC incompatible con el usado aquí (> 2 sigma), se aplica como corrección con
el mismo método (fracción sobre el corte), se documenta y se dan los dos resultados.

## 8. Después de desblindar

1. Correr los tres periodos con `blind = 0` y guardar los logs como `data/measB_data_<p>GeV_d01l_unblind.log`.
2. Primero mirar el chi2, la escala y los residuos en la ventana; después Y_reco.
3. Nada de lo de arriba se cambia por el valor de Y_reco.

## 9. Cambios después de desblindar

- **15-dic: MC de 6 GeV = v100-v109** (`mc/xs_v100to109d01l.root`) en vez de v100-v105. Motivo: estadística de la plantilla
  (decisión del usuario: no hay más MC; usar todo el que hay), no el valor de Y. Resultado con v100-v105: datos/MC 0,862 +-
  0,086 (log `data/measB_data_6GeV_d01l_mc6_unblind.log`); con v100-v109: 0,915 +- 0,074 (nominal ahora,
  `data/measB_data_6GeV_d01l_unblind.log`). k-fold: v106-v109 no entrenaron el BDT (paridad de la entrada).
- **15-dic: fondo del ajuste = plantilla del MC alisada (`bkgMode 4`)** en vez de la plantilla tal cual (`bkgMode 2`).
  Motivo: la plantilla del fondo lleva las fluctuaciones del MC (no hay más MC) y el ajuste no describía los espectros
  (chi2/ndf 115,8 / 63,2 / 86,7 a 3/6/7 GeV); con pseudo-datos (d01l, v106-v109) el alisado da chi2 42,6/45 y pulls 1,01-1,07
  (frente a 117 y 1,10), el mismo N_K (479 frente a 479, verdad 527) y un error menor (8,1 % frente a 8,9 %). Decisión del
  usuario. Datos/MC (Y_reco) antes -> ahora: 3 GeV 0,982 +- 0,098 -> 0,945 +- 0,090; 6 GeV 0,915 +- 0,074 -> 0,894 +- 0,071;
  7 GeV 0,936 +- 0,106 -> 0,889 +- 0,094; chi2 54,4 / 42,2 / 57,0. Cocientes dobles 6/3 0,932 -> 0,945 +- 0,103, 7/3 0,954 ->
  0,940 +- 0,114. Logs: nominal `data/measB_data_{3,6,7}GeV_d01l_unblind.log` (= `_b4_`), el anterior `_tplbkg_unblind.log`.
  Variantes para el sistemático del modelo del ajuste: la plantilla sin alisar y la Crystal Ball doble con colas fijas
  (`_cb_b4_`, MC con el mismo ajuste: 0,946 / 0,884 / 0,911).
- **15-dic, noche: pesos del haz (corrección nominal + sistemático por toys; decisión del usuario).** Pasada d01lw (justIN
  24118, 650/650, badopen 0; copiada por el usuario con xrdcp a `/exp/dune/data/users/miagarc/d01lw_24118`, rsync y
  `NOFETCH=1 fetch_ana.sh`). Sin pesos reproduce la d01l exactamente (`data/measB_data_*_d01lw_w0.log` = nominal salvo el
  nombre del fichero). Datos/MC (pi) sin -> con corrección (`_w2.log`): 3 GeV 0,945 +- 0,090 -> 0,977 +- 0,097; 6 GeV 0,894
  +- 0,071 -> 0,927 +- 0,075; 7 GeV 0,889 +- 0,094 -> 0,907 +- 0,101. Cocientes dobles 6/3 0,945 -> 0,949, 7/3 0,940 -> 0,928.
  Sistemático del haz (100 toys, el peso del toy sustituye a la corrección; `measB_beamsyst_d01lw.log`): 0,84 / 0,69 / 0,56 %;
  cocientes 1,12 / 1,01 %. Por peso (`_w1c{1,2,4}.log`): composición +4,7 / +3,5 / +2,2 %, identificación +0,3 / -0,9 /
  -1,6 %, momento -1,1 / -0,6 / -1,3 %. Haz de K: 6 GeV 0,772 -> 0,766 (93 toys válidos), 7 GeV 1,116 -> 1,041.
  **Decisión del usuario (15-dic noche): la corrección pasa a nominal** (`beamW = 2` y MC d01lw en `measB_nominal.cfg`;
  `measB_run.C` reproduce los `_w2.log`, logs `data/measB_data_*_nominal_w2.log`).
