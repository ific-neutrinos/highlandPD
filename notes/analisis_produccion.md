# Análisis de producción de K+ (secondaryKaonProductionXS): estado detallado y resultados

Movido de CLAUDE.md el 23-nov-2026 (sin cambios de texto).

## Estado para retomar (24-nov-2026)

- **3-dic, tarde: K+ como proyectil en Geant4 11.2 (`tools/g4models` de la nota, `kaonprod_kplus_summary.txt`, technote
  `1a11aac`; el `IsApplicable` de Hadr09 no dejaba kaones a BERT: arreglado).** K+ lentas (T < 500 MeV) por colisión
  inelástica: 3 GeV/c BERT 0,284, FTFP 0,064; 6 GeV/c BERT 0,230, FTFP 0,044, FTFP_BERT 11.2 0,075; 7 GeV/c BERT 0,222,
  FTFP_BERT 11.2 = FTFP 0,043. **Factor 3-5 entre BERT y FTF.** En todas las listas los kaones usan BERT por debajo de la
  transición: a 3 GeV dispersión 0 entre listas (pero sin garantía de que BERT acierte). El MC (10.6) da 0,184/0,25 mu de K
  por K+ a 6/3 GeV (cociente 0,74, como BERT 0,81; FTFP_BERT 11.2 daría ~0,26): parece BERT a 6 GeV en la 10.6, por
  confirmar (correr 10.6 en FNAL con K+). Consecuencia: el rendimiento absoluto del haz de K NO es un control limpio de la
  eficiencia (la física de K+ lenta es incierta en un factor de varios); los cocientes dentro de la muestra sí
  (BDT/preselección, escala y resolución del momento). A cambio, el haz de K a 6-7 GeV discriminaría 10.6 (BERT) frente a
  11.2 (FTF) mucho más que el de pi (+14/-20 %): medida de física en sí. Pendiente: pesos por modelo con K+ proyectil.
- **3-dic: K -> K -> mu del haz de K como control (`measB_kbeam_clean.C`, logs `measB_kbeam_clean_{3,6,7}GeV.log`; señal =
  signal muon con KOrigin 3; sin BDT ni variables de la K; slice, calidad, preselección, ventana 205-240).** Solo con
  cortes del lado del mu no sale limpio: pureza de K->K->mu 0,19 -> 0,47 a 3 GeV (70 -> 31 en v1_00 entero; datos con
  15.600 triggers de K: 714 -> 316), 0,08 -> 0,24 a 6 GeV, 0,05 -> 0,18 a 7 GeV (cinco cortes al 80 %). `ar_nmichel10` no
  separa (0 siempre), `michel_own` poco; `cnn_michel`, `dedx_stop` y `ar_charge10` sí. La madre forzada es la K true en
  el 34-52 %. Uso: (1) escala y resolución del momento con el BDT (pureza ~0,9 a 3 GeV, el sesgo de las variables de la K
  no importa para el pico); (2) lado de la K: sin muestra limpia, haría falta restar el fondo por bandas laterales.
- **3-dic: eficiencia de B frente al momento del haz (grupo e/mu/pi, con slice y calidad del haz; logs `check3GeV_0_d01g.log`,
  `check7GeV_{0,1}_d01f.log`, la línea de 6 GeV es la de referencia).** Preselección/señal true: 3 GeV 0,510 (225/441), 6 GeV
  0,418 (1614/3858), 7 GeV 0,385/0,354; BDT/preselección casi constante (0,378, 0,361, 0,338/0,360); total 0,193, 0,151,
  0,130/0,127. El denominador ya exige slice y calidad (measB_mock.C): la diferencia NO es la fracción de beam slice
  (lo dije mal al usuario) sino la reconstrucción y preselección del mu (más actividad a más momento). Para el cociente doble:
  el MC tiene que reproducir esa tendencia; comprobarlo en datos.
- **3-dic: fondo de mu de K de B en truth (`skim_kmubkg.C`, `skim_kmubkg_v100d01.log`; v1_00, mu reconstruido en la beam
  slice, sin calidad del haz ni BDT).** Señal 837, cascada antes del TPC 83, pileup 85. (1) **Pileup:** dt no pequeño
  (69 % entre 0,1 y 1 ms, 24 % entre 10 y 100 us; mediana -25 us); desplazamiento en x esperado mediana 35 cm (medido 44 cm),
  pero solo el 5 % cruza el cátodo y ninguno queda fuera de |x| < 360 ni de la ventana: **los hits fuera de los límites no
  sirven**. La comprobación en datos es la tasa de pileup (trazas del haz por la cara frontal desplazadas en x, datos/MC).
  (2) **Cascada antes del TPC:** el haz acaba en z mediana -34 cm (10-90 %: -49, -1); el primario de la slice nunca es el
  haz (K+ 17 %, pi+ 20 %, gamma 20 %, p 14 %); **>= 2 cargadas en tiempo entrando por la cara frontal en el 86 % (señal 0 %)**,
  >= 2 de ellas en la slice 45 %: la idea del usuario (actividad al principio del TPC) separa en truth. Uso: control de la
  tasa (datos/MC) más que corte (quitaría ~1,3 % de los seleccionados). Pendiente: verlo tras calidad del haz y en reco.
- **27-nov, noche: truth de C con la cadena completa (highlandPD, `TrueKChain`).** Por candidato (`cand_truekc_*`) y por signal muon (`truekc_*`): trozos, longitud total, elásticas > 20/30 grados (trayectoria de cada trozo), quasi-elásticos > 20/30 (ángulo madre-hija), los mismos por debajo de 400 MeV, la mayor y su energía, energía inicial. Selección sin cambios. En 50 ficheros locales (26 K): 1,69 trozos y 77 cm por K, 15 quasi-elásticos y 2 elásticas > 20 grados. **No está en la pasada d01c que corre ahora** (lanzada con `8215977`): entra en la siguiente, junto con el extremo lejano de la forced mother para A. **Extremo lejano añadido** (`cand_fmc/fmk_farz`, `_farbeam`: distancia a la traza del primario de la beam slice, `_farvtx`: al vértice; -1 sin beam slice): selección sin cambios; en los 50 ficheros locales no hay K de A con forced mother correcta (6 casos, secundarias y pileup a 22-309 cm), así que la separación se medirá con la siguiente pasada. Siguiente pasada de FNAL: highlandPD con `TrueKChain` y el extremo lejano.
- **27-nov, noche: definiciones decididas por el usuario (las tres recomendaciones).** B, A y C como en CLAUDE.md; escritas en la nota (`571f7d5`). `measB_mock.C` da ya la cantidad publicada: pi+ 0,0742 +- 0,0096 (verdad 0,0716, +3,6 %, 0,27 sigma; pulls +0,12 / 0,88), K+ 0,294 +- 0,073 (verdad 0,278, +5,7 %). Siguiente para C: truth de los pasos K+ -> K+ y de los codos de los trozos anteriores en el análisis (trayectorias en los minitrees; cambio del análisis, no del módulo).
- **27-nov, noche: números para las decisiones de definición (punto 2 de `camino_prd.md`).** (B, `def_measB_truth.C`, seis bloques) rendimiento true de mu de B por pi+: todas 0,0460; que llegan al TPC (final true a z > 0, 90,8 %) 0,0462; con calidad del haz 0,0486 (+5,1 % frente a las que llegan); con la K parada en el volumen activo 0,0459 (-0,6 %). Por K+: 0,1858 y 0,1863 con calidad (+0,3 %). El salto 0,25 -> 0,48 % de antes era de eficiencia (mu seleccionados), no del rendimiento true. (A, `skim_beamsurvivor_v100s.log`) 43.696 interacciones de pi+ en el FV, 3.423 K de la primera (0,0783 por interacción); r > 0,9 en 4.919 (11,3 %); K de supervivientes directos con r > 0,9: 374; con la visibilidad medida, ~8 % de las interacciones son invisibles y sus K ~7,6 % de A: la multiplicidad "visible" sería un 8-17 % mayor que la estricta. (C, `skim_kk_steps.C` sobre el truth skim de v1_00) el 50 % de las K que paran tiene al menos un paso quasi-elástico K+ -> K+ en su cadena (3.499 pasos en 4.703 K); ángulo mediano 37 grados; 2.432 pasos con la K madre por encima de 400 MeV y 1.067 por debajo; recorrido medio 161,5 cm por K que para (41 cm el trozo final); sección eficaz quasi-elástica vista por las K que paran: 158 mb por encima de 20 grados, 128 por encima de 30 (todas las T), del orden de la elástica supuesta.
- **27-nov, noche: revisión de coherencia de la nota técnica (`2fe28ad`) y hoja de ruta hasta PRD (`notes/camino_prd.md`; primero se hizo como "revisión tipo PRD", el usuario aclaró que quería lo que falta para mandarlo).** Corregido: (1) factor MC -> datos: los datos son 438.420 disparos = 1,196 x seis bloques; hoy se había dividido por 1,196 en measC_pairs/compare/fm/mock y en la proyección de measB_mock (B: ~6 % por pi+ y ~11 % por K, no 7 y 14 %; C: 662 parejas correctas en datos, no 385); (2) selección fuera de la beam slice regenerada con el eje a 80 cm (`technote_cutflow`, `xs_nminus1`, `xs_viewloss`, `technote_effpur`, figuras; logs `*_v100to105d01b.log`): fin de cadena 6,3 % / 16,3 %; la pérdida del resumen es nula al final pero 14 % de B fuera en la muestra del ajuste; (3) truth: la elástica de Geant4 no crea partícula (la frase decía lo contrario), A exige la interacción en el FV, tiempos del pileup (ya guardados: raíces entre -3 y 2 ms, 1 % a < 10 us) y capas A'/B', irreducible de la opción a a nivel de signal muons (8,8-11,8 %), definición de C, composición en seis bloques (`technote_truth_composition.C`); (4) capítulos nuevos: muestras, viabilidad de A, medida C. Pendiente para A (no está en d01c): guardar el extremo lejano de la forced mother para separar primera interacción de secundarias.
- **27-nov, noche: pseudo-medida C montada (`measC_mock.C`), a la espera de los xs_*d01c.** Blanco fino, una dispersión por K: sigma(> theta) = N_K dispersadas / (n_Ar suma de L), n_Ar = 2,104e22 cm^-3. Reco: parejas = mu del BDT (dentro, p en la ventana) + forced mother más cercana (traza, < dMax, chi2 K < chi2 p, L > lMin); dispersión si angmax (a > rrMin de la parada) o el ángulo con el trozo anterior (< 3 cm) > theta (10, 20, 30 grados). Corrección c = sigma_true/sigma_reco del MC (truth: K madre de todos los signal muons con trayectoria, longitud true, algún paso > theta). Probada en los 50 minitrees locales (corre; 13 K madre por mitad, sin estadística). Estimación grosera de estadística (sin medir aún; corregida el 27-nov por la noche, antes se proyectaba con 1/1,196): ~660 parejas correctas en datos x ~25 cm = ~1,7e4 cm de K; con sigma(> 20 grados) ~150 mb (supuesto), ~50 dispersiones: error estadístico ~14 %. Ojo: entre puntos de la trayectoria true (~2 cm) la dispersión múltiple ya da 2-6 grados, así que theta = 10 está contaminado; usar >= 20.
- **27-nov: ¿B es publicable? (pregunta del usuario).** Respuesta: posible sí; publicable como rendimiento de K+ en reposo por pi+ en blanco grueso de argón para validar modelos de Geant4 (Bertini/FTF difieren x1,6-1,8 frente a ~10-15 % de error total), si se controlan: (1) dependencia del modelo de la eficiencia (r ~ 7; fracción en la beam slice, cinemática de las K): repesar o muestras con otros modelos, quizá definir B en una aceptancia; (2) validación en datos de las entradas del BDT (Michel con mu cósmicos que paran, carga al inicio con protones que paran); (3) escala del p de rango (el sistemático mayor, 3-6 %) con mu que paran, y pureza del PID del BI. Otras energías (3, 7 GeV) la refuerzan.
- **27-nov, noche: sistemáticos del ajuste de B, primera mirada (`measB_syst.C`, `measB_syst_v100to105d01b.log`; nota `5_measB`, sección fitsyst).** Misma medida simulada, una variante cada vez. e/mu/pi (error estadístico 13 %): fondo exp(pol3) -7,5 %, (p-p0)^k exp -4,3 %, (1-exp) exp -4,5 %; rango 150-350 -7,0 % (160-400 y 170-380 ~0); bins 2,5 -8,5 %, 10 +4,5 %; K->pipi fijo +0,6 %, sin él 0 (en este cuarto el pico ajustado sale 0); escala del mu +1 % -6,0 %, -1 % +2,8 %; resolución +2 MeV/c +3,5 %; BDT 0,15 -2,1 %, 0,23 -1,3 % (N_K cambia +-25 %). K: dominado por fluctuaciones (29 mu de K, hasta -34 %). Rehacer con v1_06-v1_09 de pseudo-datos; escala y resolución del p de rango a fijar con mu que paran en datos.
- **27-nov, noche: pseudo-medida B (`measB_mock.C`, `measB_mock_v100to105d01b.log`; sustituye a `mockB.C`).** Beam slice, calidad SCE, BDT final, ajuste mu de K + pi de K->pipi + exp(pol2), r = (mu de B true en eventos con calidad)/(mu de K del espectro) del MC, resultado por partícula del grupo y por pi+ (fracción de pi medida con la matriz; empalme con las hijas porque los xs_*d01b no tienen beam_reach). MC = entrada%4 == 1, PD = entrada%4 == 3 (la mitad par entrenó el BDT). **e/mu/pi: N_K = 164 +- 21 (true 172, -4,8 %); R por pi+ = 0,0502 +- 0,0065 (13 %), verdad 0,0474: cierre +6,0 % = +0,43 sigma; pulls en 10 trozos media +0,18, anchura 0,89.** Fracción de pi: PD true 0,8283, corregida 0,8310 (sin corregir 0,8785). K: R = 0,186 +- 0,046 (25 %), verdad 0,189, cierre -1,6 %; pulls +0,06 / 0,78. r = 7,1 (e/mu/pi) y 8,6 (K): la eficiencia total (incluye fuera de la beam slice) es ~14 % y ~12 %. A la estadística de los datos (PD = 91.615 eventos, datos ~438.420 = 4,8 veces) el error del ajuste sería ~6 % (e/mu/pi) y ~11 % (K) (corregido el 27-nov por la noche: antes se tomaron 306.000 disparos, dividiendo por 1,196 en vez de multiplicar).
- **27-nov, noche: variables para las pseudo-medidas B, C y A (antes de la pasada de FNAL sobre v1_00-v1_09; decidido con el usuario).** (1) C, dispersión reconstruida de la madre K (`cand_fmc_/fmk_angmax`, `_angmax_rr`: mayor ángulo entre cuerdas de 3 cm de la trayectoria y su distancia a la parada; solo trazas: las forzadas no tienen puntos ni hits con posición 3D) y trozo anterior (`_prevdist`, `_prevangle`, `_prevlength`, `_prevtruesame`: Pandora parte la K en una dispersión grande). (2) C, truth de la dispersión de la K madre con su trayectoria true (`TrueTrajPDGs: [321, -321]`; `muCandUtils::TrueScatter`): `cand_truek_angmax`, `_keatmax`, `_ke0`, `_n10/_n20/_n30`, `_ntrj` y lo mismo en `truth` (`truek_*`); la trayectoria guarda ~1 punto cada 2 cm (K de 87 cm: 38 puntos): ángulos de 2-6 grados entre puntos por dispersión múltiple. (3) A, interacción del haz a lo largo de su traza (`muCandUtils::BeamInteraction`, como `skim_survivor_reco.C`): `beam_kinkmax`, `_s`, `_z`, `beam_peakmax`, `_s`, `beam_int_s/_z/_kink/_dedx` (primer punto con codo > 1 grado y dE/dx > 15 a < 2 cm), `beam_nhits`. (4) `hasslice`, `beam_quality_sce`, `beam_reach` copiados al árbol `truth`. Selección sin cambios (niveles idénticos en 50 minitrees); 500 eventos en 47 s con 3 trozos.
- **27-nov: medida C, forced mother (highlandPD `310615b`, `measC_fm.C`).** Propuesta del usuario: como la forced daughter de la tesis exigía un criterio de mu, la forced mother debe exigir uno de K. Dos opciones: (1) K preseleccionada (chi2 y similares) + mu hija o forzada con BDT bueno (umbral más suelto); (2) mu del BDT + forced mother con requisitos de K. Y, como C no usa el ajuste del momento, tras el BDT se corta en el momento del mu y de los que sobreviven se buscan los que tienen madre o madre forzada. `muCandUtils::ForcedMother`: partículas con un extremo a < 10 cm del inicio del mu (trazas o con traza forzada); se guardan la más cercana (`cand_fmc_*`) y la de menor chi2 de K (`cand_fmk_*`) con distancia, longitud, chi2 de K, p y mu con la parada en el extremo cercano, dE/dx, hits, traza, si es la madre de Pandora y truth; `cand_fm_n`, `cand_fm_parentdist`. Selección sin cambios (niveles idénticos). En 50 minitrees locales (16 signal muons): la más cercana es la K madre en 6, la de menor chi2 de K en 1, `cand_k_*` en 4; la madre de Pandora casi nunca es la K (a 60-130 cm). `measC_fm.C` evalúa el BDT con SetBranchAddress (comprobado: 891 candidatos y 477 signal, igual que opt_flat3). **Falta correr el análisis en FNAL (con `beam_reach` y forced mother) sobre v1_00-v1_07** y aplicar `measC_fm.C` (mejor sobre v1_06-v1_07, independientes del entrenamiento del BDT, `oddOnly = 0`).
- **27-nov: medida C, BDT + K frente a parejas de la tesis (`measC_compare.C`, `measC_compare_v100to105d01b.log`).** Planteamiento del usuario: el BDT da buenos mu; ¿encontramos en esos eventos la K asociada y hacemos la pareja? Comparado con el buscador de parejas de la tesis (`secondaryKaonPairXS`, forced daughters, cortes de `macros/tesis/xs/selection.C`). Eventos impares de v1_00-v1_03 y v1_05 (`pair_v104d01.root` está vacío: hay que rehacerlo), x2 y a datos de 6 GeV. Pareja correcta: el mu es signal muon y la K es su madre true (BDT) o una K+ true (tesis). **BDT + K al inicio: 1.422 parejas en datos, 662 correctas (47 %); con la K traza con dE/dx: 1.365, 657. Parejas de la tesis: 4.138, 613 correctas (15 %); 892 de 1.437 (MC) con forced daughter, 79 correctas.** (Proyección corregida el 27-nov por la noche: datos = 438.420 / eventos impares usados = x 2,88; antes x 2/1,196.) Eficiencia parecida (C 2,4 frente a 2,2 %; A 4,4 frente a 4,4 %). Se complementan: parejas correctas de los dos 94, solo BDT 136, solo tesis 119 (MC, C); unión 1.005 en datos (3,6 % de C). El BDT solo mu: 2.116 en datos, 1.135 signal muons: en ~40 % de los signal muons del BDT no se encuentra la K madre al inicio. **Los números de la etiqueta reconstruida de `measC_pairs.C` (27,5/14,9 %...) están mal** (TTreeFormula); los buenos son los de `measC_compare.C`.
- **27-nov: medida C, definición del usuario:** sección eficaz elástica de K+ por encima de un ángulo, en K que se paran; hace falta longitud, buena calorimetría y buena pureza, con **selección estándar (no BDT)**: las dos trazas (K y mu) tienen que existir, emparejadas por Pandora o no (hija de Pandora o forced daughter, como `secondaryKaonPairXS`). Techo de la reconstrucción (árbol truth, v1_00-v1_05, MC -> datos de 6 GeV x 1/1,196): de 23.399 signal muons C, mu candidato (p de rango 100-600 en alguna población) 62,9 %, K traza buena (eff, pur > 0,5) 18,1 %, los dos 14,0 % = 3.270 (3.912 en datos); con longitud reco de la K > 10/20/30 cm: 3.846/3.670/3.377 en datos (corregido: antes proyectado con 1/1,196). `measC_pairs.C` rehecha: solo truth (techo), sin la parte de TTreeFormula. La K true mide < 5 cm en el 32 % de los casos. B: 2.329, A: 1.196 (MC, K > 10 cm). Las parejas de la tesis (solo hijas del haz) daban en v1_00 el 2,25 % de C con pureza 15 % (~530 en datos con los seis bloques).
- **27-nov: medida C, cuántas parejas K -> mu (`measC_pairs.C`, `measC_pairs_v100to105d01b.log`).** Truth (v1_00-v1_05): K madre reconstruida por algún PFParticle en el 48 % de los signal muons; con completitud y pureza > 0,5 el 23 % (B 26 %, A 29 %); traza 18 % (B 22 %, A 25 %); longitud true mediana de la K 18 cm (A 24 cm); la traza buena mide 0,92 de la true. Seleccionados (ventana, mitad impar x2, sin calidad del haz, todas las especies): **BDT dentro 954 mu de K (C), en el 58 % el candidato a K al inicio es la madre true; ~660 parejas en datos de 6 GeV** (corregido: antes ~460, proyectado con 1/1,196); cortes dentro 848, 42 %; fuera 178, 36 %. Etiqueta reconstruida (traza a < 10 cm del inicio con dE/dx en su extremo > 0/5/8/12): BDT 27,5/14,9/10,3/5,0 % de la señal, 17,6/8,2/6,8/3,9 % del fondo; pureza 53 % -> 64-68 %. La etiqueta pierde la mitad de las K madre bien encontradas: o no son traza o no tienen dE/dx en el extremo (k_dedx = -1). El BDT de 26-nov se evalúa desde opt_flat3 (evaluarlo con TTreeFormula sobre el microtree daba resultados erróneos, sin resolver).
- **27-nov, tarde: separación pi/mu/e del haz (`measB_beampid.C`).** e: CNN EM del primario > 0,8 (e 86 %, pi 2,1 %; con 0,5 pi 11,8 %). mu: alcance de la traza. Con las hijas del primario (MC v1_00-v1_05, corte z > 480): pi -> mu 1,5 %, mu -> mu solo 32,6 % (las trazas se cortan en los huecos de las APA y la continuación no es hija). Corrección con la matriz: sensibilidad ~0,7 % en total si cada elemento difiere un 10 % entre datos y MC. **Nueva variable `beam_reach`, `beam_reach_n`** (`muCandUtils::BeamReach`: empalme con cualquier partícula del evento que guardaría el módulo, extremo a < 30 cm, colineal cos > 0,95, varios trozos): en 50 minitrees locales mu alcance > 480 el 87 % (13 de 15), pi 1,6 %. **Hay que volver a correr `secondaryKaonProductionXS` en FNAL sobre v1_00-v1_09 con ella** (`xs_*d01c`). `v1_06` (11.612 ficheros, 116.120 eventos) y `v1_07` (6.984, 69.840) recogidos y validados (0 fallos).
- **27-nov: denominador de B para pi (decisión del usuario: opción b).** Grupo e/mu/pi con calidad SCE: pi 82,9 %, mu 10,6 %, e 6,3 %; señal 99,8 % de pi. Opciones: (a) por partícula del grupo / fracción de pi externa; **(b) por pi+, fracción de pi medida en el TPC** (e+ por CNN EM, mu+ traza larga sin interacción; corrección de las confusiones con el MC, pi que no interaccionan con la sección eficaz pi-Ar de ProtoDUNE); (c) por interacción inelástica de pi. Primera mirada (primario de la beam slice, MC v1_00-v1_05): mediana de `seltrk_length` pi 79, mu 207, e 119 cm; longitud > 400 cm pi 1,9 %, mu 24,6 %; `seltrk_CNNscore[1]` > 0,5 e 94,5 %, pi 11,8 %, mu 2,0 %. Los mu largos parecen partidos en el hueco de las APA (z ~ 230). Siguiente: separación sencilla con variables del primario (y sus hijas) antes de un clasificador.
- **27-nov: sección del BDT en el capítulo de selección de la nota** (`0bc0efd`).
- **27-nov, mañana: medida B con la calidad del haz con SCE.** `xs_v10Xd01b.root` (v1_00-v1_05, con `beam_quality_sce`) en local y juntados en `xs_v100to105d01b.root`; mismos eventos y en el mismo orden que los `xs_*d01` (comprobado), así que `opt_flat3` (entry) vale con ellos. Inicio del primario corregido por SCE: x -30,1 +- 4,2, y 422,8 +- 3,9, z 0,0 +- 0,3 cm (coincide con `pdUtils`). Pasa el 35,2 % de e/mu/pi (provisional 39,4 %; el 99 % de las que pasan la SCE pasan la provisional), K 39,1 %, p 44,4 %; quita casi todos los e+ (grupo con calidad: pi 82,9 %, mu 10,6 %, e 6,3 %). Macros `measB_*` con opción de calidad (`sce = 1` por defecto; `measB_spectrum` quality = 2) y tabla de composición por partícula true en `measB_spectrum`. Cadena de cortes: señal A+B 534, pureza en la ventana 34,3 %; rendimiento 0,48 % por partícula del grupo, 0,58 % por pi+. Ajuste (b) -6,0 %, con el pico Kpipi -4,5 % (e/mu/pi) y -1,6 % (K); funciones suaves -6 a -15 %. BDT (mitad impar x2): señal A+B 648, pureza 53,6 %, fondo bajo el pico -0,2 % (antes -4,6 %), ajuste 343 +- 31 (true 331, +3,5 %, 0,4 sigma), K 60 +- 11 (true 62, -3,4 %). Nota técnica (`0394d4d`): capítulo 5 entero con la calidad SCE, figura del BDT `measB_prange_in_bqsce_bdt`. Workflows `v1_08` = **23562**, `v1_09` = **23563** (lanzados el 27-nov, tarball `0808ff92`). `to_persistent.sh` saca el avance también al saltar (highlandAnalysis `7b42292`, sin push).
- **26-nov, final del día.** (1) **BDT final dentro** (`opt_bdt_final/dataset/weights/bdt0_BDT.weights.xml`, 10 variables, umbral 0,19, entrenado con la mitad par de `opt_flat3_v100to105d01.root`). Medida B con el BDT (`measB_spectrum_bdt.C`, mitad impar x2, calidad provisional, e/mu/pi): señal A+B 660 (cortes 554), fondo 2.580 (5.179), pureza en la ventana 53 % (34 %); el hueco del fondo bajo el pico -4,6 % (-0,8 sigma); ajuste (mu de K + pi de K->pipi + exp(pol2)) 342 +- 32 (true 338, +1 %), error ~6 % a la estadística de datos (cortes ~8 %); haz K pureza 74 %, ajuste -2,4 %. En la nota (`131aa6f`), con TODO de describir el BDT en el capítulo de selección. (2) **Selección hacia delante fuera** (`opt_fwd_out.log`): base 10 (+ `axis`, `clear`) 8,32/22,7 %; + `cosmiccrit` 5,74/13,5; + `slice_min` 5,10/12,0; + `ar_charge10` 4,90/10,5 (punto dulce, 13 variables); hasta 17 variables 4,45/10,0 (BDT de 32: 4,28/9,8). `cosmiccrit` aparcado (decisión 3.6): sin él habría que buscar sustitutos físicos. (3) `opt_flat3_v100to105d01.root` sustituye a `opt_flat2` (añade `ppdg`, `tproc`); `opt_flat2` borrado. (4) Copia a persistent: el usuario cambió el token en la máquina de la copia; `to_persistent.sh` usa ahora también un token de vault propio (`/tmp/vt_interactive_u<uid>`, highlandAnalysis `a07b356`, sin push); relanzada en una dunegpvm dedicada con `PD_TOKEN=none source setup_larsoft.sh`.
- **26-nov, noche: medida B (capítulo `5_measB` de la nota) y decisiones del usuario.** (3.1) B de momento solo en la beam slice (con calidad del haz fuera queda el 9 %); explorar recuperar el pileup y los eventos sin beam slice (idea: actividad en la región de entrada del haz, `NBeamRegionSpacePoints`, como calidad del haz sin beam slice). (3.2) El p se queda hasta tener todas las alternativas. (3.3) Selección: la que mejor funcione, el BDT (punto dulce dentro: 10 variables, `as_mean5,k_dedx,k_n,cnn_michel,michel_own,nmich10,cosbeam,dedx_stop,ar_charge10,intpeak`: B 4,20 %, A 7,73 %, frente a 3,99/7,54 con 34). (3.4) Señal de A con el haz interaccionando en el FV. (3.5) Opción a: sí, marcada para reevaluar. (3.6) `cosmiccrit` en el BDT de fuera: se deja de momento.
  - **Calidad del haz:** `pdUtils` usa el inicio del primario corregido por SCE (MC 6 GeV z 0,0 +- 0,2); el análisis va sin SCE (z ~ 30): añadido `beam_quality_sce` (`dc819c9`). Corte provisional sin SCE en `measB_*` (x -28,7 +- 4,17, y 422,4 +- 3,91, z 29,7 +- 0,59, cos > 0,95). Pasa el 39 % de e/mu/pi; dentro conserva el 76 % de la señal; fuera el 9 %.
  - **Composición** (fig. 20a): 100 % de la señal de pi+; mu+ y e+ = 21,5 % del denominador, 2,5 % de los candidatos (fondo). Resultado por pi+ = por partícula del grupo / fracción de pi.
  - **Ajuste** (`measB_fit.C`, `measB_bkgshape.C`, `measB_fit2.C`): gaussiana + exp(pol2) -30 % (la señal tiene cola a bajo p); forma del mu de K del MC + exp(pol2) -6 % (0,8 sigma); funciones de fondo "mejores" (subida saturada x exp, chi2 del fondo solo 46/46) sesgan más (-11 %). **El "hueco" del fondo bajo el pico es el borde de un segundo pico: pi+ de K+ -> pi+ pi0 en reposo** (p = 205 MeV/c, en hipótesis de mu 160-180 MeV/c; realzado por los cortes de parada y Michel; 75 en la fig. 20a). Con su forma del MC en el modelo: -4,4 % (0,5 sigma), N_pi 77 +- 50 (true 75). Modelo propuesto: mu de K + pi de K->pipi (MC) + exp(pol2); sesgo residual a medir con pseudo-datos independientes (`v1_06`-`v1_09`); la función de fondo como sistemático. Nota física: el pico K->pipi es otra firma de K+ en reposo (21 %).
- **26-nov, tarde: optimización de la selección con todo el MC (`v1_00`-`v1_05`).** Árbol plano de candidatos `opt_flat2_v100to105d01.root` (`opt_flat.C`: población, calorimetría, p de rango 150-400; 5,1 M candidatos). Figura de mérito: error de un recuento de B (o A) en la ventana [205, 240], con la estadística de los datos (k = 1,196), entrenando/eligiendo en una mitad de eventos (paridad) y evaluando en la otra. Eje a 80 cm ya en el análisis (`df3cec0`).
  - **Cortes actuales reoptimizados** (`opt_cuts.C`, `opt_cuts_v100to105d01.log`): casi nada (dentro B 6,05 -> 5,8 %, A igual; fuera sobreajuste). Los umbrales actuales están en su óptimo.
  - **Carga media por hit alrededor del inicio del mu** (idea del usuario: el pico de Bragg de la K, aunque Pandora la meta en otra traza): `as_mean5` = `cand_as_charge5/cand_as_n5` (ADC, plano 2, hits de otras partículas o sin asociar a < 5 cm del primer hit). Mediana señal 96, pi 65, p 71. Como corte añadido (> 60): dentro B 6,02 -> 5,48 %, A 12,4 -> 11,1 %; fuera no gana.
  - **BDT (TMVA, `opt_bdt.C`):** con todas las variables (39) esculpe un pico en el fondo (trmean, chi2 dependen del momento). **Sin `trmean`, `trmean_body`, `chi2mu`, `chi2mu_trimboth`, `chi2p` (34 dentro, 32 fuera): dentro B 3,99 %, A 7,54 % (actuales 6,05, 12,24); fuera B 4,28 %, A 9,8 % (11,55, 31,1)**; fondo monótono. Rendimientos proyectados a datos (`opt_bdt_yield.C`, 150-400 MeV/c, antes de la ventana): señal A 766 -> 1.572, B 1.699 -> 3.358, fondo 24.590 -> 12.134 (dentro + fuera).
  - **Grupos quitados (ablación, `opt_bdt_abl_*`):** dentro dominan **inicio/K** (sin él A 7,5 -> 9,6 %) y **Michel** (B 4,0 -> 4,9 %); ángulo, calorimetría local y actividad en la parada ~0,5 en A; forma, geometría y vértice nada (redundantes). Fuera domina **cósmicos** (`axis`, `clear`, `cosmiccrit`, `slice_min`: B 4,3 -> 7,3 %, A 9,8 -> 18,7 %); ojo: `cosmiccrit` (bit 4) depende de la longitud y del guardado del módulo.
  - **BDT reducido** (`opt_bdt2.C`; dentro `as_mean5,k_dedx,k_n,cnn_michel,michel_own,nmich10,cosbeam,dedx_stop`, fuera + `axis,clear`): dentro B 4,57 %, A 8,54 % (~2/3 de la ganancia); fuera B 8,5/7,8 %, A 20,8/18,9 % (le faltan las de cósmicos). Figura del espectro (`opt_bdt_plot.C`, señal abajo): el pico no se deforma; el fondo cae más rápido (concentrado en 150-200, e/gamma a bajo p dentro); fuera, el C no B (pileup) queda en el pico.
  - **Cortes con las variables nuevas** (`opt_cuts2.C`, Y y O): dentro A 12,2 -> 10,3 % estable (k_dedx > 5-6 y Michel >= 3-4), B poco; fuera ~10 % en B. Orden (error de A dentro): cortes 12,2 -> cortes + K y Michel 10,3 -> BDT de 8 8,5 -> BDT de 34 7,5.
  - **Punto dulce:** selección hacia delante (`opt_fwd.py` + `opt_fwd.C`, BDT rápido de 200 árboles, 40 s, sobre `opt_fwd/slim_<pop>.root`; base = el reducido; `opt_fwd_in.log`, `opt_fwd_out.log`). Primeros pasos dentro: + `ar_charge10` (B 4,43, A 7,95), + `intpeak` (4,20, 7,73).
  - Usuario: un BDT reducido es más fácil de justificar y validar en datos que uno de 34 variables (cada entrada con su muestra de control: Michel con mu cósmicos que paran, carga al inicio con protones que paran).
- **26-nov: medida C** (sección eficaz de reacción K+-Ar con las K que paran, etiquetadas por su mu; ver `1_intro`): con kaones que paran se ven dispersiones elásticas y K+ -> K+ X, no la parte inelástica que destruye la K. Pregunta abierta: ¿etiqueta del mu (BDT) + buscar la K al inicio, o parejas de la tesis, o categorías? Añadida la truth necesaria (highlandPD `675d80c`, probada en local): `cand_k_truek` (el candidato a K al inicio es la madre true), `cand_k_truepur`, `cand_k_trueeff`, `cand_truek_length`; en `truth`, `truek_length`, `truek_nreco`, `truek_besteff`, `truek_bestpur`, `truek_bestlength`, `truek_bestistrack`. `KAt` elige un candidato a K aunque ninguno tenga dE/dx (`k_dedx` sigue a -1). Hay que volver a correr `secondaryKaonProductionXS` en FNAL.
- **26-nov: medida B, la primera de la medida simulada** (decisión del usuario): por especie del haz (BI: e/mu/pi, K, p), denominador con los cortes de calidad del haz incluidos los eventos sin beam slice; numerador del ajuste del pico por población; eficiencia del MC; restar el pileup (C no B) con el MC; pureza del PID del haz. Resultado: mu de K en reposo por partícula del haz (/0,636 = K+ que paran). Base: `xs_measureB.C` y `xs_fitB.C`, con la selección BDT y `v1_00`-`v1_05` / `v1_06`-`v1_09`.
- **26-nov: plan acordado con el usuario (medida simulada antes de datos).** (1) Punto dulce del BDT (selección hacia delante, `opt_fwd.py`; base: BDT reducido de 8 variables dentro, 10 fuera). (2) **Test de cierre en MC:** `v1_00`-`v1_05` = "MC" (entrenamiento del BDT, eficiencias, plantillas del ajuste); `v1_06`-`v1_09` = **pseudo-datos** independientes (~0,8 x la estadística de los datos a 6 GeV), tratados como datos hasta el final. Medidas A y B completas por especie del haz y población: selección BDT, ajuste del pico de p de rango (fondo con la forma de `v1_00`-`v1_05`; revisar `xs_fitB.C` para el fondo del BDT, que cae más rápido y tiene e/gamma a bajo p), corrección por eficiencia, normalización al número de partículas del haz por especie (PID del BI). Comprobaciones: cierre frente a la truth, pulls en subconjuntos, estabilidad con el umbral del BDT y la función de fondo, dentro frente a fuera. (3) Solo si todo cierra: datos de 6 GeV y después MC y datos de las otras energías necesarias (3 y 7 GeV) con el mismo tag `d01` (producción como la de 6 GeV).
- **26-nov: borrados en local (decisión del usuario)** los microtrees y skims sustituidos de `files/minitrees/mc`: `mu_cand_v100b/c/d`, `mu_cand_big19`, `mu_cand_big19v2`, `xs_v100`, `xs_v100_layers`, `xs_v100s`, `xs_v100s_fix` (23480), `opt_flat_v100to105d01` (sustituido por `opt_flat2`) y `truth_skim_v100s` (23480; su truth es idéntica a `truth_skim_v100d01.root`). Los logs `*_v100s.log` se conservan. Referencias a esos ficheros en estas notas: históricas.
- **26-nov: buscar la K y combinar con las parejas (`combine_pair_xs.C`, `combine_pair_xs_v100d01.log`; solo `v1_00`, el único con `pair_*.root`; k = 6 ~ datos).** Arreglado un error de uno en los niveles de `compare_pair_xs.C` (su "hasta Michel" era hasta APA gaps y "con ventana" hasta Michel; nCut {8, 10} con el corte de población). Error de un recuento (fondo conocido): nuestra cadena entera A 11,1 % (946 cand., eff 8,6 %, pur 12 %), B 4,9 %; parejas A 20,3 %, B 10,9 %. **Exigir la K como corte no ayuda** (K en el inicio del mu: A 12,1 %, B 5,7 %; con traza y dE/dx > 3, peor). **La unión tampoco** (A 11,1 %, B 5,2 %: las parejas que no están en la nuestra tienen 4,5 % de pureza en A). **Como categorías sí:** el solape (41 candidatos, pureza A 46 %, B 95 %) y el resto por separado: A 9,5 % y B 4,3 %; añadiendo las parejas fuera de la nuestra como tercera categoría, A 9,1 %, B 4,2 % (frente a 11,1 y 4,9). Partir por K en el inicio: sin ganancia (10,9 %, 4,9 %). Pendiente: `secondaryKaonPairXS` sobre `v1_01`-`v1_05` (FNAL) para tenerlo con el conjunto, y probarlo con el ajuste del pico en lugar de recuentos.
- **26-nov: `v1_00`-`v1_05` d01 juntados (`xs_v100to105d01.root`, 366.460 eventos; `xs_feasibility_v100to105d01.log`, `technote_cutflow_v1XXd01.log`).** (1) **Error estadístico de A en datos** (`xs_feasibility.C`, ahora con k como argumento: k = 6*73070/366460 = 1,196 ~ datos a 6 GeV): dentro de la beam slice, cadena entera, A 394, secundarias 312, K del haz 106, pileup 56, pi 1.374, p 277 (pureza A 14,5 %): **error de un recuento de A 12,1 %** (con conexión al vértice de Pandora 18,7 %, perfecto 18,1 %); fuera A 136, pureza 7,6 %, 28,5 %; con z de la interacción > 30 cm, dentro 14,1 %. Coincide con la proyección del 23-nov desde `v1_00` x6 (12 %), ahora con MC real. Con 12 % de estadística, el 9-12 % de A irreducible del pi que sobrevive (opción a) es del mismo orden: pesa. (2) **Por bloque** (señal true por 10k eventos estable: A ~179, B no A 194-208): selección final dentro A 81/51/19/125/57/58 (eff 5,9-6,2 %, compatible) y **B no A 105/46/20/124/73/49: `v1_00` 6,9 % de eff frente a 5,39 % del resto (312/5.789), +2,6 sigma.** Los cortes se ajustaron con el 23480 (= `v1_00`, mismos eventos): `v1_00` está sesgado hacia arriba; los números de la nota deberían salir de `v1_01`-`v1_05` (independientes) o del conjunto. Conjunto, final: dentro A 391, B no A 417, C no B 55, eff 17,5 %, pureza 28,6 % (v1_00: 20,0 %, 32,3 %); fuera A 135, B no A 182, eff 5,4 %, pureza 17,3 %. (3) Lanzados `v1_06` = **23551** (2.323 trabajos) y `v1_07` = **23552** (1.397), tarball `0808ff92`, FermiGrid, 8000 MiB, 4 h; recoger en `pdsp/mc/20261126v106` y `20261126v107`.
- **26-nov: capas A' y B' del pileup (`skim_pileup_layers.C`, `skim_pileup_layers_v100d01.log`).** Idea del usuario: el pileup del haz es utilizable si el BI identifica también esas partículas (a ver en datos; BI con varias trazas, d02). Los 1.873 signal muons con KOrigin 6, clasificados como KOrigin respecto a su raíz: A' (0-1) 924, B' no A' 949, resto 0. **A 1.310 -> 2.234 (x1,71), B 2.830 -> 4.703 (x1,66).** Raíces de A': pi+ 96 %, p 5,7-6,3 GeV/c 58 % y > 5 GeV/c 92 % (son haz de 6 GeV), dt [-3,2) ms casi plano en [-2,1), 91 % llega al TPC. Reco: el 86-87 % de los mu fuera de la beam slice (A' 46 dentro, 792 fuera, 86 sin reco). Para usarlos harían falta: BI de los pileups (tiempo, p, PID), asociar BI y traza corrigiendo x con dt, carga perdida fuera de la ventana con dt < 0, normalización con todos los pileups identificados y, en el módulo, guardar completos esos PFParticles (el bit 4 mira a < 150 cm del eje del haz, y con dt de ~1 ms la traza se desplaza ~1,6 m en x). No se toca la definición de la señal: extensión posible condicionada a los datos.
- **26-nov: `kaon_origin` y `kaon_acceptance` sobre `v1_00` d01: idénticos al 23480** (4.906 mu+ en [230, 241]; otra raíz 1.883, secundaria 1.151, primera interacción 632 + 690, K+ del haz 382, madre no K+ 168; K+ de pi+ 3.423, 0,0783 por interacción). **Pileup con tiempo (`skim_pileup.C` sobre `truth_skim_v100d01.root`, `skim_pileup_v100d01.log`; bins de ms con signo añadidos):** los signal muons con KOrigin 6 (1.873, 39,8 %) vienen de primarias del haz **fuera de tiempo**: [-3,-2) 6 %, [-2,-1) 26 %, [-1,0) 29 %, [0,1) 27 %, [1,2) 5 %, solo 7 a < 10 ns; entran a una mediana de 6,3 cm (x, y) del haz que dispara (mismo haz, no halo), y el 86 % de sus mu queda fuera de la beam slice (desplazados en x por la deriva: ~1,6 mm/us). Pileup en general: 2,68 primarias guardadas por entrada, el 5 % en tiempo (< 10 ns). Ojo: la línea de pileup por ms de `check_production_minitree` usa como referencia el TrueObject del primario reconstruido de la beam slice (no siempre el haz que dispara, y solo con beam slice): da otros números; la buena es la del skim.
- **26-nov: `secondaryKaonProductionXS` y `secondaryKaonPairXS` sobre `v1_00` d01 (`xs_v100d01.root`, `pair_v100d01.root`; logs `*_v100d01.log` en `files/minitrees/mc`).** (1) **Frente al 23480 (`xs_v100s_fix.root`):** signal muons true iguales (A 1.310, B 2.830, C 4.703); cut flow idéntico hasta el vértice; desde chi2_mu cambia porque d01 guarda los hits de la traza forzada (`CaloHits`): los showers tienen ahora dE/dx en la parada (en la beam slice 4 de 211 sin él, antes 211; fuera 323 de 1.140, antes todos). Final dentro A 80 -> 81, B no A 103 -> 105, C no B 10, pureza 32,7 -> 32,3 %; fuera A 28 -> 32, B no A 36 -> 37, pureza 19,2 -> 18,6 %. `xs_viewloss`: sigue sin pérdida al final (A 113/113, B no A 142/142, C no B 33/34). (2) **`compare_pair_xs` (cortes por defecto de `macros/tesis/xs/selection.C`, por confirmar con el usuario):** parejas 697 candidatos, eff A 3,82 % y pur A 7,6 % (e x p 0,290 %) frente a la nuestra con ventana de p 10,38 % y 2,51 % (0,260 %); en B 3,50/14,2 % (0,497 %) frente a 10,60/5,55 % (0,588 %). Solape pequeño: A los dos 23, solo nuestra 163 (hasta Michel), solo parejas 27. Por especie, las parejas con haz K: pureza B 53,5 %. Figura `sel_effpur` regenerada en el scratchpad, sin copiar a la nota.
- **26-nov: `v1_00` (23527, `d01`) validada; `v1_01`-`v1_05` recogidas.** (1) `count_module` idéntico al del 23480 (sin beam slice 33,7 %, primario = haz 59,4 %, EmptyEvent 359, sin truth del haz 343; jerarquías 10,08/6,08 con beam slice y 14,65 sin ella, pureza 0,3 %; 71,4 % de los mu de K+ se guardarían en eventos con volcado sin beam slice). (2) `check_production_minitree`: 9.775.281 trazas forzadas, 2.262.537 en la ventana (7,52-219,10 cm), 20 sin hits; hits por plano U 1,81 M, V 1,77 M, W 1,54 M; **0 fuera de la ventana con hits**. Tiempo true en el 88,6 % de las partículas (rango [-900, 3,6e12] ns: la cola, desintegraciones retardadas), haz con tiempo en 72.727 (todos los que tienen truth del haz). Primarias de pileup respecto al haz: [-1,0) 4.585, [0,1) 53.302, [1,2) 23.991, [2,3) 5.196 ms. (3) `skim_compare.C` (`skim_compare_v100d01.log`, `truth_skim_v100d01.root` en local): 72.970 eventos comunes, 0 distintos en nº de partículas true, PDG del haz, signal muons y KOrigin; 4.699 signal muons en las dos: los resultados de truth del 23480 siguen valiendo. (4) `collect.sh` + `summarize.sh` de 23534-23538 en `pdsp/mc/20261125v10<v>`: 4.889, 1.789, 11.626, 6.165, 4.870 ficheros, todos bien, sin ficheros de la lista sin stats (293.390 eventos; con `v1_00`, 366.460), 1,75-1,76 MB/evento, 12,2-12,4 s/evento, `VmHWM` máx. 7,07 GB (`v1_03`). Prestage `v1_06` 98,1 % y `v1_07` 99,0 % en disco (muestra de 1/10; los dos a la vez, no uno a uno).
- **25-nov: pi del haz que sobrevive, reco (`skim_survivor_reco.C`, `skim_survivor_reco_v100s.log`, truth skim del 23480).** Interacciones inelásticas del pi+ del haz en el FV en las que el primario de la beam slice sigue con el superviviente (>= 5 hits del haz y >= 5 del superviviente en el plano de colección, por `bh_trueID`): r 0,9-0,97 35,5 % (1.060 de 2.989), r > 0,97 39,6 % (765 de 1.930); con r < 0,5 solo el 2 %. La transición (último hit del haz a lo largo de la traza) es la interacción true vista en la traza, sin depender del SCE. (1) **Codo** (direcciones de 10 cm de hits a cada lado): mediana en la transición 1,6° (0,9-0,97) y 1,1° (> 0,97) frente a 0,5° de máximo en el tramo del haz; sigue al ángulo true pero lo subestima (true 2-5°: 1,3°; 5-10°: 2,3°). (2) **Pico de dE/dx** (máximo a < 2 cm): mediana 11,3 y 5,8 MeV/cm frente a 2,6 a 30 cm antes; > 15 MeV/cm en el 42 % y el 26 %, frente al 2 % de las ventanas de control. (3) **Hijas de Pandora a mitad de traza:** casi todas las trazas tienen alguna (98 %, deltas); con una hija true de la interacción, 21 % y 9 %: no sirve. (4) **Búsqueda combinada a lo largo de toda la traza** (codo > 1° y pico > 15 MeV/cm en el mismo punto): encuentra la interacción en el 35 % (0,9-0,97) y el 16 % (> 0,97) de las que continúan, con falsas en el 3-5 % de las trazas (0,04-0,05 por metro). Con codo > 2°: 17 % y 5 %, falsas 2 %. **Corregido el mismo día (la primera conclusión, "~10 % del pico visible", contaba como invisibles los casos en que el primario acaba en la interacción):** qué hace el primario (sección 0 del log): sin primario 42-47 % (igual en todas las clases), primario que no es el haz 11-12 %, acaba en la interacción 39,3 / 29,0 / 10,2 / 6,2 %, sigue con el superviviente 2,0 / 14,8 / 35,5 / 39,6 % (r < 0,5 / 0,5-0,9 / 0,9-0,97 / > 0,97). Entre los que el primario es el haz, sigue el 5 / 34 / 78 / 86 %. Cuando acaba, lo hace en el último hit del haz (mediana 0,5-0,7 cm después) y el superviviente está aparte en la beam slice en el 42 / 48 / 35 / 24 %. **Visible (acaba + encontrada por la búsqueda combinada cuando sigue): ~98 / 83 / 50 / 27 %.** Invisible: ~60 % de los kaones del superviviente con r > 0,9 y ~17 % de los de 0,5-0,9; a nivel de signal muons, ~10 % de A con haz pi+ (estimado con los kaones producidos por clase; rehacer con signal muons). **Decisión del usuario (25-nov): idealmente la estricta, pero depende de la estadística; si el superviviente (r > 0,9) es un fondo irreducible cuya corrección no se puede controlar frente al error estadístico de A, se trabaja con lo visible.** Se decide cuando se conozca el error de A. Pasado a `3_truth` (technote). **A nivel de signal muons (sección 5 del log):** K del superviviente directo 383 signal muons, invisible el 26 % de los usables (44, de ellos 37 con r > 0,9); de varios pasos 82 (15 invisibles); **irreducible frente a A estricta en eventos usables: 44/501 = 8,8 % (con varios pasos 59/501 = 11,8 %)**, ±15 % estadístico.
- **25-nov: selección de parejas K -> mu recuperada (`secondaryKaonPairXS`, highlandPD `20ad742` y siguiente).** El usuario hizo un primer intento de la medida con parejas K -> mu y forced daughter (números de su tabla: 6 GeV, haz pi+ 46k eventos, 298 seleccionados con 89 % de pureza; p 28 (68 %); K 160 (70 %)). Estaba en `secondaryKaonXSSelection`, sustituido por la selección de candidatos a mu en `20169dc`; recuperado de `c4d6cd1` como clase nueva sin cambios de lógica: haz tipo pi (`BeamPDGCut(211)`), candidatos a K entre las hijas de la traza del haz con <= 1 hija y chi2_p - chi2_K > 50, forced daughter (traza más cercana al final de la K, < 3 cm, p de rango del mu 200-300 MeV/c). Añadido: `candidatedau_truesignalmuon` y `candidatedau_truekorigin` de la hija. Probado con los 10 minitrees del 23526 (corre; 32 eventos con haz tipo pi, ninguno con candidato a K: poca estadística). Comparación en dos partes: (1) etiqueta de K en nuestra selección (`cand_k_*`, dentro, todos los cortes): con algo en el inicio del mu con dE/dx > 5 en su extremo, señal B 90 de 152 (59 %) frente a 183 de 560 (33 %) sin etiqueta; fuera casi no funciona (10 de 64). (2) Pendiente: correr `secondaryKaonPairXS` y `secondaryKaonProductionXS` sobre el 23527 y comparar con la misma señal; propuesta: dos categorías (con K y sin K) en el ajuste de B. Dudas: la tabla del usuario tiene haces p y K, y la versión recuperada solo pi (¿había otra versión fuera de git?). **Hecha comparable (a petición del usuario, 25-nov):** sin corte de especie del haz (`pairXSAnalysis.BeamPDG = 0`; el paso se queda para no mover los niveles), correcciones de SCE y recombinación apagadas como en `secondaryKaonProductionXS`, forced daughter buscada solo entre lo que guardaría un evento normal (`NormalSaveMode`). Arreglado `MakeClone` de la acción de candidatos (devolvía la de la tesis; sin efecto salvo al clonar). La selección recuperada acaba en la forced daughter: no tiene cortes del mu (ventana de p, chi2): los del 89 % de pureza debían de estar en macros.
- **25-nov: N-1 de los cortes (`xs_nminus1.C`, `xs_nminus1_v100s.log`) y figura de eficiencia y pureza por corte (`technote_effpur.C`, `sel_effpur.pdf` en la nota).** Vértice > 15 (dentro): quita el 39 % del fondo N-1 (232/599, pi hijos del haz) y 13 % de A, 7 % de B no A; eff x pur máximo a 10-15 cm también para A: se queda. No IsClearCosmic (fuera): 22 % del fondo (cósmicos), 5-7 % de A y B no A, 29 % de C no B (pileup fuera de tiempo, fondo para B); S/sqrt(S+B) de B 3,47 -> 3,62. Eje < 60 (fuera): 58 % del fondo pero 35 % de B no A; barrido: óptimo en 80 cm (3,73 frente a 3,50), pendiente de confirmar con más bloques.
- **25-nov: producción `v1_00`-`v1_09` (tag `dunesw_v09_56_00d01`: highland `50e0989`, highlandPD `5d7f3f9`, highlandAnalysis `5cf5a24`, repos limpios en FNAL).** **Lanzado: workflow 23524** (`v1_00`, 1.462 trabajos x 5 ficheros, `US_FNAL-FermiGrid`, `RSS_MIB` 8000, 4 h; tarball `/cvmfs/fifeuser3.opensciencegrid.org/sw/dune/4f65e231f84dc1fb05bb7f91485b5c3a5e3b570c`), sin prueba corta en la grid; tags `d01` subidos por el usuario a los tres remotos. **El 23524 falló entero** (todos los trabajos `jobscript_error` al cargar el módulo: `libhighland.so: cannot open shared object file`): highland no tiene `.gitignore` y `pack_runtime.sh` (`b5a8e01`) excluía su `lib/` como fichero suelto. Arreglado en highlandAnalysis `4473a18` (copia siempre `lib/`, `bin/`, `include/`, `*Config.cmake` y comprueba las dependencias del módulo en el tarball). El 23524 se queda en pausa (justIN no deja terminar un workflow en pausa), sin minitrees. Prueba con el tarball nuevo (`/cvmfs/fifeuser1.opensciencegrid.org/sw/dune/0808ff92446d609cfc019ac8bc40859cd2845da7`): **workflow 23526** (2 trabajos x 5 ficheros de `v1_00`, FermiGrid; el 23525, la misma prueba, se terminó por error): **bien.** 10/10 ficheros, 100 eventos, VmHWM máx. 4,0 GB, 24,7 s/evento (23390: 12,9), 1,58 MB/evento; mismos 10 ficheros que el 23480: +9,9 % (+6 a +17 %). Contenido (`check_production_minitree.C`): 12.080 trazas forzadas, 2.759 con longitud en 7,52-219,10 cm y todas con hits (U 2.192, V 2.174, W 1.896) y puntos de trayectoria; 0 fuera de la ventana con hits; tiempo true en el 90 % de las partículas y en el haz de los 100 eventos; pileup a -1 a +3 ms. El análisis lee los minitrees y un signal muon tipo shower ya tiene dE/dx y pasa el chi2_mu (llega al corte de Michel). **Producción de `v1_00` lanzada: workflow 23527** (1.462 trabajos x 5 ficheros, FermiGrid, tarball `0808ff92`). Al acabar: `collect.sh 23527 mc <fecha>v100`, `summarize.sh`, `to_persistent.sh` a `pdsp/dunesw_v09_56_00d01_claude/minitrees/mc/6GeV/v1_00/{minitrees,stats}` (receta 5). El tag `d01` no cambia (módulo, fcl y highland/highlandPD idénticos; `4473a18` es la herramienta de empaquetado). Al lanzar: apuntar el workflow; con los primeros lotes, `summarize.sh` (~1,8 MB/evento), `count_module`, calorimetría de los showers y tiempo true en un par de minitrees; recoger en `<fecha>v100` (el 23480 se guarda hasta validar).
- **25-nov, tarde: 23527 completo.** `collect.sh 23527 mc 20261125v100`: 14.614 ficheros; `summarize.sh`: 7.307/7.307 trabajos con stats, 0 fallos, 0 ficheros de la lista sin stats, 73.070 eventos, 12,3 s/evento, VmHWM media 4,0 GB (máx. 6,6), **1,763 MB/evento** (17,6 MB/fichero). Quedó un trabajo en `processing` (grupo `monte-carlo-023527-000854`) cuya salida ya estaba: reintento; se termina el workflow sin volver a recoger. Copia a persistent (`dunesw_v09_56_00d01_claude/minitrees/mc/6GeV/v1_00`) en marcha; `count_module` y `check_production_minitree` sobre la lista xrootd `mc_v100d01.txt` en marcha. `v1_01`-`v1_09`: se lanzan hoy con el mismo tarball (`0808ff92`) los que estén en disco (`check_locality.sh`), sin esperar a la validación; si sale algo raro, se paran. **Lanzados (25-nov, tarde, tarball `0808ff92`, 5 ficheros/trabajo, FermiGrid): `v1_01` 23534 (978 trabajos), `v1_02` 23535 (358), `v1_03` 23536 (2.326), `v1_04` 23537 (1.234), `v1_05` 23538 (975; 0,8 % en cinta en la muestra de locality).** Recoger cada uno en su carpeta: `collect.sh <wf> mc 20261125v1<v>` (`v101` ... `v105`). `v1_06`-`v1_09` en cinta (100 % `NEARLINE`): prestage de uno en uno (decisión del usuario, para no saturar), empezando por `v1_06`. `check_production_minitree` falló la primera vez (FNAL en `2757af1`, sin `ca6c30a`: tomó la lista como fichero ROOT): push, pull y relanzar.
- **25-nov: macros de dunegpvm01 sobre el 23480 acabadas** (`count_module`, `kaon_origin`, `kaon_acceptance`, `pimu`; logs en FNAL, `*_v100s.log`). (1) **`count_module`:** igual que `v1_00` en lo que no depende del módulo (sin beam slice 33,7 %, primario = haz 59,4 %, EmptyEvent 359, sin truth del haz 343). Con `MuCandidateShowers` crecen las jerarquías guardadas: con beam slice 10,08 por evento (6,08 solo por el candidato a mu), sin beam slice 14,65 (antes 8,35), el 100 % de esos eventos guarda alguna, pureza 0,3 %. En los eventos con volcado y sin beam slice, el 71,4 % de los mu de K+ de la cadena del haz se guardaría (antes 42,4 %); 13,3 % sin PFParticle. (2) **`kaon_origin`:** 4.906 mu+ de desintegración en [230, 241]: otra raíz (pileup) 1.883 (38,4 %), secundaria 1.151, primera interacción 632 + 690 con K+ -> K+, K+ del haz 382, madre no K+ 168 (166 pi+: los pi+ en vuelo del capítulo de fondos; la nota decía 159). Composición para A idéntica a `v1_00` (pi+ 2.284: A 1.288, secundarias 996; p 65; K+ 504). **Pileup: las raíces son partículas del haz** (Origin 4, Generation -999): pi+ ~1.500, K+ ~290, p 34; proceso de la K: kaonplusInelastic 51 %, piplusInelastic 33 %, kaon0LInelastic 12 %. Proporción K/pi de las raíces (~0,19) parecida a la del haz que dispara (504/2.284 = 0,22): pileup del haz, no halo. Falta el tiempo y la posición de entrada (con `v1_01`). (3) **`kaon_acceptance` (FV ya sin z > 30 cm):** haz pi+ 43.696 interacciones inelásticas en el FV, 3.423 K+ (0,0783 por interacción; antes 0,079 con 31.232). Destino: en reposo -> mu nu 34,0 %, -> pi+ pi0 11,5 %, -> otro 8,1 %, en vuelo 16,7 %, interacciona 29,4 %, sale 0,2 %. Entre las paradas, mu nu 63,4 % y pi+ pi0 21,4 % (BR 63,6 y 20,7 %): comprobación de la truth correcta. Fracción con el mu contenido 32,3 % (antes 34 %); por T_K ~49-50 % por debajo de 400 MeV (antes 56-58 %; baja al abrir el FV hacia la cara frontal), 32 % (400-600), 28 %, 22 %, 21 % (> 1,2 GeV). El último bin angular (90-180°) ya no pasa del BR (0,534 con 58 K). Haz p: 68 K+ (0,0108 por interacción), sin estadística. 0 K+ con desintegración sin hijas. (4) **`pimu` (exceso de carga en la parada del pi+):** 3.223 mu y 6.402 pi+ emparejados: AUC 0,500-0,516 en las cuatro variables. **No separa**: el 0,65 de los 50 ficheros era fluctuación. Descartado como variable de pi/mu.
- **25-nov: decisiones antes de `v1_01` con `xs_v100s_fix.root`** (23480, 4.703 signal muons en el árbol `truth`: A 1.310, B no A 1.520, C no B 1.873). (1) **Pérdida por el resumen (`xs_viewloss.C`, `xs_viewloss_v100s.log`): nula al final de la cadena.** Vista normal frente a completa, todos los cortes: dentro A 80/80, B no A 103/103, C no B 10/10; fuera 28/28, 36/36, 22/23; las dos ramas A 108/108, B no A 139/139, C no B 32/33. Al principio se pierde poco (candidato emparejado: A -2,5 %, B no A -3,3 %; población fuera: -5-6 %) y en la muestra del ajuste fuera 10 de 85 de B (-12 %), pero son mu que la ventana quita igual. Los mu de A y B están todos en eventos con volcado, así que la comparación los cubre. **Conclusión: no hace falta cambiar qué se guarda completo o en resumen.** (2) **Showers (`xs_showers.C`, `xs_showers_v100s.log`): los signal muons que Pandora llama shower no tienen dE/dx en la parada (0 de 1.351) y mueren todos en el chi2_mu** (nivel 3 -> 4). Candidatos signal muon que pasan la geometría (nivel >= 3): dentro trazas 659 y showers 186; fuera trazas 572 y showers 475. De las trazas, con los cortes de calorimetría pasa el 29 % dentro (193) y el 15 % fuera (86). Si los showers con la traza forzada se comportaran igual: +55 dentro (+28 %) y +71 fuera (+80 %); es una cota, porque su calorimetría será peor y el fondo de showers en el nivel 3 es grande (55 mil dentro y 332 mil fuera, frente a 84 mil y 178 mil de trazas, casi todo EM: el chi2_mu debería quitarlo). **Merece la prueba de `SaveForcedTrackHits`** (tamaño en unos ficheros y calorimetría de la traza forzada en el análisis), sobre todo para fuera.
- **25-nov: prueba de `SaveForcedTrackHits` (un fichero de MC del 23480, 10 eventos, en FNAL).** Tamaño 16,2 -> 19,3 MB (+19 %; 1,62 -> 1,93 MB/evento). La traza forzada pasa de ~0 a 4,1 MB: sin beam slice 1,12 MB (435 trazas, 16 kB cada una), solo candidato a mu 0,99, volcado 1,11, **beam slice 0,76 MB con solo 10 trazas (475 kB cada una: showers EM grandes)**. Se guardan los tres planos (`SaveHitsAllPlanes`), pero el análisis solo usa el de colección. Propuesto: hits de la traza forzada solo en el plano de colección y solo si su longitud está en `MuCandidateLength` (21,2-104,5 cm, 150-350 MeV/c de rango; la preselección del análisis es más ancha, 100-600 MeV/c, pero el pico está en 205-240: los showers fuera de 150-350 quedan sin calorimetría y no llegan a la muestra del ajuste); esperado ~+5 %, por medir. **Hecho en el módulo (highlandAnalysis `aef13c4` y `2551ea8`, local):** `SaveForcedTrackHits: true`, `ForcedTrackHitsAllPlanes: false`, `ForcedTrackHitsLength: [7.52, 219.10]` cm (100-600 MeV/c, la preselección del análisis). Con `MuCandidateLength` (150-350) los showers quedaban sin calorimetría entre 350 y 400 MeV/c, dentro del rango del ajuste de B dentro (`xs_fitB.C`: 150-400 dentro, 150-350 fuera): escalón en el fondo. **Principio del usuario (25-nov): la producción no pone límites dentro de lo que el análisis puede seleccionar; no relanzar nunca.** **Medido en FNAL (mismo fichero, 10 eventos):** sin hits 16,2 MB; ventana 100-600 y colección 17,1 MB (+5,4 %); ventana y tres planos 18,0 MB (+10,8 %, ~1,80 MB/evento); sin ventana y tres planos 19,3 MB (+18,9 %). **Decidido: tres planos, como las trazas** (highlandAnalysis `5cf5a24`): el tercer plano cuesta +5 % y evita relanzar si se quieren los planos de inducción en los showers. **Análisis (`f420999`):** `muCandUtils::CaloHits` (hits de la traza forzada en los showers); en las trazas no cambia nada por construcción. Con el fichero de prueba: 149 de 202 candidatos shower ya tienen dE/dx y chi2; el chi2_mu < 6 quita todos los del fichero (gamma, p, pi). En los 10 eventos no hay signal muons: la eficiencia necesita más ficheros.

- **Revisión de la nota por el usuario (24-nov), hecha para intro y truth.** Intro: cita del PRD (`bib:pdsp_kaons`); el ~30 % sustituido por una comparación propia de modelos de Geant4 11.2.2 (`technote/tools/g4models`, basado en `Hadr09`: Bertini/FTF x1,6-1,8 en pi+ y x2,7-4,6 en p a 3-6 GeV; INCL ~ Bertini en pi+; por debajo de 3 GeV Bertini e INCL difieren un 10-15 %). Truth: definición del signal muon nueva (en reposo = momento final de la K 0; ver CLAUDE.md), señal en capas C/B/A, tabla de composición solo con signal muons (159 mu sin madre K+ al capítulo de fondos), el código 5 (madre no guardada) ya no es señal, opción a explicada (elástica de Geant4 no crea partícula; inelástica sí), figura de r_min aclarada, volumen fiducial sin el corte z > 30 cm hasta evaluar el SCE con datos (`kaon_acceptance` cambiado; números de la sección por rehacer), TODO del último bin angular por encima del BR (fluctuación; repetir con más estadística; errores con la cota superior en el futuro).
- **Decisiones del 24-nov:** opción a: estudiar la correlación de r con la topología antes de elegir (quizá r alto = una sola hija, el pi que sale). A definida para K+; estudiar la extensión a extrañeza sin decidirla. La selección es la misma para A, B y C: siempre por capas, nunca un mu en dos categorías del mismo histograma.
- **Selección (24-nov):** borrador del capítulo `4_selection` con la justificación de cada corte. Sin documentar: el corte de dE/dx al inicio > 1,8 (fuera) y por qué chi2_p > 80 solo fuera. El corte de vértice > 15 cm (dentro) quita el 13 % de A: revisarlo con las capas. Purezas al final de la cadena en `xs_v100_layers.root`: dentro 566 candidatos (A 81, B no A 101, C no B 9, pi 283, p 44); fuera 305 (A 35, B no A 38, C no B 23, pi 144, cósmicos 30).
- **Eventos con volcado completo: vista normal (24-nov, decisión del usuario: no borrar nada ni escalar).** En MC, `FullDumpTruePDGs: [321]` guarda completos todos los PFParticles de los eventos con una K+ en la cadena del haz (~10 %): fuera de la beam slice tenían ~41 candidatos por evento frente a ~13 en los normales, y el fondo había que tomarlo de los eventos normales escalado (×1,108 global, o por especie). Ahora `secondaryKaonProductionXS` hace la selección sobre la **vista normal** (`muCandUtils::MakeNormalView`): lo que el módulo habría guardado según `CosmicCriteria` (con beam slice, completo con bit 1 o 4 y en resumen el resto, con copias sin hits, trayectoria, space points ni traza forzada; sin beam slice, solo bit 4). El spill no se toca. La vista completa pasa por los mismos cortes sin contar para el evento (`ToyBoxMuCand::View`) y da `truemu_level_full[rama]` en el árbol `truth` (eficiencia con toda la información; `accum_level` es la de datos). `cand_savemode` (2 completo, 1 resumen) en `ana`. **Señal y fondo se cuentan en todos los eventos, sin escalar.** Validado con 50 minitrees locales frente al binario anterior: eventos normales idénticos (449 de 449); en los de volcado la beam slice no cambia y fuera quedan ~13 candidatos por evento; los candidatos en resumen mueren en el χ²_μ igual en eventos normales y emulados; la vista completa reproduce los niveles de antes en los 26 mu; uno pasa de nivel 4 (completa) a 0 (normal). Los microtrees anteriores (`xs_v100*.root`) son de antes: rehacer con el 23480.
- **Extremo A en la escala de la calorimetría (24-nov, cambia resultados).** `muCandidateUtils` definía el extremo A (inicio de Pandora) con `RR > Length - 5` y la orientación invertida con `RR' = Length - RR`, mezclando el RR de los hits (con SCE) con `Length` (sin SCE): RRmax - Length va de -14 a +14 cm (p5-p95) y la ventana de A quedaba vacía en el 14 % de las trazas (20 de las 50 señales que fallaban el dE/dx de la parada, dentro de la beam slice, salían con -1). Ahora todo se refiere a `RRMax` (RR del hit más lejano) y todos los dE/dx y chi2 usan el mismo filtro de hits (`GooddEdx`: 0 < dE/dx <= 100, RR >= 0); el chi2 de los candidatos se calcula con `Chi2Trimmed` (fórmula de `pdAnaUtils::Chi2PID`, que no se toca). Con 50 minitrees: trazas con calorimetría sin dE/dx en el inicio 5,8 % -> 0,5 %, en la parada 4,8 % -> 0,3 %; cambia el extremo de parada en el 3,8 % de los candidatos y el chi2 de mu en el 17,6 %. Los microtrees y árboles de `mu_candidates_minitrees` anteriores son de antes del cambio.
- **El módulo no guarda el tiempo de las partículas true (24-nov).** `CreateHighlandMiniTree` rellena `Position[0-2]` y `PositionEnd[0-2]` pero no `[3]`: en los minitrees hasta `v1_00` el tiempo vale 0 o -999. No hay estudio de tiempo del pileup respecto al trigger con el 23480, y la clasificación por tiempo de `kaon_origin_minitrees.C` (`TBin`) no tenía sentido. **Para `v1_01`: añadir `Position[3] = T()` y `PositionEnd[3]`.** Macros del truth skim en local: `test/phase2/skim_common.h` (lector) y `skim_pileup.C` (raíces de los signal muons con KOrigin 6 y pileup en general: con 20 minitrees, 1,6 primarias de pileup guardadas por evento, 65 % de eventos con alguna, mu+ 35 %, gamma 21 %; las raíces de pileup tienen Generation -999, se buscan por ParentID 0).
- **24-nov, tarde.** (1) **Pi del haz que sobrevive** (`skim_beamsurvivor.C`, `skim_beamsurvivor_v100s.log`): 43.696 interacciones inelásticas del pi+ del haz en el FV; r > 0,9 en 4.919 (pico casi cuasi-elástico: solo el pi visible 57-86 %, pi + protones/núcleos 14-39 %, otros cargados < 4 %; ángulo mediano 4,5° y 2,8°, E transferida 307 y 105 MeV; 374 K+ hijas directas del superviviente). En reco Pandora no ve la interacción: en el pico el 67 % de los supervivientes tiene hits en el primario de la beam slice (44 % de sus hits de media) y el primario acaba a ~90 cm de la interacción true y a ~20-25 cm del final del superviviente; el 62 % de los "sin reconstruir" (t_recoN = 0) está en el primario (el TrueObject es el haz). Apoya definir A por lo visible. Siguiente: protones cortos en el punto de la interacción y codo o cambio de dE/dx en los hits del primario (`bh_*` del skim). Pendiente meterlo en `3_truth`. (2) **Tiempo true en el módulo probado en FNAL** (highlandAnalysis `04cbc5e`, 5 eventos): el pileup está a +0,42, -1,04, -1,32, -0,54 y +1,99 ms del trigger: partículas del haz repartidas por la ventana de lectura, desplazadas 0,8-3,2 m en x por la deriva. Posible etiqueta de reco (también en datos): traza del haz que entra por la cara frontal a la y del haz pero desplazada en x (el desplazamiento da el tiempo), o T0 de Pandora. Se puede probar ya con el 23480 comparando x reco y true de los mu de pileup. (3) **dunegpvm01 reiniciada por cephfs (24-nov, tarde): se cayó todo; relanzado** con todo lo de hoy (análisis -> `xs_v100s_fix.root`, `count_module`, `kaon_origin`, `kaon_acceptance`, `pimu`). (5) **Decidido con el usuario: si el módulo cambia (ya cambia: tiempo true), `v1_00` se relanza con `v1_01`-`v1_09`, mismo tarball y tag `d01`**: una producción homogénea de 10 bloques; el nuevo `v1_00` será la referencia de la nota. El 23480 se conserva hasta validar el nuevo. (4) **Decisiones antes de `v1_01`:** pérdida por el resumen (`truemu_level_full` en `xs_v100s_fix.root`) y showers: probar el módulo con `SaveForcedTrackHits` en unos ficheros (tamaño) y que el análisis use la calorimetría de la traza forzada en los showers.
- **Pendiente con el 23480:** truth skim (árbol plano de truth hecho en FNAL y analizado en local, con la reco de la partícula del haz para el estudio de la opción a), rerun de `kaon_origin` y `kaon_acceptance` con la definición nueva, pileup (haz o halo: PDG, momento, (x, y) en la entrada, tiempo), estudio del pi superviviente, microtree de referencia. En dunegpvm: versión de Geant4 y transición Bertini-FTF de dunesw v09_56. Las macros `mu_cand_*` siguen con la señal antigua (`tSignal`): pasarlas a `IsSignalMuon` o dejarlas.

## Estado para retomar (23-nov-2026)

- **Resultados de `v1_00` (23-nov):** `count_v100.log` igual que `20261119big` (sin beam slice 33,7 %, primario = haz 59,4 %, EmptyEvent 359). Ventana 150-350: con beam slice 2,77 jerarquías por evento solo por el candidato a mu (antes 1,54), sin beam slice 8,35 (antes 4,48); mu de K+ que se guardarían en eventos sin beam slice 42,4 % (antes 35,5 %); 1,057 MB/evento (+5 %). **`SaveTrueAncestors` funciona: 0 cadenas cortadas** en `kaon_origin_v100.log` (antes 41 %). Origen de los 4.716 mu+ de K+ en reposo: primera interacción 28 % (632 directa + 690 con K+ -> K+), secundaria 24 % (madre π+ de generación 2: 445; K0L: 465), K+ del haz 8 %, **otra raíz del haz (Origin 4, Generation -999, no el haz que dispara) 36 %**: casi seguro pileup del haz, antes escondido como "cadena cortada"; explica el bulto de mu+ de K+ en el fondo del ajuste. Pendiente: confirmarlo (tiempo de la raíz frente al trigger, en la beam slice o no) con `mu_cand_v100b` (`tKOrigin` 6).
- **Análisis en highland (23-nov, `20169dc`): `secondaryKaonProductionXS` rehecho con candidatos a mu** (decisiones del usuario: rehacer ProductionXS; filtrar candidatos + nivel por candidato; utilidad común). `muCandidateUtils.hxx` (secondaryKaonAnalysis, solo cabecera) tiene las variables de los candidatos y la usan el análisis y `mu_candidates_minitrees.C` (macro idéntica valor a valor tras el cambio). Selección: corte "hay candidato" y dos ramas (0 dentro de la beam slice, 1 fuera) con la cadena corta; un corte por clase (`MuCandFacesCut`, `MuCandChi2MuCut`...) sobre `MuCandidateCutBase` (contabilidad de niveles, explicada en la cabecera); umbrales por defecto en `muCandCuts`. Árbol `ana`: vectores `cand_*` (contador `ncand`, hasta 100: límite de las categorías por objeto de highland; si hay más, primero los de mayor nivel), `cand_pop`, `cand_level` (cadena entera: 8 dentro, 10 fuera), `fulldump` (fondo solo de eventos normales, escalado); categorías `candmu` (1 mu de K A, 2 secundaria, 3 K del haz, 4 pileup, 5 cadena cortada, 211, 2212, 13 mu cósmico, 11 EM) y estándar `cand*`. Árbol `truth`: mu+ de K+ en reposo con `truemu_korigin` y `accum_level[rama]` = 1 + nivel del mejor candidato emparejado. Variables de truth de los candidatos con `true` pegado, como en `standardPDTree` (`cand_truepdg`, `cand_truekorigin`...); el final true del haz y su PDG son `beam_trueendpos` y `beam_truepdg` (sin duplicados). Correcciones apagadas por defecto. Validado con 50 minitrees locales frente a la macro (mismos candidatos y niveles). ~0,3 s/evento (como la macro). Se quitaron `IsProductionSignal`/`SetIsSignal` (la medida A está en `KOrigin`, códigos 0-1) y el apaño de `accum_level` de ProductionXS. Arreglado `EventBoxKaon::FillKaonXS` (escribía fuera del array con > 1.000 partículas).
- **Mu tipo shower (`mu_cand_v100d.root`, 23-nov):** con > 80 % de los hits del mu, la longitud del núcleo de space points da 0,90-0,92 de la true (como las trazas, 0,92 [0,58, 1,05]); hasta el pico de Bragg, peor. Completitud mediana del shower: dentro 80 %, fuera 22 % (fuera, muchos son trozos del mu). Señal en la ventana con los cortes del módulo: dentro 81 showers frente a 483 trazas (+17 %, S/B 0,013 frente a 0,024), fuera 263 frente a 701 (+38 %, S/B 0,010 frente a 0,012). Necesitan selección propia (sin calorimetría). **`MuCandidateShowers` encendido (decisión del usuario, 23-nov; highlandAnalysis `5c355f8`, sin push)**: antes de `v1_01`, tarball y tag nuevos (el tag `dunesw_v09_56_00d00` es el de `v1_00`). Tamaño medido en FNAL (23-nov): MC 10 eventos 10,45 -> 16,19 MB (+55 %), datos 134 eventos 34,0 -> 57,9 MB (+70 %, 0,43 MB/entrada). Producción completa estimada: MC 6 GeV ~1,15 TB, datos ~0,7 TB (cabe en los 5 TB de persistent). `count_module` (23-nov) sin incoherencias; jerarquías completas por evento solo por el candidato a mu: datos con beam slice 1,25 -> 6,0 (68 PFParticles), sin beam slice 3,3 -> 10,1 (108); MC con beam slice 1,5 -> 8,2 (61): casi todo cascadas de cósmicos con traza forzada en la ventana (criterio poco fino; afinar en otro tag con longitud y linealidad de los space points si el espacio aprieta). Falta: tarball, prueba en la grid y tag. `mu_cand_v100c` era igual que `v100b` (lanzada con la versión anterior).
- **Viabilidad de A (`xs_feasibility.C` sobre `xs_v100.root`, análisis en `1a913ef`, 23-nov).** En la beam slice, cadena entera: A 81, secundarias 75, K del haz 26, pileup 9, pi 267, p 44 (pureza A 15 %; error de un recuento con 6x estadística 12 %, contando las secundarias como fondo). Conexión con el vértice perfecto: A 27 %, secundarias 5 %, pi 22 %, p 25 %: separa A de las secundarias (A/(A+sec) 0,52 -> 0,85) pero se queda con 1/4 de A y no mejora la pureza frente a pi y p (también salen del vértice): pureza 0,21, error 19 %. Con el vértice de Pandora, A 22 %, secundarias 12 %. **Aun con el vértice perfecto la eficiencia es baja: el límite no es el vértice, es que la K no suele ser un PFParticle que una el vértice con el inicio del mu** (haría falta reconstruir la K desde los hits). Fuera de la beam slice: muy pocos (6 A conectados con el vértice perfecto). Interacción a z > 30 cm: quita 36 % de A (81 -> 52) y apenas cambia la conexión (27 -> 31 %). Conclusión: A con esta topología sería como mucho integrada (~20 %); el doble diferencial no es viable así. Refuerza B primero. **Plan acordado (23-nov): 1) B por especie del haz; 2) A integrada por ajuste de plantillas (conectado / no conectado o distancia inicio-vértice, plantillas de MC para A, secundarias y fondo: mide la fracción de secundarias en datos en vez de cortar); 3) reconstruir la K desde los hits, solo si se quiere ir más allá.** Para 3 no hace falta guardar más (decidido con el usuario): A necesita eventos con beam slice fiable, y ahí la K (casi siempre dentro de una traza de la beam slice) se guarda completa; de los 35 A de fuera tras la cadena, 33 están en eventos sin beam slice. Descartado el "parche de hits" alrededor de los candidatos en el módulo.
- **Medida B, primer estudio (`xs_measureB.C` sobre `xs_v100.root`, 23-nov), cadena entera, error de un recuento con 6x la estadística del MC:** haz e/mu/pi (63.012 partículas, 0,036 mu de señal true por partícula): dentro 145 de señal (eficiencia 6,3 %), pureza 0,33, error 5,9 %; fuera 60 (2,6 %), pureza 0,24 (pileup 21), 10,9 %; juntas 205 (9,0 %), 5,3 %. Haz K (2.633, 0,19 por partícula): dentro 33, pureza 0,54, 9,7 %; juntas 45, pureza 0,50, 8,6 % (corregido: el fondo se escala por especie, con haz de K solo 42 % de eventos normales, x2,38). Haz p (7.010, 0,009 por partícula): 5 seleccionados, pureza 0,08: sin medida. **Ajuste del pico por especie (`xs_fitB.C`, fondo escalado por especie):** haz e/mu/pi dentro: N = 171 ± 25 frente a 167 de señal B (pileup 12): sesgo +1-2 %, error 6,3 % con 6x estadística; **funciona**. Fuera: -17 % frente a todos los mu de K y +14 % frente a la señal B (pileup 27 de 99): no sirve sin tratar el pileup. Haz K: sesgo +48-52 % (dentro y fuera): el fondo de piones (K0S -> pi+ pi-, K+ -> pi, piones de 260-310 MeV/c) tiene estructura cerca de la ventana y exp(pol2) no la describe: hace falta una plantilla de fondo del MC o separar mejor mu de pi. Haz p: sin medida. **Exceso de carga en la parada del pi+ (pi+ -> mu+, 4,1 MeV), `pimu_endcharge.C`:** con 50 ficheros (20 mu, 30 pi que se paran) tendencia débil (carga de los dos últimos hits / referencia: mu 1,27, pi 1,39, AUC 0,65 ± 0,08); falta correrla sobre `v1_00`; esperado modesto (recombinación del mu de 4 MeV, último hit parcial, Michel en los dos): como mucho variable de un BDT. Pendiente para B: fracción de e y mu en el grupo e/mu/pi, pileup fuera, eficiencia del PID del haz, variantes de modelo para comparar.
- **Orden decidido con el usuario (23-nov): primero la medida B por especie del haz, después A con piones** (si el estudio con el vértice perfecto dice que la topología separa las secundarias). B = mu+ de K+ en reposo (K+ que se paran y dan mu nu) por partícula incidente de cada especie, en blanco grueso: mezcla producción (toda la cascada), transporte hasta pararse y desintegración; se compara con el MC completo y sus variantes (como HARP o NA61 con blancos réplica); integrada y, si hay estadística, frente a la profundidad (z del inicio del mu). mu de K en reposo por evento (cadena del haz que dispara, `v1_00`): pi+ 4,7 %, p 0,9 %, K+ 19 % (casi todo la K del haz tras K+ -> K+: transporte y frenado de K+ en argón, la firma de p -> nu K+). Pendiente para B: pileup (fuera de la beam slice), contenido del haz (e/mu/pi no se separan: corregir e+ y mu+), PID del haz en el análisis. A con protones no tiene estadística a 6 GeV.
- **Composición para A (`kaon_origin_v100_v2.log`, 23-nov), mu+ de K+ en reposo con la cadena hasta el haz que dispara:** haz pi+ 2.284: A 1.288 (56 %), secundarias 996 (44 %; madre pi+ 528, K0L 365, pi- 70, K0S 26). Haz p: solo 65 (32 A): la medida A con protones a 6 GeV no tiene estadística. Haz K+: 504 (382 K del haz). Pileup aparte: 1.702. Momento de las madres: K0L 0,5-4 GeV/c; pi+ sobre todo > 1 GeV/c (224 > 4). **Opción a, haz pi+:** 506 secundarias con cadena solo de pi+; pasan a A con r >= 0,5 / 0,7 / 0,8 / 0,9 / 0,95: 294 / 239 / 222 / 189 / 121. No hay hueco: r cambia A en ~5-8 % (la prueba local con 4 casos engañaba). Propuesto definirla por lo que se ve (pérdida de energía y ángulo para los que la primera interacción no deja nada visible), no por un r arbitrario; pendiente de decidir con el usuario.
- **Plan acordado (23-nov, tras la revisión de la selección):** los datos se miran al final (primero hacerlo bien en MC). (1) Hecho: veto de los huecos y Michel por hits por defecto; los pi+ de K -> pi+ pi0 no llegan al ajuste. (2) Antes de decidir la producción de `v1_01`: `mu_cand_v100b` (pileup `tKOrigin` 6 y conexión con el vértice) y longitud de los mu-shower desde los space points (`sh*`, `c57c0e5`; necesita otra pasada de `mu_candidates_minitrees` sobre `v1_00`, que incluye todo lo anterior). (3) `kaon_acceptance_minitrees.C` (`ecf3ba4`) sobre `v1_00`: mapa de aceptancia física en (T_K, theta_K), K+ por interacción, destinos, opción a. Prueba local (50 ficheros): 0,11 K+ por interacción de pi+ en el FV.
- **Workflow 23480 (23-nov): `v1_00` completo con el módulo nuevo (`MuCandidateShowers` encendido)**, sin prueba corta (decisión del usuario), tarball rehecho tras borrar las salidas sueltas de highlandPD (`pack_runtime.sh` ya las excluye: highlandAnalysis `b5a8e01`). Vigilar los primeros lotes (`summarize.sh`, `count_module`); al acabar, `collect.sh 23480 mc <fecha>v100s` (carpeta nueva; la de `20261120v100` se queda), `summarize.sh`, `to_persistent.sh` (minitrees y stats). Pendiente: tag (propuesto `dunesw_v09_56_00d01`) sobre los commits del tarball. Será la muestra de referencia para la nota técnica.
- **Nota técnica (empezada el 23-nov):** `~/Documents/Work/DUNE/analysis/PDSP/claude/technote` (git propio, fuera de los repos; decisiones del usuario: en inglés, técnica pero entendible, mismo formato que la de la tesis en `.../secondary_kaon_analysis/technote/main`, cuya bibliografía se copió). Compilar con `pdflatex main.tex; bibtex main; pdflatex main.tex` (dos veces). Orden pedido por el usuario: primero introducción (`1_intro`) y truth (`3_truth`: señal, origen de la K, definiciones de A y B, aceptancia, requisitos del módulo), hechas (`1de94bd`); el capítulo de muestras (`2_samples`, comentado en `main.tex`, por eso la truth sale como capítulo 2) es consecuencia de la truth; después selección, B y viabilidad de A. Figuras de la truth con `test/phase2/technote_truth_figs.C` (`accd557`) sobre `kaon_acceptance_v100.root`. Principios: cada figura y número dice qué macro y muestra lo da; números provisionales en naranja (`\prov`), pendientes en rojo (`\todo`); rehacer todo con la muestra de referencia (workflow 23480). Pendiente: cita del PRD de la tesis (no está en el `.bib`), números legibles en los mapas 2D, la revisión del usuario. No poner números de memoria: sacarlos de los logs (pasó con las secundarias: 1.151, no 1.138; y 159 mu en la ventana con madre que no es K+).
- **Decisiones (24-nov, revisión de la nota):** (1) opción a: antes de elegir entre r y lo visible, estudiar la correlación de r con la topología (quizá r alto = la partícula del haz con una sola hija, el pi que sale). (2) A se define para K+; estudiar cómo ampliarla a extrañeza (K0 -> K+), sin decidirlo de antemano. (3) Siguiente en la nota: el capítulo de selección (la selección busca signal muons, independiente del origen de la K), con números provisionales de `v1_00` (23410).
- **Estudio pedido por el usuario (24-nov): el pion del haz que sobrevive (opción a).** Truth: hijas de la interacción que acaba con el pi del haz, para el pico (r_min > 0,9) y el continuo: ¿solo el pi que sale (difractiva)?, ¿pi + nucleón o fragmento (inelástica pequeña)?, ¿dos o más hadrones cargados?; hijas visibles, ángulo pi-pi, energía transferida. Reco: cómo se ven en la beam slice (dónde corta Pandora, kink o cambio de dE/dx en la traza del haz, protones cortos en el vértice) frente a la A estricta. Objetivo: criterio reco que identifique el pi superviviente y lo separe de la producción secundaria genuina. TODO en `3_truth` (opción a). Encaja con el truth skim propuesto (árbol plano de truth hecho en FNAL y analizado en local; pendiente de confirmar).
- **Para el capítulo de fondos de la nota (no en la truth, que solo define la señal; decisión del usuario 24-nov):** 159 mu+ de desintegración en la ventana [230, 241] con madre que no es K+ (`kaon_origin`, `v1_00`; probablemente pi+ en vuelo, confirmar el PDG).
- **Pendiente para cuando acabe el 23480 (24-nov, en FNAL):** dos comprobaciones de truth para la nota (TODO en `3_truth`). (1) Pileup (`tKOrigin` 6): ¿otras partículas del haz o halo? PDG y momento de la raíz, (x, y) en la cara de entrada, tiempo respecto al trigger. (2) Ventana del mu [230, 241] MeV/c: momento true de los mu+ de K+ en escala log, fracción dentro frente a [210, 260]; una K de 50 MeV/c da 235,5 ± 26, así que la ventana solo deja K de menos de ~10 MeV/c, y la aceptancia usa 50. Intro (24-nov): comparación de modelos de Geant4 11.2.2 hecha en `technote/tools/g4models` (Bertini/FTF x1,6-1,8 en pi+, x2,7-4,6 en p a 3-6 GeV); falta repetirla con el Geant4 de dunesw v09_56 y cerrar el TODO de la versión y la transición.
- **No se lanza más producción** (`v1_01`-`v1_09`) hasta tener claro, analizando `v1_00` (workflow 23410, recogido en `pdsp/mc/20261120v100`), que los minitrees tienen toda la información necesaria (decisión del usuario, 23-nov). El prestage sigue por bloques (`v1_01` en disco; `v1_02` lanzado).
- Tag `dunesw_v09_56_00d00` creado (23-nov, anotado, en local; push de tags pendiente, lo hace el usuario: `git push origin dunesw_v09_56_00d00` en los tres). Decidido ponerlo sobre los commits del tarball (highland `50e0989`, highlandPD `ca2e848`, highlandAnalysis `bc6e41d`), no después de los arreglos de los análisis: el tag dice qué código hizo los minitrees, y todos los bloques tienen que salir con el mismo tarball.
- Copia a persistent (23-nov): `to_persistent.sh` usa ahora `ifdh cp` con el token interactivo (`IFDH_TOKEN_ENABLE=1`, `IFDH_PROXY_ENABLE=0`, `--force=https`), highlandAnalysis `9667a94`, probado en FNAL (6 de 6 ficheros de scratch a persistent, 23-nov). Decisión del usuario: solo herramientas recomendadas por DUNE, nada de `curl` a mano. La versión anterior fallaba con origen en scratch: su `xrdcp` se autentica con el proxy X.509 (`Auth failed (source)`), y en la dunegpvm del token interactivo no había uno válido.
- `count_module_minitrees.C` se corre sobre la lista de **salidas** (como `mc_big19.txt`), no sobre `filelist_mc_6GeV_v1_00.txt` (entradas de SAM). Puede ir desde scratch, sin esperar a persistent.

### Análisis de producción (secondaryKaonProductionXS), 20-21 nov

Objetivo: PRD con la medida A, sigma de producción de K+ en la primera interacción del haz (luego doble diferencial en T_K, theta_K). Señal: la primera K de la cadena (subiendo las K+ -> K+ de `kaonplusInelastic`) es hija directa del haz que dispara. Las K+ de interacciones secundarias (K0L, pi, neutrones) son fondo, y la K+ del haz tras K+ -> K+ no es producción. La medida B (rendimiento en blanco grueso) sirve como primer paso de validación.

Macros (`test/phase2/`, sobre el árbol plano de `mu_candidates_minitrees.C`; las de `mu_cand_*` leen en una pasada con `mu_cand_common.h`, ~10 s): `mu_cand_cutflow.C` (cadena, N-1, espectro), `mu_cand_plots.C` (PDF por categoría: inicial, variables dentro/fuera de la beam slice, cortes), `mu_cand_scan.C` (umbrales), `mu_cand_pions.C`, `mu_cand_signal.C` (pérdidas y escala de rango), `mu_cand_fit.C` (ajuste del pico con pseudoexperimentos), `mu_cand_eff.C` (reparto de la eficiencia), `kaon_origin_minitrees.C` (origen de las K en la truth). Figuras en `~/Documents/Work/DUNE/analysis/PDSP/claude/plots/mu_candidates/`.

Resultados con `mu_cand_big19.root` (73.070 eventos de MC a 6 GeV):
- Dentro y fuera de la beam slice son poblaciones distintas (pasadas de Pandora distintas): cadenas de cortes separadas (`InSliceSteps`, `OutSliceSteps`). Fuera, Pandora cuelga los rayos delta como hijas: el número de hijas solo sirve dentro.
- Cadena corta (chi2 mu < 6, Michel de la partícula > 0,02, ventana [205, 240] MeV/c, más geometría por población): 236 de señal, ~680 de fondo, S/B 0,35 (dentro 0,38, fuera 0,27). Optimizado en la misma muestra: optimista.
- Fondo que queda: ~60 % pi+- de interacciones de pi del haz, mitad trozos de piones más largos y mitad piones enteros que se paran (pi+ con Michel: casi irreducible salvo por la forma del Bragg y lo que hay en el inicio).
- Rango: pico en 228 MeV/c (2 cm más corto que la truth en los mu bien reconstruidos), anchura ~8 MeV/c. Ajuste gaussiana + exp(pol2): sesgo +12 % dentro y +45 % fuera con la señal de la tesis, 2-6 % con la señal ampliada (los mu+ de K+ sin cadena completa en la truth hacían un pico en el fondo). Error estadístico dentro: 15 % con esta muestra, ~6 % con 6 veces más (los datos de 6 GeV).
- Eficiencia (K en reposo): 7,9 % final. Reconstrucción: 72 % con PFParticle, 46 % traza (Pandora llama shower a ~1/3 de los mu emparejados), 37 % en la ventana y con la geometría del módulo. El 35 % de la señal está en eventos sin beam slice (para A no sirven: la probabilidad de beam slice entra en la eficiencia y es un sistemático que hay que validar en datos).
- Origen de los mu+ de K+ en reposo (34, 50 ficheros locales, antes del arreglo del módulo): primera interacción 24 % (la mitad con K+ -> K+), secundarias 21 %, K+ del haz 9 %, cadena cortada o sin madre 41 % (arreglado en el módulo).
- Pico raro a ~570 MeV/c: trazas del haz cortadas en el electron diverter (z ~ 220 y 440 cm, dice el usuario).
- Descartado: K+ del haz paradas como muestra de control (a 6 GeV casi ninguna se para: 2 en la ventana en 73.000 eventos).
- **Revisión de la selección (23-nov, `mu_cand_review.C` y `mu_cand_fit.C` sobre `mu_cand_big19v2.root`, 70 % de la muestra; optimizado y evaluado en la misma muestra):**
  - Corte de Michel: la CNN media de la propia partícula solo ve el Michel cuando Pandora lo pega al mu. Con hits Michel a < 10 cm de la parada (`mucut::gMichelHits`, apagado por defecto): dentro +17 % de señal a igual fondo, fuera +23 %. Ajuste dentro: error x6 8,1 -> 7,7 % (6,5 % con el veto de los huecos), sesgo +41 -> +15 % (+11 %). **Encendidos por defecto `gMichelHits` y `gGapVeto` (23-nov, decisión del usuario)**; los números anteriores al 23-nov se reproducen con los dos a false; con ficheros sin las ramas del 20-nov, `Load` avisa y la cadena vuelve a los cortes antiguos.
  - **Fuera de la beam slice el ajuste no está bajo control:** sesgo +64-78 % con cualquier variante. Bajo el pico, tras la cadena: 48 de señal frente a ~8 mu+ de K+ que no son del haz que dispara y ~11 mu+ de desintegración con la madre no guardada (casi seguro pileup; confirmar con `tKOrigin` 6 en `mu_cand_v100b`). Hasta resolverlo, fuera no sirve para medir.
  - **K+ -> pi+ pi0 ya está entre los candidatos:** pico de los pi+ en p de rango (hipótesis mu) 165-180 MeV/c; 269 pi+ de K+ frente a 993 mu de K en reposo con los cortes del módulo (180 con p true ~205: K en reposo). La cadena corta casi los elimina (tras ella, sin la ventana: 2 dentro, 0 fuera): no deforman el ajuste y el modelo no necesita un segundo pico (comprobado el 23-nov). Como canal necesitaría su propia selección (chi2 de pión, fotones del pi0 en el inicio).
  - **Showers:** son shower para Pandora el 21 % de la señal dentro y el **49 % fuera**; la longitud de la traza forzada no sirve (forzada/true 0,82 [0,25, 1,62]). Hace falta una longitud desde los hits (eje principal + pico de Bragg). Decide `MuCandidateShowers` (fuera solo se guardan completos con él): probarlo con los showers de la beam slice de `v1_00` antes de lanzar `v1_01`.
  - Longitud: reco - true mediana -3,8 cm, (84-16)/2 = 8,8 cm (5,2 con Michel alrededor). Se pierde en el inicio (mediana 3,7 cm; 84 % en 23 cm; sin nada en el inicio 6,7 / 30 cm); la parada está bien (0,9 cm; 0,1 con Michel). Arreglar el inicio estrecharía el pico y la ventana.
  - `vtx>15` (dentro) quita el 13 % de la señal A y el 2 % de las secundarias (N-1): va en contra de la medida A (K cortas).
  - Descartado: orientación (25 % mal orientada, pero aceptando cualquiera de las dos solo entran +3/+6 de señal con +34/+31 de fondo); K y mu fundidos (7-8 % de la señal; el pico de Bragg interior no separa: S 14 frente a B ~9.300); candidatos repetidos (0).
- **Variables nuevas (23-nov, `mu_cand_newvars.C` sobre `mu_cand_big19v2.root`, ~70 % de la muestra: el `nohup` de FNAL murió en el evento ~51.000 al cerrarse Apptainer, sin árbol `sig`; lanzar las macros largas dentro de tmux).** AUC tras la cadena corta (fondo restante: dentro 277 sin escalar, fuera 168; error ~0,03-0,05):
  - Dentro: hits de Michel alrededor de la parada (`arNMichel5`/`10`/`20`, `arMichel5`) 0,72-0,73 aunque la cadena ya corta en `cnnMichel`; `trMean` 0,65 (señal menor), `kDEdx` 0,66, `asCharge5` 0,66, `cosBeam` 0,62. Hijas de Pandora: nada (~0,5).
  - Fuera: actividad alrededor de la parada y del inicio: `arN20` 0,84, `arCharge20` 0,84, `asCharge10` 0,80, `arN10` 0,80, `asN10` 0,78.
  - Lo que acaba en el inicio (`k*`) solo existe en el 54 % (dentro) y 24 % (fuera) de la señal: 0,55-0,66.
  - Ninguna variable distingue la señal de la medida A (`tKOrigin` 0-1) de la de otros orígenes salvo z (0,60-0,63: las K de la primera interacción están antes). Entre los mu de K con cadena completa tras la cadena corta, solo ~45 % son de la medida A (dentro 47 de 107: secundarias 46, K+ del haz 14): **hace falta una variable de vértice de producción** para separar las K secundarias.
  - Variables de vértice que ya había tampoco separan A de otros orígenes (dentro, tras la cadena): `vtxMin` 0,55, `startZ` 0,53, `kLength` 0,61; mediana de `vtxMin` por origen: 0 → 49 cm, 1 → 93, 2 → 98, 3 → 77 (además dependen de la física: T_K y dónde interactúa el haz). Conclusión (23-nov): las variables nuevas mejoran la identificación del mu de K, no la atribución a la primera interacción; tras mejorar la identificación, las K secundarias pasan a ser el fondo principal de A. Propuesto: variable de conexión vértice primario -> inicio del mu (hits/dE/dx a lo largo de esa línea, con subida de Bragg de la K), cuantificar la dependencia de modelo de la fracción de secundarias, y quitar las K+ del haz con el PID del haz.
  - **Definición de la medida A, opción a (decidida con el usuario, 23-nov):** subir también por la partícula del haz que sobrevive a una interacción casi elástica (misma especie, conserva al menos una fracción r del momento), como con K+ -> K+; en datos esa primera interacción puede no verse. r sin fijar: `kaon_origin_minitrees.C` (`75b868b` y siguiente) da, por especie del haz, la composición A / secundarias / K+ del haz, la madre y el momento de las secundarias y cuántas pasan a A con r = 0,5-0,95. Fijado r, cambiar igual `IsProductionSignal` (`secondaryKaonProductionXSAnalysis`) y `KOrigin` (`mu_candidates_minitrees_impl.C`). En la prueba local (50 ficheros) la madre más frecuente de las secundarias es el K0L.
- Diverters (huecos entre APAs): extremos del fondo apilados en z ≈ 226-235 y 461-466 cm. El pico de ~570 MeV/c dentro son trazas del haz de la entrada (z ~ 30) a z ~ 230 (76 % con un extremo ahí). Veto |z - 230|, |z - 462| < 5 cm tras la cadena corta: fondo -28 % dentro y -20 % fuera, señal -6 % (geométrico).
  - **Conexión con el vértice primario (23-nov, `mu_candidates_minitrees` con ramas `vc*`, `lk*`, `dStartV`, `dStopV`, `tVtxErr`, `tLkSIsK`; sin correr aún sobre `v1_00`).** El corredor recto V -> inicio del mu falla: las K de ~1 GeV/c recorren > 1 m y se curvan. La conexión topológica (PFParticle con un extremo a < 10 cm de V y el otro a < 10 cm de un extremo del mu, o un extremo del mu a < 10 cm de V para las K cortas, que además dan la vuelta a la orientación por dE/dx) acierta en los casos mirados (50 ficheros: 3 de 3 A dentro del volumen; 0 de 4 secundarias o K del haz). No identifica el mu: dentro de la beam slice salen conectados el 63 % de los pi y el 51 % de los p (vienen del mismo vértice); fuera casi nada (0-1 %). Complementaria a las variables de Michel y actividad. La medida A necesita volumen fiducial en el vértice (hay haces que interactúan antes del TPC).
  - **Conexión con el vértice sobre `v1_00` (`mu_cand_conn.C` con `mu_cand_v100b.root`, 23-nov): no sirve todavía.** Dentro, tras la cadena: A conectada el 22 % (10 cm), secundarias 12 %, K del haz 23 %, pi 15 %; pureza para A 15 % sin conexión, 22 % con ella pero quedan 18 A. Causa: el vértice (final del primer PFParticle de la beam slice) está a una mediana de 24 cm de la interacción true (84 %: 110 cm; ~10 cm son SCE, el resto vértice mal). Cuando el enlace es la K (28 de 72), su otro extremo cae en el inicio del mu (mediana 1,1 cm): la conexión encuentra la K, falla el ancla. Fuera de la beam slice, la señal A está casi toda en eventos sin beam slice (33 de 35 sin vértice): para A hace falta un vértice propio (traza del haz + space points). **Pileup confirmado:** tras la cadena, dentro 9 frente a 81 A (11 %); fuera 23 frente a 35 A (66 %); con los cortes del módulo, 628 de 695 fuera (297 en eventos sin beam slice), 34 % IsClearCosmic. Siguiente propuesto: anclar la K a la traza del haz (distancia del otro extremo del enlace a la trayectoria del primario o al eje), no al final del primario, y un buscador de vértice propio.
  - **Aceptancia física (`kaon_acceptance_v100`, 23-nov), haz pi+:** 0,079 K+ por interacción inelástica en el FV (2.454 K en 31.232 interacciones). Destino: en reposo -> mu nu 35 %, -> pi+ pi0 11 %, -> otro 8 %, en vuelo 17 %, interacciona 29 %. Fracción que da mu nu en reposo contenido: 34 % en total; por T_K 56-58 % (< 200 MeV), ~50 % (200-400), 34 % (400-600), 28 % (600-800), 22 % (> 800); sube con theta (27 % a 0-15°, 66 % a > 90°) por la correlación con T. Cubre todo el espacio de fases sin huecos. Espectro de producción (A estricta): T_K mediana 662 MeV [200, 1720]. Haz p: 52 K (0,012 por interacción, 6 veces menos que pi+, y ~12 % del haz): la medida A con protones no tiene estadística ni en datos. Opción a (`kprod`, toda la producción): 1.062 K de nivel >= 1 frente a 2.454 de A estricta; pasan con r >= 0,5 / 0,8 / 0,9 / 0,95 / 0,97 / 0,99: 677 / 500 / 413 / 271 / 171 / 26 (sin hueco: r mueve A un 7-17 %; definirla por visibilidad). `mu_cand_v100c.root` salió sin las variables sh* (versión de la macro anterior a `c57c0e5`): los showers se estudiarán con `xs_v100.root` (cand_sh_*).
  - Vértice perfecto para la viabilidad de A (`bd8b9b5`): último hit del haz true a lo largo del eje, en el sistema de la reco; a 7,5-19,5 cm de la interacción true (SCE) frente a 9,5-120 cm el de Pandora (50 ficheros). Pendiente: correr el análisis sobre `v1_00` en FNAL (`test/phase2/run_xs_parallel.sh mc_v100.txt xs_v100.root 10`) y medir conexión con el vértice perfecto y el efecto de exigir la interacción a z > 30 cm.
  - Huecos entre APAs, decidido con el usuario (23-nov): el veto va en el análisis (cadena de `mu_cand_common.h`, y después en la selección de producción), nunca en el módulo (no se tira información en la producción). **Futuro, mejor que el veto:** unir los trozos cortados en un hueco (candidato que acaba en el hueco + traza alineada que empieza al otro lado) con lo que ya guarda el minitree: el trozo de pión sale de la ventana por longitud y se recupera el ~6 % de señal que pierde el veto.
  - Veto de los huecos en la cadena corta (`mucut::gGapVeto`, `ce4bc97`, apagado por defecto; 70 % de la muestra): dentro S/B 0,35 -> 0,46, error del ajuste x1 20,9 -> 16,8 % (x6: 8,1 -> 6,6 %), sesgo 41 -> 25 % (señal de la tesis; el resto es el bulto conocido de mu+ de K+ con la cadena cortada); fuera S/B 0,26 -> 0,30, error casi igual. Pendiente de decidir si se enciende por defecto.
- Una CNN o un BDT: primero un BDT con las variables nuevas; ojo con esculpir el espectro de rango y con datos frente a MC.

## Origen de los análisis nuevos (19-nov)

    - **Análisis nuevos (decidido con el usuario, 19-nov).** `secondaryKaonAnalysis` y `secondaryKaonSelection` son el análisis de la tesis, publicado en PRD: no se tocan, ni para adaptarlos a los minitrees nuevos. Se harán dos análisis nuevos, agnósticos respecto a medidas anteriores:
      1. **Producción:** sigma(pi+/p/K+ Ar -> K+ X) inclusiva a 3, 6 y 7 GeV, y doble diferencial en (T_K, theta_K) para separar modelos que discrepan ~30 %. Selección solo con el mu de K+ -> mu+ nu en reposo (no hace falta reconstruir la K). Idea: T_K por CSDA de la distancia vértice de producción -> inicio del mu y theta_K de esa dirección; hace falta el vértice de la interacción del haz también sin beam slice (p. ej. space points de `reco3d` a lo largo de la traza de la instrumentación del haz). Cuestiones abiertas: corrección por supervivencia de la K hasta pararse (depende de la sección eficaz de reacción: acopla los dos análisis), K de interacciones secundarias (blanco grueso), PID del haz (e/mu/pi juntos a 6-7 GeV), definición de señal con haz de K+ (K+ de la dispersión del propio haz), segundo canal K+ -> pi+ pi0 (pi+ de 205 MeV/c).
      2. **Reacción:** con K que se paran (etiquetadas por el mu), momento por CSDA o TLEFit (arXiv:2409.18288: ajusta la longitud que falta comparando dE/dx con Bethe-Bloch; para piones resolución < 6,5 %, sesgo < 4 % en MC, mínimo 15 hits; sensible a la recombinación en la región de Bragg). Sigma elástica por encima de un ángulo e inelástica con la K continuando y algún hadrón. Delta T = TLEFit del segmento entrante (su CSDA(L') es la energía en el quiebro) menos rango del saliente separa los canales. Cuidado: exigir que la K se pare quita las K que sufren otros canales y sesga el denominador del thin slice (corregir con MC y cuantificar pronto); quiebros múltiples; el ángulo mínimo lo fija el buscador de quiebros.
      - **Análisis de producción = `secondaryKaonProductionXS`** (antes `secondaryKaonXS`; paquete `secondaryKaonAnalysis`). Primer estudio (20-nov): `test/phase2/mu_candidates_minitrees.C` (`bf66c7c`): árbol plano `cand` (trazas con p de rango de mu en [100, 600] MeV/c, ~50 variables y truth) y `sig` (mu+ true de K+). Con 50 ficheros locales (8 de señal en la ventana; orientativo): ~3,5 candidatos por evento con los cortes del módulo (beam slice: p y pi del haz; fuera: mu cósmicos y trozos EM); protones fuera por dE/dx en la parada; cósmicos lejos del eje, `IsClearCosmic` 65 % y bajando; CNN de Michel de los hits propios del extremo de parada ~10x en la señal (el Michel queda pegado al mu: otro PFParticle a < 10 cm del final solo en el 35 %); orientación de Pandora casi aleatoria (parada por el pico de Bragg). Lanzado en FNAL sobre `mc_big19.txt` → `mu_cand_big19.log` y `mu_cand_big19.root` (traer el root a local).
        Ideas propuestas: ajustar el espectro de rango (pico monoenergético a ~54 cm) en vez de cortar; fondo cósmico desde bandas laterales en datos (distancia al eje, dirección vertical); trazas K+mu fundidas por un pico de Bragg interior; mu+ de K+ del haz parada como muestra de control en datos (calibrar pico, resolución y Michel); segundo canal K+ -> pi+ pi0.
      - Para el módulo: guardar completos los candidatos a mu y todo lo que esté alrededor de su inicio (la K), también en eventos sin beam slice en datos, con un ancla de "viene del haz" que no sea la beam slice (volumen del haz como `CosmicsMode 3`, tiempo, o el slice si tiene más trozos del haz). Medir su coste. Esto decide el criterio de cósmicos.


## 28-nov: medida B simulada con v1_06-v1_09 de pseudo-datos (d01c, beam_reach)

- `measB_beampid` con `beam_reach` (v1_00-v1_05 d01c): mu reconocidos como mu del 32 % al 72 % (zCut 550); fracción de pi
  sin corregir 0,832 frente a 0,831 true (la matriz casi no corrige); sensibilidad a la supervivencia de los pi +-0,3 %.
- `measB_mock` con `pdFile` (MC = impares de v1_00-v1_05, PD = v1_06-v1_09 enteros, 339.000 disparos; zMu 550):
  pi+: 0,0689 +- 0,0051 (7,3 %) frente a 0,0721 true, cierre -4,5 % (-0,64 sigma solo con el error del ajuste); pulls
  media -0,20, anchura 1,20. K+: 0,335 +- 0,037 (11,1 %) frente a 0,290, +15,6 % (+1,2 sigma); pulls +0,18 / 0,81.
- **Falta en el error la estadística del MC en r** (r = mu de B true / mu de K del espectro): ~5,5 % para pi (331 mu de K
  en el espectro del MC) y ~13 % para K (62). Con ella (añadido a measB_mock el mismo día: r = 6,73 +- 5,1 % pi, 8,10 +- 11,9 % K)
  los cierres son -0,53 sigma (pi, error total 8,9 %) y +0,83 sigma (K, 16,3 %). El error de r es común a todos los trozos:
  no cambia la anchura de los pulls (1,2 con 10 trozos es compatible con 1: la anchura tiene ~0,24 de error). En K se ve directamente: r del MC 8,10 frente a 6,81 en los PD (913/134).
  En la medida real el MC son los 10 bloques (sin pseudo-datos), pero solo la mitad impar (la par entrenó el BDT):
  reentrenar el BDT con k-fold (2 mitades cruzadas) dobla el MC útil. Propuesta: (1) añadir el error de r a measB_mock;
  (2) BDT k-fold.

### 28-nov: BDT en dos mitades cruzadas (k-fold)

- Gemelo del BDT final entrenado con la mitad impar (`opt_flat3`, mismas 10 variables y opciones; `opt_bdt2.C` con
  `trainHalf = 1`): `opt_bdt_final_h1/`. En su mitad de prueba: error de B 4,5 % (umbral propio 0,21-0,24). Con el
  mismo umbral los dos BDT deciden igual en el 98,3 % de los candidatos de la ventana; el gemelo deja más fondo a 0,19
  (1,9 frente a 1,2 %): umbral del gemelo **0,20** (misma eficiencia de señal: 43,0 frente a 43,8 %).
- `measB_mock` con `weights2`: entrada par -> gemelo, impar -> final; MC = todo v1_00-v1_05 (x2). PD = v1_06-v1_09.
  r: pi 6,64 +- 3,5 % (677 mu de K seleccionados; antes 5,1 %), K 7,05 +- 7,9 % (137; antes 11,9 %).
  Resultado: **K+: 0,287 +- 14,1 % frente a 0,290 (-1,0 %, -0,07 sigma)**; pi+: 0,0647 +- 8,8 % frente a 0,0721
  (-10,3 %, -1,31 sigma; pulls media -0,46 +- 0,4, anchura 1,28).
- El déficit en pi+ es del ajuste sobre esta realización de PD, no del k-fold ni del umbral (0,19/0,20/0,22 dan
  -12,7/-13,9/-11,9 % en N_K): en el propio MC el ajuste da +3,9 %; con solo el BDT final, -6,1 % sobre los mismos PD. Los
  recuentos de PD y MC escalado coinciden (total +1,4 %, mu de K +3,6 %, resto +0,3 %); el resto del fondo de los PD tiene
  un hueco en 200-225 MeV/c (-1,0 sigma) y excesos a los lados (175-200 y 225-250: +1,9 sigma), y exp(pol2) se los come
  (chi2 de los 10 bins de 25 MeV/c ~19: p ~ 0,04). Junto con el chi2 malo del ajuste con el BDT (TODO de la nota), apunta
  a que el fondo libre es demasiado flexible: probar a fijar la forma del fondo del MC (con una normalización o
  inclinación libres) y comparar sesgo y error.

### 28-nov: fondo del ajuste de B (`measB_mock`, `bkgMode`; logs `measB_mock_bkgmodes*.log`)

k-fold, PD = v1_06-v1_09. N_K del ajuste frente al true (pi+ / K+), pulls de pi+ en 10 trozos (media / anchura):
- 0 exp(pol2) libre (hasta hoy): -13,9 / +2,4 %; pulls -0,33 / 1,21; en el propio MC +3,9 / +2,3 %.
- 1 plantilla del MC (resto: ni mu de K ni pi de Kpi2) x N: -5,9 / +4,9 %; pulls +0,06 / 0,95.
- 2 plantilla x N (1 + a u): -7,7 / +5,5 %; pulls +0,04 / 0,97.
- 3, 4 plantilla alisada (exp(pol3)): -11,8 / +13-15 %; sesgo de +15-18 % en el haz K en el propio MC (el fondo tiene
  estructura que una exponencial no recoge: por eso exp(pol2) libre absorbe señal). Descartadas.
- Estadística de las plantillas del MC (300 réplicas Poisson de fondo, mu de K y Kpi2; ahora en el error del ajuste):
  5,8 % de N_K con plantilla (3,5 % con exp(pol2)); el chi2 de la plantilla (114/46) lo refleja. Error total de la
  cantidad publicada: pi+ 9,8 % (plantilla, modo 2) frente a 9,5 % (modo 0); K+ 14,4 frente a 14,9 %.
  Cierres con el modo 2: pi+ -3,8 % (-0,40 sigma), K+ +2,0 % (+0,14 sigma).
- **Propuesta: modo 2 como nominal** (sin sesgo en los pulls; la inclinación libre absorbe una diferencia suave de forma
  datos/MC). Con el MC de los 10 bloques la estadística de las plantillas baja a ~4 %. Sistemático de forma del fondo:
  comparar las bandas laterales de datos y MC (150-190 y 260-400 MeV/c, casi sin K) cuando se abran los datos; la
  inclinación ajustada en datos dice cuánto se mueve. Por defecto la macro sigue en el modo 0.

## 30-nov: medida C con las diez parejas y con pseudo-datos independientes (d01c)

Nota: las secciones fechadas "28-nov" de esta nota y del CLAUDE.md son del viernes 27-nov (tarde); se dejan como están.

- `pair_v104d01.root` rehecho en FNAL (27-nov, 40,8 MB, sin `Auth failed`) y traído: ya están las diez parejas.
- `measC_compare` (v1_00-v1_05 d01c, las seis parejas, sin excluir v1_04; log `measC_compare_v100to105d01c.log`; 183.060
  eventos impares, x 2,395 a datos): BDT solo mu 2.134 en datos (1.142 correctos); BDT + K al inicio 1.427 (659, 46 %);
  parejas de la tesis 4.076 (616, 15 %). Unión de parejas correctas: C 423 en MC = 1.013 en datos (3,6 % de C). Igual que
  con cinco bloques (27-nov).
- `measC_fm` (v1_06-v1_09, `oddOnly = 0`, independientes del BDT; `measC_fm_v106to109d01c.log`; **proyección corregida el
  30-nov**: la macro usaba 438.420/366.460 fijo, que con v1_06-v1_09 (339.000) daba un 8 % de menos; ahora datos / eventos
  usados): opción 2 con fmc a < 5 cm, chi2 K < chi2 p: 1.214 parejas en datos, 683 correctas (56 %); con dE/dx > 5,
  1.011 y 670 (66 %). fmk a < 3 cm + chi2 + dE/dx: 834, 610 (73 %). Opción 1 (BDT más suelto) no gana: a 0,10, 1.913 con
  769 correctas (40 %).
- Nota técnica actualizada (30-nov, technote `git log`): B con v1_06-v1_09 de pseudo-datos, k-fold, fondo modo 2 nominal
  (`measB_mock_kfold_mode2_d01c.log`: pi+ 0,0693 +- 9,8 % frente a 0,0721, -0,40 sigma; K+ 0,296 +- 14,4 % frente a 0,290,
  +0,14 sigma), tabla de modos 0-4, beam_reach; C entero rehecho (parejas, forced mother, codo, ángulos con hits).
- `measC_mock` con `pdFile`/`weights2`/`cut2` (como `measB_mock`; MC = v1_00-v1_05 enteros con el BDT en dos mitades,
  PD = v1_06-v1_09; `measC_mock_kfold_d01c.log`): 940 parejas en el MC (54 % correctas), 895 en PD (58 %).
  sigma true (> 20 grados) 21,5 mb (MC), 20,9 (PD); reco 178,6 y 196,8 mb; **c = 0,12**; medida 23,7 +- 1,3 mb, cierre
  +13,6 %. A 10 grados c = 0,68, +7,2 %; a 30 grados c = 0,06, +45 %. Versión antigua (v1_06-v1_09 par/impar,
  `measC_mock_v106to109d01c.log`): c(20) = 0,11, cierre +9 %.
- **Problema: el observable reconstruido no mide la dispersión.** El 40 % de las parejas *correctas* tiene un ángulo reco
  > 20 grados (201 de 508), cuando la fracción true es ~2 % (21,5 mb x n_Ar x ~42 cm). La "medida" es casi toda corrección
  (c = 0,12) y el cierre empeora con theta. Hay que estudiar el ángulo reco frente al true en las parejas correctas
  (angmax y prevangle por separado, rrMin, longitud mínima a cada lado del codo) antes de seguir. Además, la truth de la
  macro solo cuenta pasos de la trayectoria de la K madre (sin quasi-elásticos ni trozos siguientes): con la d01d
  (`TrueKChain`) pasar a la definición decidida (elástica + quasi-elástica a lo largo de toda la K).
- **Estudio del ángulo (`measC_angle.C`, `measC_angle_d01c.log`, 30-nov):** parejas correctas (fmc = K madre true, traza, < 5 cm,
  L > 5 cm; mu preseleccionado en la ventana, sin BDT, todas las poblaciones, los diez bloques): 2.035 K, solo 39 (1,9 %)
  con un paso true > 20 grados en la trayectoria.
  (a) **El 40 % de "dispersadas" de `measC_mock` viene casi todo de `prevangle`:** el 39 % de las K (802) tiene un trozo
  de otra partícula a < 3 cm de su extremo lejano, con ángulo > 20 grados en el 90 %. La traza cubre toda la K (L reco /
  L true 0,93): ese trozo está en el inicio de la K, o sea el vértice de producción o (si es quasi-elástico) la K madre.
  Con prevtruesame = 1 (la misma K partida) solo 50 casos.
  (b) `angmax` dentro de la traza: 4,9 % de codos falsos, casi todos en K largas (7,9 % con L > 80 cm, codo a > 40 cm de la
  parada) con L reco / L true 1,23: la K fusionada con otra traza. Quitar zonas cerca de la parada o del inicio no
  cambia nada. **Eficiencia para las dispersiones true > 20: 0 de 39** (angmax reco mediano ~3 grados): Pandora parte la
  traza en el codo, así que la dispersión nunca queda dentro de una traza.
  (c) Conclusión: la señal de una dispersión es la unión entre dos trozos, y el fondo dominante es el vértice de producción
  de la K. Falta saber cuántas de esas 802 uniones son quasi-elásticas (señal de C): con la d01d (`cand_truekc_*`).
  Ideas para separar: el trozo anterior acaba en la unión (no la atraviesa), es tipo K (chi2/dE/dx), sin más trazas en
  el vértice; quitar las K fusionadas (codo interno con L reco >> esperada). Las elásticas true > 20 son muy pocas
  (~2 %): C la dominarán los quasi-elásticos.
- **Respuesta del angmax reco al true (30-nov, `measC_angle` (2b), K no fusionadas):** casi plana: mediana reco 1,6 grados
  con true 3-5, 2,0 con 5-8, 2,1 con 8-12, 3,0 con 12-20. Los puntos de trayectoria de Pandora están alisados (ajuste lineal
  deslizante): no valen para ver codos dentro de la traza. Los minitrees guardan los hits crudos (canal, PeakTime, vista;
  `SaveHitsAllPlanes`): hay que ir a los hits. Propuesta discutida con el usuario: ajuste de verosimilitud por segmentos
  (ángulo local frente a la energía cinética del rango residual) con sigma elástica como parámetro, ver la respuesta del 30-nov.
- **Ángulos por segmentos con hits crudos (30-nov, `segment_angles_minitrees.C` + `_impl.C`, resumen `segment_angles_summary.C`;
  61 minitrees locales, `segang_local61.root/.log`):** por truth (K+ -> mu+ en reposo, partícula reco con más hits del plano 2
  emparejada a la K; control: su mu+). Hits del plano de colección (hilo x 0,4794 cm, PeakTime x 0,080 cm), segmentos de
  2/3/4/6 cm en RR dentro de un TPC, recta PCA, ángulo entre segmentos consecutivos; truth: cuerda de la trayectoria true
  proyectada a (z, x) y mayor paso 3D (tmax3d). KE del segmento con la tabla de KE frente a rango de la K (`PIDTables`;
  `ComputeRangeMomentum` no tiene K). Solo 12 K reco (46 true): sin estadística para los golpes (6 segmentos con
  tmax3d > 5). **Resultado: los hits sí ven los ángulos.** Con 3 cm: resolución |reco - true proyectado| 0,5 grados (mediana),
  0,8 (68 %), frente a la dispersión múltiple true ~0,3-0,5; núcleo |reco| 0,6 / 1,0 grados (mediana / 68 %). Cola no
  gaussiana: |reco| > 10 en el 3 % de los segmentos sin golpe true (2 % con KE > 100 MeV; 14 % con KE < 100, cerca de la
  parada); con los dos segmentos con >= 3 hits propios, 1,2 %, y quitando los hits de otras partículas 0,8 %. mu: 6,7 %
  (4,0 % limpios). Señal esperada por segmento de 3 cm: n sigma(> 10 grados) dx ~ 0,9 %: comparable a la cola. Falta:
  estadística (correrlo en FNAL sobre ~1.000 minitrees de v1_00), respuesta a los golpes true, origen de la cola.
- **d01d, 30-nov: pool de dCache caído.** Desde el inicio de la pasada, `Pool unavailable [1010]` (xrootd, scratch) en un 3-5 % de
  los minitrees de todos los bloques (45-117 errores por trozo a mitad de pasada) y en `segang_v100_1k`: la pasada se los salta
  sin parar. Consecuencias: (1) la d01d tendrá menos eventos que la d01c y en otro orden relativo: el k-fold por paridad de
  entrada (`e % 2`) y `opt_flat3` (entry) dejan de valer: un BDT evaluaría eventos con los que se entrenó. (2) Hay que
  rehacer los ficheros que faltan cuando vuelva el pool (o leer v1_00-v1_05 de persistent). Propuesto: k-fold por clave de
  evento (run, subrun, evt) con la paridad de la d01c como referencia, que no depende del orden ni de que falten ficheros.
- **Segmentos con 1.000 minitrees de v1_00 (30-nov, `segang_v100_1k.root/.log`, corrido en FNAL por el usuario; ~3 % de
  ficheros saltados por el pool):** 910 K -> mu en reposo, 194 K reco, 70.732 pares de segmentos. Con 3 cm: resolución
  |reco - true proyectado| 0,7 grados (mediana), 1,3 (68 %); cola |reco| > 10 en el 4,5 % de los segmentos sin golpe true
  (tmax3d < 3; 1,7 % con hits limpios). Respuesta a los golpes true: |reco| > 5 en el 9 % (sin golpe), 19 % (tmax3d 3-5),
  29 % (5-10), 55 % (10-20, solo 20 segmentos). Pero el ángulo true proyectado entre cuerdas solo pasa de 5 grados en el
  15 % de los golpes de 10-20 (el codo cae dentro de un segmento y no en su borde, y la proyección pierde parte). Solo el
  0,45 % de los segmentos tiene un golpe true > 10 grados: **la cola de la resolución (1,7-4,5 %) domina sobre la señal
  (<1 %)**. Para que el método funcione: codo con posición libre (ajuste de dos rectas por K o segmentos deslizantes) en
  vez de bordes fijos, 3D con dos vistas, limpieza de hits (deltas, otras partículas, multiplicidad) y entender la cola
  con los mu; después, toys de sensibilidad.
- **Corrección (30-nov, pregunta del usuario):** C está definida por encima de 20 grados (decisión del 27-nov; 30 variante). Los
  ~146 mb "por encima de 10 grados" de la verdad por pasos de trayectoria están contaminados por la dispersión múltiple entre
  puntos (2-6 grados cada ~2 cm): no son una sección eficaz elástica, y la "señal de 0,9 % por segmento" que salía de ahí
  no vale. Bajar el umbral sería una propuesta y necesitaría una verdad por proceso de Geant4. Por encima de 20 grados las
  dispersiones parten la traza: el método de los hits tiene que trabajar también a través de la unión de dos trozos.
  Nota técnica corregida (`e973f5c`).
- **Definición de C revisada (30-nov, decisión del usuario):** dispersión hadrónica con un K+ en el estado final (elástica +
  quasi-elástica) por encima de un umbral de 5-10 grados fijado por la resolución (20 y 30 variantes). Motivo: los puntos
  de la trayectoria llevan el proceso de Geant4 que cerró el paso (`AnaTrueTrajPointPD::Process`; el codo de una
  hadElastic en el punto i está entre los momentos i-1 e i, comprobado), y las elásticas de K+ en Ar de Geant4 son de
  pocos grados (16 en los 61 minitrees locales, 0,5-9 grados, mediana ~2): con 20 grados no había casi elástica. La
  dispersión múltiple entre puntos no pasa de 6,7 grados en el 99 %. Dispersión múltiple y Coulomb simple: fondo
  electromagnético modelado en el ajuste y calibrado con los mu. Separar elástica y quasi-elástica: después (pérdida de
  energía, actividad en el vértice, forma angular).
- **Verdad por proceso en `TrueKChain`** (highlandPD, para la pasada d01e): `truekc_nhe`, `_nhe5`, `_nhe10`,
  `_heangmax`, `_hekeatmax`, `_nqe5`, `_nqe10`, `_ncs5` (y `cand_truekc_*`). Probado en los 61 minitrees locales
  (`xs_local61d01e.root`): selección idéntica a la d01d (11.301 candidatos con nivel >= 1, 24 de señal); de las 35 K de
  la verdad, 1 con hadElastic (0,7 grados, 5,7 GeV), 18 con quasi-elástico > 5 grados. Estadística real: con la d01e.

## 30-nov, tarde: primeros xs_*d01d (v1_00, v1_01, v1_04, v1_09; en local)

- Eventos frente a la d01c: -2,7 a -2,9 % (pool de dCache caído; truth igual). Pesos: FTFP_BERT = 1 exacto (nominal).
- **B por modelo** (`measB_models.C`, solo truth, los 4 bloques; `measB_models_4bloques_d01d.log`): haz pi+ (162.427 que
  entran en el TPC, 7.416 mu de B): nominal 0,0718 +- 1,2 %; BERT 10.6 +13,6 %, INCL 10.6 +11,3 %, FTF 10.6 -22,6 %,
  BERT 11.2 +12,9 %, FTFP_BERT 11.2 -20,0 %, FTF 11.2 -31,3 %, INCL 11.2 +11,3 %. Haz K+ (8.634, 1.594): todos ~0 salvo
  FTF 10.6 -19,5 %. Por KOrigin: los pesos 0 de FTF 10.6 están solo en KOrigin 2 (secundarias: 902 de 4.070, 22 %), de
  ahí también el -19,5 % espurio del haz K. KOrigin 0 (primera interacción del pi): BERT 1,35, FTF 11.2 0,61, FTF 10.6 0,98.
  Confirma que la definición de las variaciones de FTF a baja energía está pendiente (`pesos_modelos.md`).
- **C con la cadena true** (`measC_angle` sobre los 4 bloques, `measC_angle_4bloques_d01d.log`): 773 parejas correctas; de
  las 287 con un trozo de otra partícula en el extremo lejano, **127 (44 %) son K con quasi-elástico o cadena de varios
  trozos** (prevangle > 20 en el 94 %) y 160 (56 %) vértice de producción (90 %). El 33,5 % de las K de las parejas tiene un
  quasi-elástico > 20 grados; elástica > 20 (trayectoria) solo el 2,5 %.
- **`measC_mock` con la verdad de la cadena** (v1_09, par/impar; `measC_mock_v109d01d.log`): sigma true (> 20) 131,5 / 138,9
  mb (antes 21 con solo la trayectoria), **c = 0,73** (antes 0,12), medida 124,9 +- 19,7 mb, cierre -10 % (0,6 sigma); a 30
  grados c = 0,74, cierre -0,4 %. Con la definición de cadena, el método de las uniones mide sobre todo quasi-elásticos y
  funciona razonablemente. Ojo: la longitud de la cadena true (media 161 cm) incluye trozos de alta energía (la K del haz)
  y la reco solo el último trozo: el denominador hay que hacerlo en intervalos de energía cinética (thin slice).
- **Con 9 bloques de la d01d (todos salvo v1_07; 618.200 eventos):** B por modelo (`measB_models_9bloques_d01d.log`): haz pi+
  nominal 0,0721 +- 0,8 %; BERT 10.6 +13,8 %, INCL 10.6 +11,2 %, FTF 10.6 -22,3 %, BERT 11.2 +13,0 %, FTFP_BERT 11.2 -20,0 %,
  FTF 11.2 -31,3 %, INCL 11.2 +11,3 %; haz K+ 0,288 +- 1,7 %, todos ~0 salvo FTF 10.6 -20,4 % (artefacto de los pesos 0).
  C (`measC_angle_9bloques_d01d.log`): 1.773 parejas correctas; uniones con otra partícula 697: 293 (42 %) quasi-elásticas o
  cadena, 404 (58 %) vértice; quasi-elástico > 20 en el 32,1 % de las K, elástica > 20 en el 2,1 %.
  `measC_mock` en v1_06 (par/impar, `measC_mock_v106d01d.log`): sigma true (> 20) 127 / 125 mb, c = 0,62, medida 145,9 +- 18,8
  mb, cierre +17 % (0,9 sigma); en v1_09, c = 0,73 y -10 %: c fluctúa ~15 % entre bloques con ~120 parejas por mitad.
- **Variables para clasificar la unión del extremo lejano de la K (30-nov, para la d01e):** `cand_fmc_prevtruepdg`,
  `cand_fmc_prevtrueismother` (truth: el trozo anterior es la K madre, paso K+ -> K+), `cand_fmc_prevchi2k`,
  `cand_fmc_prevdedx` (trozo anterior en el extremo de la unión), `cand_fmc_farn5`, `cand_fmc_farn10`, `cand_fmc_farhits10`
  (actividad: partículas con un extremo a < 5/10 cm del extremo lejano y sus hits). Planteamiento del usuario: toda K que
  se para vale para la parte elástica (su recorrido); si al inicio hay un trozo unido a > 20 grados, se mira si es fiesta
  hadrónica (vértice de producción: varias partículas, traza que llega de alta energía y atraviesa, cerca de la traza del
  haz: `farbeam`, `farvtx`) o un quasi-elástico de verdad (trozo anterior tipo K que acaba en la unión, poca actividad), y
  solo en el segundo caso la unión cuenta como quasi-elástico. La K no se descarta en ningún caso. Probado en local:
  selección idéntica; tiempo 308 s frente a 211 s en 61 ficheros (a vigilar en FNAL).
- **Preparación de la d01e (30-nov, tarde; probado en los 61 minitrees locales, selección idéntica a la d01d):**
  (1) `KaonProductionModels`: FTF puro solo por encima de 3 GeV del proyectil, transición lineal hasta 6 GeV, nominal
  por debajo; bin fino y fila de T_K solo con >= 20 K también en la tabla del modelo (media de kmodel_w de FTF 10.6 en la
  muestra local: 0,973 -> 0,999). (2) `TrueKChain`: verdad por proceso (`truekc_nhe*`, `nqe5/10`, `ncs5`, `heangmax`) y,
  en el árbol truth, ángulo y energía de cada elástica y cada quasi-elástico de la cadena (`truekc_heang/heke/qeang/qeke`
  [5]). (3) Forced mother: truth del trozo anterior y actividad en el extremo lejano (`ForcedMotherExtras`). (4) Ángulos
  locales con los hits (segmentos de 3 cm) del candidato (`cand_hseg_*`, control con los mu) y de la forced mother más
  cercana (`cand_fmc_hseg_*`). (3) y (4) solo con p de rango 150-400 MeV/c. Tiempo de CPU en las mismas condiciones
  (máquina cargada): d01d 288 s, d01e 332 s (+15 %).
- **k-fold por clave de evento (30-nov, `test/phase2/kfold_keys.h`; `measB_mock` y `measC_mock` con el argumento
  `kfoldRef`, p. ej. "xs_v100to105d01c.root"):** la mitad de entrenamiento se toma de la paridad de la entrada en la d01c,
  por (run, subrun, evt). Comprobado con la d01d (`measB_mock_kfoldkeys_d01d.log`; MC v1_00-v1_05 d01d, PD v1_06+v1_08+v1_09
  d01d): 0 eventos sin clave; pi+ 0,0707 +- 10,4 % frente a 0,0720 (-1,8 %), K+ 0,275 +- 16,7 % frente a 0,289 (-4,9 %).
  Con la d01d o la d01e hay que pasar siempre `kfoldRef`.

## 1-dic: d01e (10 bloques en local; MC v1_00-v1_05 juntados en `xs_v100to105d01e.root`, 356.920 eventos)

- Pasada: 10 bloques con `Hecho` y `highlandPD df2ed7c`; 1.537 de 76.546 minitrees saltados por el pool (2,0 %), solo en
  los bloques que empezaron por la mañana (v1_02, v1_07 y v1_08 sin ninguno: el pool volvió el 30-nov a mediodía). MC
  356.920 eventos (-2,6 % frente a la d01), pseudo-datos 333.170 (-1,7 %). No se repiten por ahora (decisión del usuario).
- **C, clasificación de la unión (`measC_join.C`, `measC_join_v100to105d01e.log`; parejas correctas, mu en 205-240):** 1.010
  parejas; 334 con un trozo de otra partícula unido a > 20 grados en el extremo lejano. **Verdad: el último trozo de la K
  tiene una K+ por madre (`truekc_npieces > 1`)**, no "el trozo anterior es la K madre" (`prevtrueismother`): en un
  quasi-elástico Pandora pega a menudo el p o el pi del mismo vértice (de 141 quasi-elásticos, solo 50 con la K madre como
  trozo anterior). Quasi-elásticos 141 (42 %, como en la d01d), vértice de producción 193 (trozo anterior pi+ 67, p 59,
  pi- 28, gamma 25). Variables: `farvtx`/`farbeam` separan (vértice: mediana 4 cm; QE 44-67 cm), `farn5`/`farn10`
  cuentan también el trozo anterior (`farn5 <= 1` = nada más que él), `prevangle` algo (QE mediana 68, vértice 103).
  **`prevchi2k` y `prevdedx` no sirven** (miden un pico de Bragg en la unión y la K madre no para ahí; chi2 ~70 en las
  dos clases). Cortes: `farn5 <= 1 && farvtx > 10` eff 52 %, pureza 60 %; `+ prevangle < 90` 39 % / 72 %;
  `farn10 <= 1 && farvtx > 10 && prevangle < 90` 31 % / 85 % (pureza sin cortes 42 %).
- **C, ángulos locales con hits (`cand_hseg_*`, mismo log):** los resúmenes por traza no separan. Signal muons (solo
  dispersión múltiple): `hseg_max` > 10 grados en el 57 %, > 20 en el 31 % (13 pares por traza; el 43 % de los > 10 en
  los 6 cm finales). K de las parejas: `hseg_max` mediana 7-12 grados en todos los intervalos de ángulo true, y > 10 en el
  ~50 % con y sin elástica, quasi-elástico o Coulomb > 5 en la cadena. Es la cola por segmento (1,7-4,5 % > 10 grados,
  `segang_v100_1k`) multiplicada por ~13 pares. Hace falta lo ya apuntado (codo con posición libre, 3D, limpieza de
  hits) y guardar los ángulos por par con su rango residual para un ajuste con la dispersión múltiple modelada.
- **B con la d01e (10 bloques; pseudo-datos v1_06-v1_09 juntados en `xs_v106to109d01e.root`, 333.170 eventos).**
  `measB_models_10bloques_d01e.log` (690.090 eventos, todo truth): haz pi+ (415.088, 19.018 mu de B) nominal 0,07208 +-
  0,7 %; BERT 10.6 +13,7 %, FTF 10.6 -0,5 % (antes -22 %: con FTF puro solo > 3 GeV desaparece el artefacto), INCL 10.6
  +10,9 %, BERT 11.2 +12,9 %, **FTFP_BERT 11.2 -20,1 %**, FTF 11.2 -20,6 %, INCL 11.2 +11,0 %. Haz K+ (21.759, 3.979):
  todos dentro del 1 % (el -20 % de FTF 10.6 era el artefacto de los pesos 0). `measB_mock_d01e_10bloques.log` (k-fold
  por clave con `kfoldRef = xs_v100to105d01c.root`, 0 eventos sin clave; fondo modo 2): **pi+ 0,0703 +- 9,9 % frente a
  0,0721 (-2,5 %, -0,26 sigma); K+ 0,285 +- 15,0 % frente a 0,288 (-1,0 %)**. Figura `figs/measB_result_d01e.png`
  (modelos "0,5"): Bertini 10.6 y FTFP_BERT 11.2 a +1,4 y -1,9 sigma estadísticas de la medida (9,9 %); entre ellos ~3,4.
- **Verdad de la elástica (1-dic, d01e, 22.746 K que paran, árbol truth):** hadElastic en el 12,1 % de las K, > 5 grados en
  el 4,1 %, > 10 en el 1,4 % (ángulo mediano 2,6 grados, 99 % < 24,5; > 20 solo el 1,7 % de las elásticas); quasi-elástico
  > 5 en el 47,9 %, > 10 en el 47,0 %, > 20 en el 42,9 % (mediana 39 grados); Coulomb simple > 5 en el 3,4 %. Por debajo
  de 400 MeV (el trozo reconstruido) hay 4.944 quasi-elásticos > 5 frente a 650 elásticas > 5. Dispersión múltiple de
  la K (Highland, plano, 3 cm): ~1 grado a 200-300 MeV, 2 a 100, 4 a 50 (cerca de la parada).
- **Decisión del usuario (1-dic): C = dispersión con un K+ en el estado final (elástica + quasi-elástica) por encima de 20
  grados, variantes 10 y 30, sin separar elástica de quasi-elástica en el primer artículo** (separarlas: después). Está
  dominada por el quasi-elástico (lo dice Geant4, no el método); bajar a 10 grados solo añade ~10 % de señal. Fuera del
  primer artículo: la elástica por debajo de ~10 grados (pocas K y bajo la cola de la resolución). Mejorar los hits sigue
  siendo útil para la variante de 10 y para los codos > 20 que Pandora no parte.
- **C.1, `measC_mock` con la d01e (1-dic; MC v1_00-v1_05, PD v1_06-v1_09, k-fold por clave; logs
  `measC_mock_d01e_10bloques_join{0,1,2}.log`).** 910 parejas en MC (54 % correctas), 876 en PD (57 %). Verdad (cadena,
  d01e): 140 / 129 / 110 mb a 10 / 20 / 30 grados (10 = `nhe10 + nqe10`, nuevo). Error con la estadística del MC en c.
  | unión | c(20) | medida 20 (mb) | cierre 20 | cierre 30 | dispersadas en datos (20) |
  | todas (0) | 0,73 | 141,8 +- 11,6 (8 %) | +8,9 % (+1,0 sigma) | +17,8 % (+1,7) | 412 |
  | farn5 <= 1 y farvtx > 10 (1) | 1,81 | 132,3 +- 17,3 (13 %) | +1,6 % (+0,1) | +19,4 % (+1,1) | 154 |
  | (1) y prevangle < 90 (2) | 2,23 | 129,5 +- 18,9 (15 %) | -0,5 % (0,0) | +22,2 % (+1,1) | 122 |
  **Desglose de las K dispersadas > 20 reconstruidas (MC, sin corte, 292):** pareja incorrecta 34 %, unión en un
  quasi-elástico 28 %, unión en el vértice de producción 32 %, codo dentro de la traza 6 % (la mitad falso), Pandora
  partiendo la misma K 0,3 %. Con el corte (2): incorrectas 35 %, quasi-elástico 39 %, vértice 7 %, codo dentro 19 %.
  Lectura: cierra a 1 sigma en todas las variantes, pero lo que contamos es señal solo en un ~30-40 %; c (0,7-3) lleva a
  la vez la resta del fondo, la eficiencia y el cambio de longitud (verdad: toda la cadena, 162 cm por K; reco: el último
  trozo, 86 cm por pareja), todo del MC. El clasificador de uniones quita el vértice pero sube c y el error (8 -> 13-15 %).
  El fondo dominante que queda son las parejas incorrectas (46 % de las parejas, 34 % de las dispersadas). A 30 grados el
  PD sale alto en las tres variantes (+18-22 %, ~1-1,7 sigma): vigilar.
- **Transporte de las K+ (1-dic, `4e65a0e`, `f28fc09`; para la pasada d01f):** `TrueKChain` guarda, en el volumen activo,
  elásticas (`hadElastic`) e inelásticas (pasos K+ -> K+) de la cadena y `n_Ar int sigma dx` de cada una con la tabla
  `pdSystematics/data/kaonArXS.txt` (Geant4 11.2 QGSP_BERT, `tools/g4models/kxsec` de la nota; 10.6 con
  `run_fnal.sh kxsec`, pendiente): `truekc_tr{nel,ninel,iel,iinel,ok}` y `cand_truekc_tr*`. Peso de una escala s:
  `s^n exp(-(s-1) I)` en las macros. K+ en Ar (11.2): inelástica 250 mb a 30 MeV, 273 a 100, 345 a 300, 480 a 1 GeV;
  elástica 30-58 mb (0,09 elásticas por metro en el MC = 43 mb). **Validación** (`kaon_transport_check_minitrees.C`, 60
  minitrees locales, 171 K+): inelásticas observadas/esperadas 96/93,4 (1,03), elásticas 16/19,1 (0,84 +- 0,21); hace
  falta correrlo en FNAL sobre ~1.000 minitrees (comando para el usuario). **Sensibilidad de B** (`measB_transport.C`,
  solo 26 signal muons locales, orientativo): sigma_inel x 1,2 -> B +5 % (pi+) y +18 % (K+); sigma_el x 1,2 -> -1 %. Subir
  la inelástica sube B: una K+ rápida (la del haz a 5,5 GeV) necesita pasos quasi-elásticos para frenarse y pararse.
- **C, pureza de las parejas (1-dic, `measC_mock` con desglose de incorrectas y `fmDedxMin`; logs
  `measC_mock_d01e_wrongpairs.log`, `measC_mock_d01e_scan_*.log`):** de las 423 incorrectas del MC, 284 (67 %) no son mu
  de K (pi+ que paran 206, pi- 39, p 20; 18 % dispersadas) y 126 (30 %) son mu de señal con una madre forzada que no es su
  K (70 de ellas otra K+: ¿la K anterior de la cadena? hace falta la variable true en la d01f; 37 % dispersadas). BDT más
  duro: 0,30 -> 338 correctas, pureza 74 %, incorrectas 22 % de lo contado, error a 20 grados 11 %; 0,40 -> 107, 81 %; dE/dx
  de la madre > 5 apenas cambia. **El vértice de producción (~35 % de lo contado) es el fondo que limita, no las parejas
  incorrectas.**
- **C, pseudo-datos frente a MC (1-dic, `measC_mock_d01e_swap.log`, `measC_mock_d01e_block*.log`):** intercambiando los
  papeles el cierre cambia de signo (-8 % a 20, -15 % a 30): la diferencia va con la muestra, no con el método. Por
  bloque, la fracción de parejas dispersadas > 20 va de 0,21 (v1_05, 23/110) a 0,38; chi2 = 12,7/9 frente a una fracción
  común de 0,339 (p ~ 0,18): fluctuaciones, con v1_05 ~2,9 sigma bajo. El exceso a 30 grados es eso. Con ~900 parejas por
  muestra el MC de la corrección fluctúa tanto como los pseudo-datos.
- **C, resta explícita del fondo de las uniones (1-dic; `measC_mock` con `pairOut` -> `measC_pairs_d01e.root`,
  `measC_junctionfit.C`, log `measC_junctionfit_d01e.log`):** uniones > 20 grados: MC 256 (QE 82, vértice 93, incorrectas
  81), PD 286 (90, 115, 81). Plantillas del MC en farvtx (sin vértice, 0-5, 5-15, 15-40, 40-100, > 100 cm) x farn5 (1, >= 2),
  TFractionFitter sobre el PD. QE ajustados 93 +- 32 (verdad 90; 3 plantillas), 91 +- 30 (vértice e incorrectas juntas),
  89 +- 24 (3 plantillas y prevangle < / >= 90), 115 +- 26 (juntas y ángulo). Vértice e incorrectas tienen casi la misma
  forma (el ajuste no las separa). Con k = sigma_true / sigma(QE reco) del MC = 2,59 (ya solo eficiencia y longitud):
  sigma = 143-186 mb +- 25-37 % frente a 130 (cierre +10 a +43 %, < 1,2 sigma). **Conclusión: con la resta explícita el
  error estadístico es ~30 % (no 8-15 %): el 8-15 % de measC_mock se apoyaba en que el MC resta el fondo dentro de c.** Con el
  número verdadero de QE del PD el cierre sería +11,5 %: diferencia de eficiencia entre muestras (fluctuación de bloque).
  Para mejorarlo: más parejas (thesis pairs, fuera de la beam slice, 7 GeV), mejores variables de la unión (hits alrededor,
  `farbeam`, longitud del trozo anterior) y un clasificador multivariable.
- **BDT con todos los signal muons como señal (1-dic, comentario del usuario: C-not-B no es fondo; `opt_bdt2.C` con
  `sigAll = 1`; pesos `opt_bdt_all{,_h1}` dentro y `opt_bdt_allout{,_h1}` fuera, en local):** dentro de la beam slice, las 10
  variables de siempre: igual que el de noviembre (ROC 0,915 frente a 0,916; error de B 4,22 % a 0,20 frente a 4,25 % a
  0,19; gemelo 0,21). B con él (`measB_mock_d01e_bdtall.log`): pi+ 0,0691 +- 9,3 % frente a 0,0721 (-0,47 sigma), K+ 0,305
  +- 14,1 % frente a 0,288 (+0,40): cierra. **Fuera de la beam slice** (10 variables + axis, clear, slice_min; sin
  cosmiccrit): error de B 7,9 % a 0,26 (gemelo 0,31) frente a 11,6 % con la cadena de cortes.
- **C con todos los pares (1-dic, `measC_mock` con `popMode`; logs `measC_mock_d01e_pop*.log`):** fuera de la beam slice,
  244 parejas correctas en el MC (frente a 76 con la cadena de cortes), 57 % de pureza; las dos poblaciones: 734 correctas
  (frente a 487 solo dentro, +51 %), c(20) = 0,83, medida 137,1 +- 9,2 mb (6,7 %) frente a 130,2 (+0,74 sigma); 10 y 30
  grados: +0,47 y +1,56 sigma. Con BDT de fuera > 0,22: 767 correctas, 6,4 %. Desglose de lo contado a 20 grados (las dos):
  incorrectas 35 %, quasi-elástico 24 %, vértice 32 %. **La resta explícita no mejora** (`measC_junctionfit_d01e_pop2.log`:
  25-50 %): fuera de la beam slice el vértice de producción no está en el vértice del haz y farvtx no separa; de las
  uniones quasi-elásticas, fuera solo añade 18. Hacen falta variables de la unión que no dependan del haz (actividad en
  los hits, longitud y dE/dx del trozo anterior a lo largo de él, ángulo).
- **C, selección de parejas (1-dic; las dos poblaciones con el BDT nuevo; `measC_mock` con `chi2KMax`; logs
  `measC_mock_d01e_psel_*.log`, resumen `measC_psel_summary.log`):** el corte que limpia es el **chi2 de K de la madre
  forzada < 10**: parejas del MC 1.327 -> 753, correctas 734 -> 670 (se queda el 91 %), pureza 55 -> 89 %; incorrectas en lo
  contado a 20 grados 35 -> 13 %; error a 20 grados 6,7 -> 8,1 %, cierre +0,40 sigma (134,6 +- 10,9 frente a 130,2). Con
  chi2_K < 5: pureza 92 %, error 8,9 %. BDT del mu más duro: pureza 66-74 % pero pierde más correctas (644, 524); dE/dx de la
  madre > 5, distancia mu-K < 3 cm o K > 10 cm: casi nada. **Después de limpiar las parejas, el fondo dominante es el
  vértice de producción: 44 % de lo contado** (quasi-elástico 32 %, codos dentro 9 %, misma K partida 3 %).

- **Variables de la unión sin haz, para la d01f (1-dic):** en `ForcedMotherExtras` (solo madre forzada más cercana, rango 150-400):
  `cand_fmc_jnhits5/10/20`, `jncharge5/10/20`, `jnem10` (hits del plano 2 alrededor del extremo lejano sin los de la K,
  el trozo anterior ni el mu), `fardedx` (dE/dx de la K en el extremo lejano), `prevtrmean`, `prevcnnem`, `previstrack`,
  `prevfarfaces` (trozo anterior), `farnhip5` (protones en la unión), `farnshw10`, `faronbody` (la K sale del cuerpo de
  otra traza). 60 minitrees locales: selección y variables viejas idénticas a la d01e; 326 s (d01e ~308 s). Rellenas en
  el 63 % (hits) / 30 % (media truncada del trozo anterior) de las madres a < 5 cm. Separación: con la d01f (localmente
  solo 1 unión QE).
- **Nota técnica, revisión del usuario (1-dic, tarde; technote `57c4666`, `791c815`):** capítulo 5 reestructurado
  (definición con la fórmula completa y qué es señal; calidad del haz y muestra; haz; ajuste con su función explícita;
  correcciones r y c; mock; sistemáticos; resultado) y lo histórico al apéndice A; cierre y pulls definidos. Momento de
  todos los candidatos antes de seleccionar (`technote_prange_nosel.C`, d01e): señal B 1,9 % de la ventana dentro de la
  beam slice y 0,26 % fuera. BDT y showers (`technote_bdt_showers.C`): de los signal muons de B que son shower (19 %),
  el BDT deja el 14 % (trazas 32 %); en la ventana pasan del 10 % al 6 % de la señal. Pendientes de decisión: pileup
  (fondo o señal) y adoptar el BDT con todos los signal muons.

- **1-dic, factorización de B (revisión de la nota, comentarios V2 del usuario):** `measB_mock.C` separa r = p/eps. Señal de B = origen 0-3, K en el volumen activo y partícula del haz con final true a z > 0. Con calidad, BDT, 150-400 (MC entero, d01e, `measB_mock_d01e_factor.log`): e/mu/pi 650 mu de K = 613 señal + 20 cascada antes del TPC + 17 pileup (p = 0,943; eps = 613/4199 = 0,146); K 136 = 130 + 5 + 1 (p = 0,956, eps = 0,145); p del haz: 20 mu de K. c pasa a ser solo el sesgo de la calidad: 0,983 (pi+), 1,027 (K+) (antes 0,946 y 0,986, que mezclaban lo de antes del TPC). Resultado idéntico (0,07030, cierre -0,26 sigma).

## 2-dic: verificaciones de 7 GeV (d01f, workflow 23620) y B a 6 y 7 GeV

- Ficheros en local: `xs_7GeV_0_d01f.root` (136.430 eventos) y `xs_7GeV_1_d01f.root` (136.410); d01f a 6 GeV juntada en
  `xs_v100to105d01f.root` y `xs_v106to109d01f.root` (sin ficheros saltados por el pool). Macro `test/phase2/check7GeV.C`
  (logs `check7GeV_{0,1}_d01f.log`, referencia `xs_v106to109d01f.root`).
- `beam_nominal_mom` = 7 en todos. `beam_mom` en fracción del nominal (ya visto el 1-dic; no se usa).
- **Haz true distinto de 6 GeV** (la definición de 7 GeV no es `gen_datadriven`): p de pi+ 7,007 rms 0,58 (6 GeV: 0,37);
  posición x -4,4 (-5,8) cm, dirección x -0,201 (-0,184) con el doble de dispersión; composición pi 69,8 %, e 11,0 %,
  K 4,3 %, p 9,3 % (6 GeV: 66,3 / 14,5 / 3,6 / 9,6).
- **Beam slice: pi+ 52,0 % frente a 63,5 %**, igual en todos los intervalos de z final true (unos -11 puntos); la calidad
  SCE dentro de la slice es la misma (59,6 % frente a 59,7 %). Sin explicar (¿generador del haz, versión de la reco?).
- mu de B true por pi+ que llega al TPC: 0,0495 (6 GeV 0,0458); por K+ 0,161 (0,184).
- Selección (clase e/mu/pi): eficiencia BDT/preselección 0,34-0,36 (6 GeV 0,36), eficiencia total 0,13 (0,15), pureza
  0,19 (0,20); variables del BDT con las mismas medias y formas. El BDT de 6 GeV vale a 7 GeV.
- Modelos (`measB_models_7GeV_d01f.log`): pi+ nominal 0,0785 +- 1,1 %; BERT 10.6 +17,0 %, FTFP_BERT 11.2 -21,0 %, FTF 10.6
  +0,1 % (el nominal ya es FTF puro a 7 GeV: comprobación de los pesos); K+ todos < 2 %. 6 GeV d01f: +13,7 / -19,9 %.
- **B (`measB_mock`, nominal: k-fold, fondo modelo 2; logs `measB_mock_d01f_{6,7}GeV_picut{0,1}.log`, resultados en
  `measB_results_d01f_6v7.txt`).** 7 GeV: MC = `xs_7GeV_0`, PD = `xs_7GeV_1` (el BDT no vio ningún evento: la paridad vale).
  - Cantidad publicada pi+: 7 GeV 0,0802 +- 14,9 % frente a verdad 0,0792 (+0,08 sigma); 6 GeV d01f 0,0693 +- 9,8 % frente a
    0,0721 (-0,40 sigma). c = 0,965 (6 GeV 0,982); pileup en la pureza 4,4 % (2,5 %).
  - Nivel reconstruido (piCut = 1): 7 GeV PD/MC = 1,035 +- 0,162, modelos BERT +19,1 %, FTFP_BERT 11.2 -26,6 %; 6 GeV d01f
    PD/MC = 0,985 +- 0,093, +13,2 / -24,9 %.
  - Haz K+ a 7 GeV: 0,303 +- 25 % frente a 0,245 (+0,75 sigma), con 35 mu de K en el MC (estadística pobre).
- **Figura de B con 6 y 7 GeV:** `figs/measB_result_d01f_6v7.png` (`measB_result.C` con `models = "0,5"`, fichero
  `measB_results_d01f_6v7_picut0.txt`: solo las líneas de piCut = 0; las de piCut = 1 no valen para la cantidad corregida).
- **Bajada de la beam slice a 7 GeV, entendida (2-dic):** (1) la slice depende del momento true del pi+, igual en las dos
  muestras (~-5 puntos por 0,5 GeV/c; con ncand < 50 y a igual momento coinciden a ~1 punto: 6,00-6,25 63,0/64,1 %,
  6,25-6,50 60,8/59,6 %, 6,50-6,75 57,7/57,5 %); (2) a igual momento el MC de 7 GeV tiene más actividad del haz
  (ncand >= 50 18-20 % frente a 11-14 %; candidatos de origen haz 21,0 frente a 18,6 por evento a 6,25-6,75; cósmicos
  iguales, 14,7/15,0), y sin slice hay casi el doble de candidatos del haz (25-28 frente a 14-15). Reparto: ~6-7 puntos
  del momento, ~4-5 de la actividad. Para datos de 7 GeV: repesar el MC al espectro de momento de los datos y comparar
  la actividad del haz (ncand, fracción con slice). Sin separar todavía pileup del haz de secundarias de la interacción.
- **Transporte de las K+ con toda la d01f (2-dic, `measB_transport.C`, logs `measB_transport_{6,7}GeV_d01f.log`):**
  sigma_inel x 1,2 -> B pi+ -1,2 % (6 y 7 GeV), K+ -1,3 % (6) / -0,2 % (7); x 0,8 -> +1,4 % / +0,8 %; sigma_el x 0,5-2 ->
  pi+ <= 0,2 %, K+ <= 2 %. **Sistemático del transporte en B ~1 %** (frente a 9-15 % de estadística). La estimación del
  1-dic (+5 % pi+, +18 % K+ con 26 mu locales) era una fluctuación. Consecuencia: el haz de K+ no constriñe el transporte
  (igual de insensible); vale como control de la cadena (K+ delantera a ~5,5 GeV, que los pesos de producción no varían).
  Limitación del peso: escala solo las secciones eficaces totales (no la cinemática del quasi-elástico ni el reparto
  K+ que sobrevive / se destruye).
- **K+ por protón (verdad, K+ parados en el volumen activo por p que llega al TPC):** 6 GeV 0,0149 +- 4 %, 7 GeV 0,0171 +- 6 %
  (+15 %, ~1,8 sigma). Con slice y calidad: 28.638 p a 6 GeV (262 mu de B), 9.520 a 7 GeV; seleccionados en el MC 21 y 8.
- **Sistemáticos de B a nivel reconstruido (2-dic, `measB_syst.C` reescrito con la configuración nominal: k-fold, PD de
  otro fichero, piCut = 1, fondo modo 2, PD/MC; logs `measB_syst_{6,7}GeV_d01f.log`).** El nominal reproduce measB_mock
  (6 GeV N_K 595,1, PD/MC 0,985; 7 GeV 229,9, 1,035). Cambios de PD/MC (pi, 6 / 7 GeV): fondo plantilla x N +1,5 / -0,3 %,
  alisada -4,2 / -10 %, exp(pol2) -6,3 / -12,9 %, exp(pol3) -14,5 / -16,7 %; rango 160-400 -5,4 / -0,7 %, 170-380 -6,7 /
  +0,1 %; bins <= 1 %; Kpipi <= 1,6 %; escala del mu +-1 % -2,4 y -1,7 / -8,2 y -3,7 %; resolución +2 MeV/c +0,6 / +2,1 %;
  BDT 0,15 / 0,23 (menos el cambio de la verdad) +2,0 y -4,0 / +1,3 y -17,1 %. Haz K: todo dominado por la estadística.
  Ojo: el chi2 del nominal es malo (113/46 a 6 GeV) y las alisadas ajustan mejor (59/47), pero el 28-nov las alisadas y
  exp(pol2) salieron sesgadas en los pulls de 10 trozos y el modo 2 no: las diferencias entre funciones de fondo no son
  un sistemático tal cual. Pendiente: criterio (sesgo en trozos / Barlow) en vez de variaciones elegidas a mano.
- **Escala del momento de rango libre en el ajuste (2-dic, `measB_mock.C` último argumento `freeScale = 1`; BDT nuevo
  `opt_bdt_all` 0,20/0,21, piCut = 1; logs `measB_mock_bdtall_{6,7}GeV_{fix,free,free_shift101}.log`).** Formas del mu de K y
  del pi de K->pi pi0 en p/s (interpolación lineal, jacobiano 1/s); prueba con `MEASB_PDSHIFT` (momento de los PD x factor).
  6 GeV: s = 1,0016 +- 0,0027; con los PD x 1,01, s = 1,0139 +- 0,0028 (recupera el 1 %: +1,22 +- 0,39 %); error de N_K
  52,0 -> 52,9 (+2 %); N_K 578,6 / 582,3 / 602,5 (verdad 608-609). 7 GeV: s = 0,9930 +- 0,0030 (misma simulación: -2,3 sigma,
  el error no lleva la estadística de la plantilla del mu de K, 222 mu); con x 1,01, 1,0067 (+1,37 +- 0,42 %). Pulls (10
  trozos) igual que con s fija (6 GeV -0,01/1,12 fija, 7 GeV +0,07/1,12 libre). Coste en el error ~2 %: **el +-1 % de escala
  deja de ser un sistemático a mano; la escala la mide el pico en los datos.** Con el BDT nuevo, 6 GeV PD/MC = 0,954 +- 0,094
  (s fija), 7 GeV 1,017 +- 0,148.
- **`measB_data.C` (2-dic): la medida B en datos con un comando.** Incluye measB_mock.C (mismo ajuste y plantillas). MC:
  k-fold por clave, especie true; datos: sin truth, especie por la instrumentación (`beam_species`: 0 e/mu/pi, 1 K, 2 p,
  3 ambigua, -1 sin información; comprobado en `BeamSpecies`), BDT por paridad; escala libre y fondo modo 2 por defecto;
  **a ciegas por defecto** (sin N_K, Y_reco ni cociente; sí s, chi2, recuentos del haz, bandas laterales 150-190 y
  260-400 frente al MC escalado, Y_reco del MC y de cada modelo). Pruebas: con pseudo-datos y especie true
  (`speciesTrue = 1`, sin ciegas) reproduce measB_mock (N_K 582,3, s 1,0016; bandas 1,000 y 1,011); con los 4 minitrees
  de datos de la prueba del 18-20 nov (run 5770, 98 eventos, `../data/xs_data_test.root`) corre de principio a fin con
  la instrumentación (e/mu/pi 80, K 7, p 11). Logs `measB_data_test_{pd6,data}.log`.
- **`dataMC_controls.C` (2-dic): controles datos/MC del primer día.** (1) Haz: grupos (datos por la instrumentación, MC
  por la verdad), beam slice y calidad por grupo, momento de la instrumentación (corrige el MC de 7 GeV en fracción del
  nominal), slice frente al momento, candidatos por evento. (2) **Mu cósmicos que paran como muestra de control:**
  candidatos con `cand_pop = 1`, `cand_clearcosmic = 1`, preselección y `cand_savemode = 2` (94 % mu cósmicos en el MC,
  ~3,1 por evento): las 10 entradas del BDT, p de rango, chi2 y salida del BDT. (3) Candidatos de la beam slice en las
  bandas laterales (150-190, 260-400). Medias y figura normalizada de cada variable (3 páginas). Pruebas: MC frente a
  pseudo-datos (6 GeV) coincide al 0,1-0,5 % en todo (`dataMC_controls_test_mcmc.log`); 6 frente a 7 GeV
  (`_6v7.log`): candidatos por evento 31,4 / 34,8, slice frente al momento como el 2-dic, cósmicos +5 % (0,3 % en
  as_mean5). Con los 98 eventos de datos de la prueba del 18-20 nov corre, pero salen candidatos por evento 13 frente a
  31, cósmicos que paran 0,7 frente a 3,1 y cargas de alrededor muy bajas: esos minitrees son anteriores a
  MuCandidateShowers, a los hits de la traza forzada y a las jerarquías completas de los candidatos (highlandAnalysis
  `249b8cd`, `d3e4678`, `aef13c4`...), así que no son comparables. **Primer control con la producción de datos.**
- **C con la d01f (2-dic).** Referencia (BDT nuevo, las dos poblaciones, chi2 K de la madre < 10; logs
  `measC_mock_d01f_{6,7}GeV_base.log`): 6 GeV MC 776 parejas (692 correctas, 89 %), 20 grados 136,9 +- 11,0 mb frente a 130,3
  (+0,6 sigma), 10 y 30: +0,46 y +1,25 sigma; lo contado a 20 grados: vértice de producción 43,5 %, QE 31,8 %, incorrectas
  12,7 %, señal 34,7 %. 7 GeV (mitades): 302 parejas MC (90 %), 20 grados 148,8 +- 20,9 frente a 135,3 (+0,65), señal 41 %.
  **Clasificador de la unión con las variables nuevas** (`measC_join.C` con AUC por variable y `outTree`;
  `measC_joinbdt.C`, BDT en dos mitades; 944 uniones > 20 grados de 6 + 7 GeV, QE 44 %; logs `measC_join_d01f_all.log`,
  `measC_joinbdt_d01f_{nobeam,beam}.log`): mejores variables solas AUC 0,33-0,40 (en el sentido que separa, 0,60-0,67):
  farn10, farn5, prevangle, jnhits5, jncharge5, prevcnnem, farnshw10 (el QE tiene menos actividad y menor ángulo); farvtx
  0,65 (solo dentro). BDT combinado (validación cruzada): AUC 0,665 sin haz / 0,672 con haz; dentro 0,71, fuera 0,55-0,56.
  Eff QE 55 % con pureza 61 % (de 44 %). **La unión QE / vértice de producción apenas se separa con la topología.**
- **C, forma del vértice donde nace la K que para (truth, 2-dic; `skim_kvertex.C` sobre `truth_skim_v100d01.root`, log
  `skim_kvertex_v100d01.log`; todas las K de signal muons, 4.699):** QE (madre K+) 50,4 %, producción 49,6 %.
  - **QE:** K+ entrante de 0,91 GeV/c (mediana; 16-84 %: 0,43-2,30), K saliente de 94 MeV; ángulo mediana 54 grados (87 % > 20).
    **Muy limpio:** nada visible además de la K 40 %, un p 20 %, pp 4 %; 0-1 visibles 67 %; >= 5 visibles 8 %.
  - **Producción:** proyectil pi+ 67 % (4,5 GeV/c mediana: casi siempre el pi del haz), **K0L 26 %**, pi- 4 %, p 2 %; K de
    147 MeV; ángulo mediana 39 grados (79 % > 20). **Mucha actividad:** >= 5 visibles 38 %, 0-1 visibles 28 %; hiperones
    (Lam, Sig: producción asociada pi+ n -> K+ Lam). Nada visible 12,7 % (probablemente K0L -> K+ por intercambio de carga:
    entrante invisible; por mirar).
  - Diferencias que se pueden usar en reco: multiplicidad de la actividad en el vértice; el QE tiene una traza entrante de K+
    (cargada, ~0,9 GeV/c, que acaba en el vértice), la producción un pi+ de alto momento (vértice del haz) o nada (K0L).
    (Lam y Sig cuentan aquí como visibles con el umbral genérico; el Lam es neutro y se ve por su desintegración.)
- **C, pureza con cortes ingenuos (2-dic, enfoque del usuario: primero truth y cortes simples).**
  **Techo en truth** (`skim_kvertex.C`, v1_00, vértice visto perfectamente; de partida 50 % QE): ángulo > 20 -> 87 % eff /
  53 % pureza; + <= 1 visible -> 59 / 70 %; + entrante cargado (no K0L/n) y fuera del vértice del haz -> 84 / 70 %; **las
  dos -> 59 % / 88 %**. Producción en el vértice del haz: solo 27 % (el resto, secundarias y K0L).
  **Reco** (944 uniones > 20 grados de parejas correctas, 6 + 7 GeV; `measC_joincuts_d01f.log`): dentro de la beam slice
  (de 47 %): farn5 <= 1 54 / 68 %; farn5 <= 2 y sin showers a 10 cm y no vértice del haz **58 / 75 %**; farn10 <= 1, sin
  showers, no vértice **43 / 80 %**. **Fuera de la beam slice no funciona** (de 38 % a 43 % como mucho): `farNShw10` y
  `farn5` cuentan los objetos guardados solo como resumen (Type desconocido, sin hits) como showers / vecinos
  (`muCandidateUtils.hxx:482`, `Type != kTrack`); fuera, la mayoría de vecinos son resúmenes. Arreglo: contar solo
  objetos completos (kShower / kTrack con hits) o usar los hits de alrededor (los no asociados también); nueva pasada.
  Pendiente: criterio reco de "traza cargada entrante que acaba en el vértice" (la otra mitad del techo).
- **Variables nuevas de la unión para la pasada d01g (2-dic; `muCandidateUtils.hxx` en `ForcedMotherExtras`, ramas
  `cand_fmc_farn5c/farn10c/farnshw10c/farntrk5c/inlength/intrmean/inangle/infaces`):** multiplicidad contando solo objetos
  completos (con hits, trayectoria o hits de calorimetría; los de resumen inflaban la cuenta fuera de la beam slice) y
  showers solo de Type kShower; traza entrante = traza completa más larga con un extremo a < 5 cm de la unión (longitud,
  media truncada de dE/dx con `TruncMean`, ángulo con la K, distancia de su otro extremo a las caras). Regresión en local
  (51 minitrees, 510 eventos comunes con `xs_local61d01e.root`): variables viejas idénticas en los 8.347 candidatos;
  farn5c < farn5 en el 19 % de los 1.918 con extremo lejano; traza entrante en 219 (84,7 cm, 1,97 MeV/cm, 83 grados de
  media). `measC_join.C` las lee (filas con AUC y árbol). Falta la pasada d01g en FNAL (con 3 GeV, decisión del usuario).
- **C, parejas esperadas en datos (2-dic; el usuario: en su tesis datos y MC dieron un número de parejas parecido):** con
  el rendimiento del MC (6 GeV 2,17 por 1.000 eventos, 7 GeV 2,15) y los disparos de la tabla 3.2 de la tesis (6 GeV 690 k,
  7 GeV 499 k, 3 GeV 520 k): 6 GeV ~1.500, 7 GeV ~1.070, 3 GeV ~500 (supone 0,45 x el rendimiento de 6 GeV, hasta tener el
  MC), **total ~3.000 (~2.700 correctas)**; con 438 k disparos útiles a 6 GeV (pendiente), ~2.300. Prospectos (escalados de la
  composición de 6 GeV): estadística ~4 % sin cortes, ~8 % con los de la unión; la precisión la marca el control del fondo
  del vértice de producción (sin control en datos ~37 % con +-20 % en su tasa; con cortes y control en datos ~10-15 %):
  integrada a > 20 grados ~12-18 % total, 2-3 intervalos de energía de la K a ~20-30 %.
- **3 GeV (23698) acabado (2-dic):** el usuario lo recoge y hace el summarize; después, la pasada d01g (6, 7 y 3 GeV).
- **B, comprobación sin plantilla de fondo (2-dic, pregunta del usuario: ¿se sostiene ajustar formas del MC?;
  `measB_mock.C`, `SidebandCount`, se imprime tras el ajuste nominal; logs `measB_sideband_{6,7}GeV.log`).** Fondo =
  exp(pol3) ajustada solo en 150-200 y 250-400 MeV/c; N_K = exceso en la ventana 200-250 / fracción de mu de K en ella (forma
  del MC); la cola de los picos en las bandas se descuenta con sus formas (K->pipi con el N del ajuste nominal) e itera; error
  Poisson + extrapolación con la covarianza del ajuste. MC contra sí mismo: +2,5 % (pi 6 GeV), +2,3 % (pi 7 GeV), +8,8 %
  (K 6), +33 % (K 7, 34 mu): sin sesgo apreciable. Pseudo-datos (plantilla / bandas / verdad): pi 6 GeV 582+-53 / 484+-62 /
  608; K 6 GeV 140+-15 / 127+-18 / 127; pi 7 GeV 223+-27 / 192+-38 / 185; K 7 GeV 46+-8 / 34+-13 / 38. Error 15-40 % mayor
  sin plantilla. Las dos encierran la verdad (plantilla de media +11 %, bandas -7 %); la diferencia (10-35 %) tiene su
  propia fluctuación (mismos datos): falta medir su dispersión esperada en subconjuntos antes de llamarla sistemático.
- **Dispersión de la diferencia plantilla - bandas (2-dic; 300 réplicas Poisson bin a bin del espectro de los PD, los dos
  métodos en cada una; `measB_sideband_{6,7}GeV.log`):** fluctuación estadística de la diferencia relativa: pi 6 GeV
  11,3 %, K 6 GeV 23 %, pi 7 GeV 14 %, K 7 GeV 51 %. Diferencias observadas +18,5 / +9,4 / +14,8 / +30 %: 1,6 / 0,4 / 1,0 /
  0,6 sigma de cero (pi 6 GeV 1,9 sigma frente a la diferencia en el MC contra sí mismo, -2,5 %). **Los dos métodos son
  compatibles dentro de su fluctuación estadística.** En datos: la parte de la diferencia que supere esa fluctuación será
  el sistemático de la forma del fondo (con el MC entero como plantilla a 7 GeV la fluctuación bajará).

## 3-dic: 3 GeV v1_00 con la d01g (workflow 23698)

- Ficheros en local: `xs_3GeV_v100_0_d01g.root` y `_1` (51.750 eventos cada uno). Logs `check3GeV_{0,1}_d01g.log`,
  `measB_models_3GeV_d01g.log`, `measB_mock_d01g_3GeV_picut{0,1}.log` (BDT nominal `opt_bdt_all` 0,20 / `_h1` 0,21, MC = `_0`,
  PD = `_1`, fondo modo 2, sin k-fold); resultados en `measB_results_d01g_3GeV.txt` (dos líneas por piCut; vale la de piCut 0).
- `beam_nominal_mom` = 3 en todos. Haz: pi+ 62,0 %, p 17,0 %, e 11,1 %, mu 7,7 %, K+ 1,5 % (6 GeV: K 3,6 %). **Beam slice
  pi+ 90,7 %** (6 GeV 63,5 %, 7 GeV 52 %: sigue la tendencia con el momento y la actividad del haz); calidad 58,6 % (37,9 %).
- mu de B true por pi+ que llega al TPC 0,0242 (6 GeV 0,0458); por K+ 0,252 (0,184). Selección e/mu/pi: eff BDT/presel 0,378
  (0,362), eff total 0,193, pureza 0,160 (0,203). Medias de las variables del BDT como a 6 GeV: el BDT vale a 3 GeV.
- **Modelos (cascada, verdad, pi+):** BERT 10.6 -2,4 %, FTFP_BERT 11.2 +0,3 %, INCL 10.6 +3,4 % (stat 2,7 %). **Los modelos
  coinciden a 3 GeV: punto de control confirmado** (6 GeV +13,7 / -20 %). K+: todos < 0,1 %.
- **B (piCut 0):** pi+ 0,0309 +- 30,5 % frente a verdad 0,0338 (-0,31 sigma); c = 1,033, p = 1 (sin pileup ni cascada antes
  del TPC en los seleccionados); pulls en 10 trozos media -0,21 anchura 0,94. Nivel reconstruido (piCut 1, clase pi): PD/MC
  0,765 +- 0,255. Haz K+: 0,50 +- 35 % frente a 0,367 (+0,76 sigma; 17 mu de K en el MC, pulls anchura 3: sin estadística).
  Con v1_00 sola la estadística de 3 GeV es ~30 %: hacen falta v1_01 (23719) y v1_02 (prestage en marcha).
- **3 GeV con v1_00 + v1_01 (3-dic, tarde; `xs_3GeV_v100v101_{0,1}_d01g.root` = hadd de las mitades, 102.680 eventos cada
  una; logs `measB_models_3GeV_v100v101_d01g.log`, `check3GeV_v100v101_{0,1}_d01g.log`,
  `measB_mock_d01g_3GeV_v100v101_picut{0,1}.log`, `measB_results_d01g_3GeV_v100v101.txt`).** v1_01 en FNAL: un minitree
  roto por mitad (sin árbol config), saltado. (1) **Modelos (pi+, 2,0 % stat):** BERT 10.6 -2,3 %, FTFP_BERT 11.2 +0,1 %,
  INCL 10.6 +4,6 % (INCL 11.2 +8,4 %, no se usa); K+ todos < 0,1 %: **punto de control confirmado**. (2) Haz y BDT igual
  que con v1_00 (slice pi 90,6 %, medias del BDT iguales); preselección/true e/mu/pi 0,54 (881/1630; 6 GeV 0,42),
  BDT/presel 0,38. (3) **B (piCut 0):** pi+ 0,0433 +- 18,8 % frente a 0,0348 (+24 %, +1,0 sigma; pulls media +0,34,
  anchura 1,18); nivel reco PD/MC 0,99 +- 0,19; c = 1,044, p = 0,975 (cascada antes del TPC 2,5 %, sin pileup); chi2/ndf
  de la plantilla 141/46 (malo, como a 6 GeV); sin plantilla -19 % (-0,8 sigma). K+: 0,332 +- 28 % frente a 0,369
  (-0,4 sigma; pulls rotos con piCut 0 por falta de estadística, bien con piCut 1). Ventana 205-240: pi pureza 0,47
  (126 mu de K por mitad), K 0,87-0,93.
- **Estadística esperada en datos a 3 GeV (3-dic, `measB_mock_d01g_3GeV_picut0_win.log`; `measB_mock` imprime ahora las
  cuentas de la ventana 205-240):** por mitad de v1_00 (51.750 disparos de MC), e/mu/pi: ventana 141 (MC) / 145 (PD), mu de K
  73 / 61, pureza 0,52 / 0,42; en 150-400 mu de K 88 / 92 (pureza 0,17). Haz K: ventana 17 / 23, mu de K 15 / 21 (pureza
  0,88-0,91). Escala a datos con la tabla 3.2 de la tesis por grupo: e/mu/pi 397,3 k (284,1 pi-like + 113,2 e) frente a
  41.800 en la mitad (x 9,5); K 15,6 k frente a 767 (x 20). **Datos: e/mu/pi ~600-700 mu de K en la ventana con pureza
  ~0,45-0,50 (~830-870 en 150-400), error del ajuste ~9-10 %; haz K ~300-430 en la ventana, pureza ~0,9, error ~6 %.**
  Cota superior: si a 3 GeV solo vale la misma fracción de disparos que se supuso a 6 GeV (438 k de ~690 k = 0,64), x 0,64 en
  las cuentas y x 1,25 en los errores (~12 % y ~8 %). Los datos tienen el doble de K en el haz que el MC (3,0 % frente a 1,5 %).
- **C, tabla de pureza de la unión con la d01g (3-dic; `measC_joincuts.C` nueva, lee el árbol de `measC_join.C`; logs
  `measC_join_d01g_all.log`, `measC_joincuts_d01g.log`; 6 GeV sin v101, 7 GeV y 3 GeV v1_00):** 1.006 uniones > 20 grados,
  QE 42,7 % (dentro 45,2 %, fuera 37,2 %). La macro reproduce la tabla de la d01f.
  - **Dentro:** los cortes de siempre igual que con la d01f: farn5 <= 2, farnshw10 == 0, no vértice del haz 55 / 74 %;
    farn10 <= 1 + lo mismo 41 / 79 %. Las versiones "c" (solo objetos completos) separan algo **peor** dentro (p. ej.
    farn10c <= 1 46 / 72,5 % frente a farn10 <= 1 45 / 76 %): los objetos de resumen cerca de la unión llevaban información.
  - **Fuera:** con las "c" la eficiencia vuelve (farn5c <= 1 87 %, antes 10-55 %), pero **la pureza no pasa de ~44 %** (de
    37 %): fuera la topología de la unión no separa; lo de ayer no era solo culpa de los resúmenes.
  - **Traza entrante: no sirve tal como está definida.** Dentro el 99,4 % la tiene: es el propio trozo anterior (la traza
    más larga con un extremo a < 5 cm de la unión). `inangle` (AUC 0,35) repite `prevangle` (0,38); `intrmean` QE 1,83 frente
    a vértice 1,81 MeV/cm (una K de ~0,9 GeV/c está cerca del mínimo de ionización: no se distingue de un pi por dE/dx).
    Para el techo de truth (entrante cargado y no vértice del haz, 84 / 70 %) haría falta otra cosa: que la entrante no sea
    el trozo anterior y que su otro extremo no venga del vértice del haz, o el ángulo entre entrante y K.
- **C, ¿sirve identificar la partícula que llega a la unión? (3-dic, cerrado: NO).** Primero truth (`skim_kincoming.C`,
  log `skim_kincoming_v100d01.log`; vértice en el AV y ángulo > 20: 3.758 K, QE 53 %), después reco con las salidas que ya
  había (`measC_join.C` guarda ahora en el árbol `prevtruepdg`, `prevismother`, `prevchi2k`, `prevdedx`).
  - **Truth:** el proyectil del QE es una K+ de 0,90 GeV/c (16-84 %: 0,42-2,2) que empieza dentro del AV en el 90 % de los
    casos; la producción fuera del vértice del haz viene de pi+ (52 %, 4,2 GeV/c) o K0L (39 %). Techos con información perfecta
    del proyectil: no vértice del haz + proyectil cargado 96 / 71 %; + empieza dentro del AV 82 / 79 %; **+ beta*gamma < 1,2
    (K lenta, dE/dx por encima del MIP) 28 / 100 %**: es lo único que separa de verdad (ningún proyectil de producción es lento).
    **Pero la K que entra solo está reconstruida en el 46 %** (50 % de las que recorren > 5 cm en el AV); 16 % en la slice.
  - **Reco:** el trozo pegado es la K que entra en 165 de 430 QE (38 %); el resto, p (110), pi (81), g/e, otros del vértice.
    En la producción: pi+ 197, p 179, pi- 84, g/e 84. **dE/dx del trozo en la unión:** cuando es la K que entra, mediana 2,8,
    > 3 MeV/cm en el 41 % (como el 31 % de K lentas en truth), pero los trozos de la producción tienen igual o más (pi+
    mediana 3,3 y percentil 84 en 10 MeV/cm, p 3,8): la carga del vértice contamina la media de los últimos cm. prevdedx > 3:
    eff 40 %, pureza 42 % (de 43 %): no separa.
  - **Conclusión:** la diferencia de truth (K lenta) afecta como mucho a ~0,31 x 0,38 ~ 12 % de los QE y en reco se pierde
    por la actividad del vértice. No se persigue más; las variables `in*` de la d01g no se usan. La selección de C se queda
    con la multiplicidad y el vértice del haz dentro de la beam slice (55 / 74 %; 41 / 79 % más estricta).

## Plan de datos/MC a 6 GeV (3-dic, usuario: entender el acuerdo poco a poco)

1. Producción (ficheros, eventos por run, marcados). 2. Haz (especie por la BI, momento, slice y calidad por especie,
disparos útiles). 3. Traza del haz (inicio frente a la BI, longitud, final, dE/dx, clase pi). 4. Actividad (objetos en y
fuera de la slice, cósmicos, trazas por la cara frontal). 5. **Selección corte a corte (usuario: "plots de la selección
por corte normal")**: para cada corte de la cadena de `secondaryKaonProductionXSSelection` (rama 0: población, caras
> 35 cm, vértice > 15 cm, chi2_mu < 6, dE/dx en la parada > 3, huecos, hits de Michel (CNN) >= 2; rama 1: además
IsClearCosmic, eje < 80 cm, chi2_p > 80), una única gráfica por corte (usuario): la variable tras los cortes anteriores, MC apilado
por categoría (señal abajo) normalizado a los datos, y los datos encima; también la preselección y las entradas del BDT, y cósmicos que paran y bandas laterales.
Sin abrir la ventana de 205-240 MeV/c (p de rango a ciegas). 6. Pico de B, al final. En todo: estabilidad por run.

## Instrumentación del haz en el análisis (3-dic)

- `beam_species` (datos) = `BeamSpecies(beam->PDGs)`; `PDGs` = `ProtoDUNEBeamlineUtils::GetPID(beamEvent, NominalBeamMom)` de
  protoduneana (en el módulo, `CreateHighlandMiniTree_module.cc:1079`; `GetPIDCandidates_CERNCalib`). En el MC la BI no se
  emula: `PDGs` = PDG true. Lógica (CKov0 = alta presión, CKov1 = baja presión):
  - **6 y 7 GeV:** (baja 1, alta 1) e/mu/pi; (baja 0, alta 1) K; (0, 0) p. Sin TOF. Un pi con la de baja presión
    ineficiente cae en K: la pureza de la etiqueta K hay que estimarla en datos (el MC no la emula).
  - **3 GeV: (baja 1, alta 1) e; (0, 1) mu/pi; (0, 0) p Y K a la vez -> `beam_species` = 3 (ambigua).** Sin TOF: K y p
    no se separan. **Para el haz de K a 3 GeV hay que separar con el TOF** (`beam->TOF`, guardado en el minitree):
    ~3 ns entre p y K a 3 GeV/c en ~28,6 m (comprobar la distancia y la resolución con los datos). Las proyecciones de
    3 GeV con 15.600 triggers de K (tabla de la tesis) suponen esa separación.
  - Si algún Cherenkov tiene estado -1: sin especie (-1).
- **Modo de trigger (hadrónico / todo), de la hoja del usuario (copia del 3-dic):** solo dos comentarios, en los runs
  de 1 GeV: 5809 "All particle from now on, including electrons" y 5842 "Triggering only on hadrons from now on". Los de
  6 (5758-5776) y 3 GeV (5777-5797) son anteriores a 5809 y los de 7 GeV 5141-5204 también; 5815 (7 GeV) cae entre 5809 y
  5842 (todas las partículas). La hoja no dice el modo de antes de 5809. Las columnas por especie de la hoja son el total
  por fracciones fijas (6 GeV: pi 56,2 %, e 28,1 %, p 10 %, K 4 % en todos los runs): no miden nada por run. En datos se ve run a run
  (fracción de e en el grupo e/mu/pi, `bi_trigger`). B se normaliza por partícula contada en datos, así que no sesga Y
  por especie, pero cambia la composición del grupo e/mu/pi (f_pi): usar piCut (clase pi reconstruida) o f_pi por modo.

## Para la siguiente pasada del análisis (lista abierta, 3-dic)

**Estado 4-dic:** hechos (en `secondaryKaonProductionXS`, compilado y probado en local) (a) carga calibrada:
`cand_qcal_{stop,start}` (factor local, `muCandUtils::EndCalFactor`; la carga corregida = `cand_ar_charge*`/`cand_as_charge*`
x factor); (b) `beam_dir_sce` y `beam_dir_bi` (direcciones por componente para el corte de ángulo normalizado); (c) la
instrumentación del haz que ya traen los minitrees d01: `beam_trigger`, `beam_tof`, `beam_ckov_{status,time,pressure}[2]`,
`beam_tracktime`, `beam_nfibers[3]`, `beam_nmomenta` (en el 5770 TOF en 92/98 y Cherenkov en todos; 5758-5760 sin
Cherenkov ni TOF, conocido). Falta: el bucle infinito de highland; revisar otras `seltrk_*` sin SCE (no bloquea).

- **Todo con SCE corregido siempre que se pueda** (usuario, 3-dic). En concreto: guardar en el microtree la dirección de
  inicio del primario de la beam slice corregida por SCE (la que usa `beam_cos_bi`, hoy solo el coseno), para el corte del
  ángulo de la calidad normalizado a cada muestra (media y anchura por componente, como la posición; ver
  `grid_produccion.md`, calidad del haz). Revisar qué otras variables del microtree salen sin corregir (`seltrk_*`
  del `standardPDTree`).
- Variables de la instrumentación que el microtree no tiene y hacen falta para el paso 2 de datos/MC: TOF, estado y
  presión de los Cherenkov, número de trazas y momentos de la BI.
- Arreglo del bucle infinito de highland (`../highland/highland.todo`) antes de lanzarla.
- **Volver a correr (datos y MC) con carga corregida en las variables del BDT (decisión del usuario, 4-dic).** `ar_charge*`,
  `as_charge*` (as_mean5) y `jnCharge` suman `AnaHitPD::Integral` (ADC brutos): salen ~15 % más bajas en datos que en MC
  (`grid_produccion.md`, salida del BDT). Usar dQ/dx calibrado (o dE/dx) por hit; reentrenar el BDT con las variables nuevas
  y comprobar la forma datos/MC en cósmicos y bandas laterales. Mirar también `intpeak` (dE/dx calibrado, -12 % en cósmicos).
- **Por hacer (datos/MC, 3-dic): medir en datos la contaminación de haz que acaba antes del TPC en la muestra con calidad**
  (MC 3,4 % en pi+; con el corte de dirección normalizada 0,85 %), con un ajuste de plantillas de la dirección normalizada
  (haz que entra / haz que acaba antes). Es un sistemático de p y c de B (en MC/pseudo-datos coincidía por construcción).
  Aparcado por el usuario: primero la exploración datos/MC entera. Detalle en `grid_produccion.md`.

## 8-dic: qué ha hecho el SCE (d01g sin SCE geométrico frente a d01h con SCE), solo 6 GeV

Decisión del usuario (8-dic): trabajar solo con 6 GeV (datos y MC) hasta cerrar el SCE. Plan: (0) d01g frente a d01h
evento a evento; (1) datos/MC con SCE; (2) reajustar cortes geométricos; (3) reentrenar el BDT (geometría corregida y
`cand_qcal_*`); (4) validarlo con muestras de control.

- **Paso 0 (`test/phase2/sce_d01g_vs_d01h.C`, logs `mc/sce_d01g_vs_d01h_v100to105.log` y
  `data/sce_d01g_vs_d01h_6GeV.log`):** candidatos emparejados por extremos (suma de distancias < 80 cm; con 40 cm se
  pierde el ~20 %, los de cerca de las caras). **Datos y MC se mueven igual.** Dentro de la slice: `length` +4,3/+4,6 cm
  (mediana +2,1), `cand_prange` +10,0/+10,7 MeV/c (mediana +5,5/+5,9), distancia mínima a las caras -10,9 cm, `vtx_min`
  +4,5 cm, vértice z -12 cm; extremos x -3,5, y +2,2, z -7,4 cm; `chi2mu` y `dedx_stop` sin cambios (la calorimetría ya
  tenía SCE). Preselección (p 100-600, caras >= 10, eje <= 150): MC dentro -3,6 % de candidatos (casi todo fondo).
  Cadena entera dentro, sin cortes del haz, h/g: datos 0,906, MC 0,906 (señal 0,960, fondo 0,902); con calidad del haz:
  datos 0,996, MC 0,990 (señal 0,983). Fuera: datos 0,950, MC 0,940 (señal 0,987). El corte de caras (35 cm) quita ahora
  un 9 % de la señal sin cortes del haz (MC 4.694 -> 4.266).
- **Paso 1, datos/MC corte a corte con d01h (`dataMC_selection.C`, MC v1_00-v1_09 d01h, logs
  `data/dataMC_selection_6GeV_d01h_pop{0,1}.log`, figuras `plots/dataMC_sce/`):** **el desplazamiento del pico de caras
  (datos 5 cm más adentro que el MC en d01g) desaparece**: con SCE el haz entra por la cara frontal (pico en 0-5 cm en
  los dos) y la señal es plana hasta 0 cm: el corte de 35 cm (pensado para el pico en 25-35 cm sin SCE) ya no tiene
  sentido y hay que bajarlo. Cocientes datos/MC por evento dentro tras cada corte: 0,987 1,000 0,983 0,994 1,017 1,045
  (d01g: 0,996 1,019 0,998 1,008 1,028 1,043). Fuera, igual que en d01g: 0,780 antes de clearcosmic, 0,71-0,83 después
  (normalización fuera sin calidad, pendiente). Michel 0,390/0,380 dentro, 0,336/0,310 fuera (como en d01g).
- **Paso 2, reajuste de cortes con el MC (`test/phase2/xs_cutscan_sce.C`, barridos N-1 recalculando la cadena, comprobado
  0 diferencias con `cand_level`; logs `mc/xs_cutscan_sce_d01h*.log`):** pico de B (señal sin ventana) mediana 224,8 ->
  230,6 MeV/c (p16-p84 214,8-238,2). Propuesta: **caras > 10 cm, vértice 15, eje 80, ventana [210, 245]**. Error relativo
  del recuento a la estadística de datos: 6,19 -> 5,91 % (S 821, B 1.997); con calidad del haz 6,98 -> 6,51 % (d01g 6,02 %).
  La ventana da igual (usuario: B se mide con el BDT; esto solo muestra el razonamiento). No cambiado en el código (no se
  rehace producción). Datos/MC por evento con caras 10, sin cortes del haz: 0,996 1,017 0,995 1,007 1,029 1,048; con calidad
  1,013 1,015 1,005 1,016 1,037 1,071 (`data/dataMC_selection_6GeV_d01h_pop0_f10{,_bq}.log`; figuras en log y lineal,
  `plots/dataMC_sce/sel_*_f10{,_lin}.png`; el usuario: en lineal se ve que no está "tan tan bien", tranquilo). Fuera: 0,78
  antes de clearcosmic.
- **Entradas del BDT datos/MC (d01h, `dataMC_bdtinputs.C`, log `data/dataMC_bdtinputs_6GeV_d01h.log`):** la carga
  calibrada cierra (bandas: as_mean5 0,860 -> cal 0,997, ar_charge10 0,859 -> 0,996; toda la slice fuera de [210,245]:
  0,861 -> 0,998 y 0,858 -> 0,994); michel_own 0,91, cnn_michel 0,96 con exceso de datos en la cola > 0,8, intpeak 0,97.
- **Paso 3, BDT reentrenado** (`opt_flat.C` -> `mc/opt_flat_v100to105d01h.root`; `opt_bdt2.C` con ventana [205,240]):
  `opt_bdt_h_raw` ROC 0,901; **`opt_bdt_h_cal` (carga calibrada) ROC 0,902, B 4,03 % a 0,18: propuesto nominal**; gemelo
  `opt_bdt_h_cal_h1` 4,31 % a 0,23. kfoldRef = `xs_v100to105d01h.root`. Umbrales por igual eficiencia de señal: pendiente.
- **Salida del BDT datos/MC (`dataMC_bdtscore.C`, cal, corte 0,18; logs `data/dataMC_bdtscore_6GeV_d01h_{a,b}.log`):**
  forma buena en el núcleo. Bandas laterales: fracción > 0,18 datos 0,0168 frente a MC 0,0156 con el MC normalizado al área;
  **por evento** la cola casa (> 0,18: 1,027; 0,10-0,18: 1,005; total 0,951): el "+8 %" es la normalización, lo que falta
  en datos está en el primer bin. MC > 0,18: pi 67 %, e/gamma 10 %, p 8 %, mu cósmicos 5 % (276 frente a un exceso de 437):
  **no son cósmicos** (verticalidad: donde hay cósmicos no sobran datos). Entradas en la cola
  (`dataMC_bdtinputs_6GeV_d01h_{tail,mid}.log`, figuras `bdtin_{tail,mid}_*`): casan al 1-3 %; nmich10 +5 %, k_n +3 %.
  **Primer bin (< -0,48, `dataMC_bdtlow.C`): no son entradas por defecto** (con alguna por defecto casan, 0,97); faltan
  candidatos con todo válido (0,79); en el MC el bin es 64 % pi y 20 % p.
- **Qué hay que demostrar del BDT (explicado al usuario, 8-dic):** (1) entradas datos/MC [hecho casi]; (2) salida datos/MC
  en muestras conocidas; (3) el número = fracción sobre el corte en datos y MC (eficiencia); su diferencia = sistemático;
  (4) estabilidad con el umbral; (5) sobreentrenamiento [k-fold, hecho]. **Planteamiento del usuario:** protones que paran
  validan las variables del inicio (la K: dE/dx alto) y mu que paran las de la parada y el Michel.
- **Muestras de control (decisión del usuario, 8-dic tarde):** mu y protones que paran **del haz en los runs de 1 GeV**
  (sin secundarios). Pendiente: producción de 1 GeV (datos y MC Prod4a) por el módulo, a decidir; a 1 GeV la BI no separa
  mu de pi (pureza de mu en el MC); el inicio del haz es la cara frontal (variables del inicio sin sentido, preselección de
  caras): validan sobre todo la parada. Antes se miró: cósmicos que paran con T0 (`cand_t0`, `cand_trueend`, commit
  `039c636`, sin subir; prueba local: casi ningún cósmico que entra y para tiene T0, Pandora solo lo da al cruzar cátodo/APA;
  el módulo guarda completos solo 21-105 cm cerca del eje); michelremoving (protoduneana) pide T0, un extremo fuera del
  volumen fiducial, sin trazas colineales y > 100 cm. **Pasada d01i (cand_t0, cand_trueend) preparada, no lanzada.**
- **dE/dx a dE/dx alto (en marcha):** con protones secundarios (`chi2mu > 40`) la mediana de `dedx_stop` sale 0,944
  datos/MC (p75 -3 %), igual en d01g: es una pista, no una medida (composición, corte que usa el dE/dx, sin rango residual).
  Sabido en ProtoDUNE-SP (usuario): a dE/dx alto los datos daban MÁS que el MC y la recombinación de datos lo reducía.
  Comprobado: (a) `xsAnalysis.ApplyRecombinationCorrection = 0` (en la tesis, `= 1`); `RecombinationDataCorrection` BAJA
  el dE/dx de datos (-3 % a 5, -6 % a 10, -8 % a 15 MeV/cm; prueba local: mediana de protones 11,26 -> 10,54); (b)
  `pandoracali` en datos: trazas sin tiempo de vida (`protoDUNE_reco_data_prolog.fcl:228`); el cambio del 17-nov
  (lifetime de la base de datos) solo toca showers; (c) **dE/dx de datos hit a hit idéntico a la tesis** (seltrk, 472 eventos
  de los runs 5758-5770 frente al microtree `KINGSTON/Work/tesis/files/microtrees/6-7GeV_prod4a_reco2_microtree_2023-04-04.root`,
  cociente 1,0000 en todo dE/dx; el minitree de datos de la tesis del disco está truncado, 2,7 de 41,6 GB). MC no comparado.
  **Plan (usuario): cuantificar el desacuerdo con dE/dx frente a rango residual en protones secundarios que paran
  (selección sin dE/dx) = sistemático.** Macro `test/phase2/dump_stopping_hits.C` (+ `run_dump_stopping_hits.C`): vuelca
  hits del plano de colección de las trazas de la beam slice con topología y verdad; probada en local (2.272 trazas en 2.299
  eventos de datos, 235 en 100 de MC). Falta estadística de MC: traer minitrees de FNAL o correrla allí.
- **8-dic, tarde: medida B en datos a ciegas con el BDT calibrado** (`measB_data.C` con `opt_bdt_h_cal` 0,18 / `_h1` 0,23,
  d01h 6 GeV, log `data/measB_data_6GeV_d01h_hcal_blind.log`): haz pi chi2/ndf 99/45, escala 1,013, banda 150-190 1,16.
  Por partícula del haz: la eficiencia del BDT en el fondo casa datos/MC al 1-2 % en 170-400 MeV/c (validación); en
  150-170, +14 % en datos (~3 sigma). **El exceso viene de antes del BDT: datos/MC de la preselección inclinado** (1,11 a
  150, 0,97 a 300-400). Hipótesis del usuario (SCE en la cara frontal): no (cerca de la cara datos/MC < 1). **Viene de
  los huecos de las APA en z (230, 462)** (`dataMC_tilt.C`, log `data/dataMC_tilt_6GeV_d01h.log`): extremo a < 10 cm,
  bajo/alto 1,4-1,7; lejos 1,00-1,05. **Sentido (corregido por el usuario): el MC parte más en los huecos** (rotura 2x
  conocida); a 300-400 MeV/c cerca del hueco datos/MC 0,67 y en el MC 14 % trozos del primario y 35 % secundarias partidas
  (lejos 3 y 5 %). El exceso de datos a 150-190 cerca del hueco (1,16-1,47) no lo explica la rotura del MC: por entender.
  Con `gapCut` 10 cm (`measB_data_6GeV_d01h_hcal_gap10_blind.log`): inclinación 1,13 -> 1,04, chi2 88/45, señal MC
  598 -> 541, error esperado 8,5 -> 8,2 %. Quedan: BDT en 150-170 (+14 %), chi2, error de la escala 0,0001 (¿límite?),
  cátodo (extremo a < 2 cm: datos/MC 1,7-1,8 en las dos bandas).
  **dE/dx con protones secundarios (plan del 8-dic noche, prioridad del 9-dic):** repetir el método de la charla del
  15-nov-2023 (`talks/DUNE/protoDUNE_analysis/2023_11_15_..._migue.pdf`): muestra de protones que paran
  (`stopping_protons.C`: pureza 79 %), dE/dx frente a rr_stop por rodajas, ajuste Landau⊗Gauss, MPV datos/MC frente a la
  MPV del MC, por intervalos de ángulo (theta_XZ, theta_YZ, ángulo con E) y de x. En 2023: la diferencia depende de theta_XZ
  (+8 % a 0-15 grados, -14 % a 60-90 a dE/dx alto); los métodos de calibración (fuerza bruta 1,2-1,6 %, MicroBooNE 3,2-3,6 %,
  tesis 1,7-2,1 %) ensanchan pero no mueven la MPV; los parámetros de recombinación (>15 %) son demasiado. Salida: mapa
  r(dE/dx, ángulo) para corregir el MC y sistemático = su incertidumbre (estadística, pureza, cierre con mu y K).
  Dirección del hit: `AnaHitPD::Direction` vale -999 en los minitrees; usar `TrjPoints` o hits vecinos.
  **Para el 9-dic (pendiente):** (1) por qué los datos tienen, ya sin cortes, más candidatos cortos con un extremo cerca de
  los huecos (150-190 cerca 1,11 frente a 0,89 lejos; el MC parte más, así que debería ser al revés): mirar candidatos a
  mano (dirección, si cruzan el hueco, qué hay al otro lado), datos frente a MC; el chi2 de mu y la beam slice lo agrandan
  (1,11 -> 1,23; `data/presel_gap_6GeV_d01h.log`). (2) Candidatos por partícula del haz: MC +10 % (27,4 frente a 24,6),
  sobre todo fuera de la beam slice. (3) Cara frontal (`data/zbase_6GeV_d01h.log`): no hay inclinación en los primeros cm;
  el SCE lleva los extremos a z < 0 en MC (datos/MC 0,34) y a 0-5 cm en datos (1,7-1,9); sumados ~0,94; el corte de caras
  los quita. (4) BDT en 150-170 (+14 %), chi2 del ajuste, error de la escala 0,0001, cátodo. Macros de hoy en el scratch
  (`presel_gap.C`, `zbase.C`): pasarlas a `test/phase2` si se usan.
- **8-dic, noche: decisión del usuario: correr CON la corrección de recombinación de datos** (parámetros `xsAnalysis` y
  `pairXSAnalysis.ApplyRecombinationCorrection = 1`). El fichero de referencia de la tesis es
  `secondary_kaon_analysis/files/microtrees/data/results/data_dedx_fv_0.995.root` (0,995 = C_cal viejo / C_cal nuevo al
  cambiar α y β'; en `RecombinationDataCorrection.cxx`). El microtree `6-7GeV_prod4a_reco2_microtree_2023-04-04.root` con el
  que se comparó en (c) no lleva la corrección. Datos d01h (3, 6 y 7 GeV) por repetir; MC sin cambios (la corrección es solo de datos).
- **FNAL:** la d01h de datos de 3 GeV falló (salidas de 0 bytes; trozos parados al ~85 % hacia las 04:07 CST y el script
  muerto en el hadd, 04:33/04:52/05:16, tmux vivas). **Causa (8-dic, tarde): cuota de CephFS de `/exp/dune/app/users/miagarc`
  llena** (`ceph.quota.max_bytes` = 110 GiB; usados 118.115.414.526 > 118.111.600.640). Los 9 trozos se pararon a la vez
  (~04:07) en las tres gpvm y el hadd dejó 0 bytes: no era OOM. Ocupan ~21 GB los `xs_*_d01h.root` de los
  `*_d01h_trozos/` (duplican las salidas juntadas, ya en local). Arreglo: borrar esos trozos (el usuario) y repetir.

## 9-dic: validación del BDT con muestras de control (cósmicos y protones secundarios que paran)

- **Pasada d01i de datos acabada y en local** (recombinación encendida): `data/xs_data_{3,6,7}GeV_d01i.root` (3 GeV `p00`
  juntado en local desde los trozos); entradas de `ana` = d01h (6 GeV 660.705, 7 GeV 392.228; 3 GeV 478.444). Eventos de
  los trozos = collect (928.947 / 1.275.376 / 534.714). MC: d01h (la recombinación solo toca datos).
- **`stopping_protons.C`** (`prot_data_6GeV.root` = 600 ficheros de datos, `prot_mc_v100.root`; log
  `stopping_protons_6GeV_v100.log`, figuras `figs_stopping_protons/`): muestra final 11.750 / 21.621, pureza MC 71 % (15 %
  p que interaccionan); datos/MC del corte de la etiqueta 0,90. Mediana de dE/dx frente a rr: 0,98-0,99 en 5-30 cm, 0,97
  (5-6), 0,95 (2-3), 0,90 (1-2); `dedx_stop` 0,89, `ar_charge10_cal` 0,97. Sin ángulo todavía (aparcado: prioridad BDT).
- **`dataMC_bdtcontrol.C`** (nueva; logs `data/dataMC_bdtcontrol_{3,6,7}GeV_d01i.log`, figuras `figs_bdtcontrol/`): BDT
  nominal `opt_bdt_h_cal` 0,18 / `_h1` 0,23 en dos muestras seleccionadas sin entradas del BDT: cósmicos que paran
  (`clearcosmic`, chi2_mu < 20, caras > 10, parada en x < 0; MC 81 % mu, 11 % e/gamma) y protones secundarios que paran
  (beam slice, caras > 10, parada a >= 10 cm de los huecos, sin hijas, `trmean_body` > 3; MC 86-89 % p). Los dos son
  muestras de fondo: ~0,5 % sobre el corte.
  - **Fracción sobre el corte, datos/MC:** cósmicos 1,12 +- 0,03 (3 GeV), 1,17 +- 0,03 (6), 1,25 +- 0,04 (7); protones
    1,00 +- 0,05 (3), 1,10 +- 0,05 (6), 1,24 +- 0,07 (7). En cósmicos crece con el umbral (6 GeV: 1,02 a -0,2; 1,10 a 0,10;
    1,19 a 0,20); en protones 0,97-0,98 en el núcleo.
  - **Qué lo empuja (medias en la cola, BDT > 0,10):** cósmicos: `k_n` +15-16 % (más PFParticles en el inicio en datos),
    `nmich10` +1-10 %, `cnn_michel` +7 % a 6 GeV; el resto al 1 %. Protones: `dedx_stop` 0,91 y `k_dedx` 0,93 (el dE/dx alto
    de los datos más bajo, como en `stopping_protons.C`), `michel_own` +7-11 %, `ar_charge10_cal` +4-7 %.
  - **7 GeV: calibración de datos que cambia con el run.** Cósmicos que paran por run (`dedx_stop`, `qcal_stop`,
    `ar_charge10_cal`): runs 5141-5152 dE/dx 3,7-3,8 (qcal 1,58-1,68), 5181-5204 3,5-3,6 (1,38-1,45), 6 GeV 5758-5776 de
    3,36 a 3,20 (qcal 1,28 -> 1,15, monótono), 3 GeV 5777-5797 3,17-3,09, 5815 3,14; MC 3,30. En 5145 el exceso crece con la
    deriva (dedx_stop 3,2-3,3 cerca del APA, 3,8 junto al cátodo); en 5770 y 5786 plano. Compatible con una lifetime distinta
    de la que supone la calibración (las trazas de datos no llevan corrección de lifetime en reco2). Las entradas de carga y
    dE/dx de 7 GeV salen +12-20 % en cósmicos: **7 GeV no sirve para validar el BDT sin una corrección por run** (p. ej. con
    los cósmicos que paran frente a x). Decisión pendiente del usuario.
- **dE/dx datos/MC frente al ángulo con protones secundarios que paran (`stopping_protons_angle.C`, 9-dic; logs
  `stopping_protons_angle_6GeV_{h10,h10_truep,h5,h20}.log`, figuras `figs_stopping_protons/angle_*`).** Selección de
  `stopping_protons.C`; dirección y rectitud del árbol xs (emparejado por evento y longitud: 100 %); rectas
  `cand_hseg_max` < 10 grados (41 %; 4.908 trazas de datos, 8.724 de MC v100). MPV Landau⊗Gauss por rodaja de rr y
  r = MPV_datos/MPV_MC frente a MPV_MC. **Fuerte dependencia en theta_XZ:** r a dE/dx < 7 / > 10 MeV/cm: 0-15 grados
  1,00 / 0,98; 15-30 0,99 / 0,95; 30-45 0,96 / 0,90; 45-60 0,93 / 0,82; 60-90 0,89 / (sin estadística). Estable con la
  rectitud (< 5, < 20) y con solo protones true en el MC (desplaza ~0,5-1 %). theta_XZ y el ángulo con E están
  correlacionados (sin separar aún; hace falta más MC). Charla de 2023 (sin recombinación): +8 % a 0-15, -14 % a 60-90.
  Usuario: el factor final r(dE/dx del hit, ángulo de la traza o local), sin rr; trazas rectas.
- **Caracterización Landau⊗Gauss (9-dic, tarde; `stopping_protons_angle.C` reescrito; logs `stopping_protons_lg_6GeV_h10{,_corr1}.log`,
  figuras `figs_stopping_protons/lg_*`).** Con la parametrización del tutorial langaus, par[1] ES la MPV de la Landau
  (comprobado numéricamente); el máximo de la convolución depende además de sigma_G. Los protones lentos están en el régimen
  de Vavilov (kappa ~ 1-2: casi gaussiano): sigma_L sale 0,03-0,1 MeV/cm y no se determina (degenerado con sigma_G); MPV de
  la Landau y pico de la convolución difieren ~1 %. Anchura: FWHM de la convolución y sigma_G. **Datos más anchos que el MC:**
  sigma_G datos/MC 1,3-1,5 a 4-9 MeV/cm y theta_XZ < 45 (1,2 a 45-60); FWHM 1,4 a dE/dx < 7. **Cierre de la escala:** con
  g(dE/dx del hit, theta_XZ) = cociente de MPV frente a la MPV del MC (interpolado, constante fuera) aplicado hit a hit al
  MC, el cociente de MPV vuelve a 1,000 +- 0,01 (salvo ajustes fallidos y la estadística de 45-60); la FWHM queda 1,1-1,5
  más ancha en datos. **Ya existe `dEdxMCCorrection`** (usuario, 2023): por hit, escala por (theta_XZ de DirectionStart,
  dE/dx) + smearing Landau + Gauss, tablas `pdCorrections/data/dEdxMC_{1,2}.dat` (0-60 y 60-90 grados, escala 1,00-1,19 > 1:
  sin la recombinación de datos). Plan: rehacer sus tablas con este método.
- **Limpieza de las rodajas (9-dic, tarde).** El bulto a la izquierda del pico (2-5 MeV/cm en rr 4-10) NO son protones que
  paran: en el MC, en rr 8-10, 45 % protones que interaccionan (rr equivocado), 36 % otras partículas, 9 % p que paran. El
  chi2 de protón no se usa para limpiar (usa el propio dE/dx frente a rr: seleccionaría las trazas de datos parecidas a la
  plantilla del MC y sesgaría el cociente). **Etiqueta de Bragg** (mediana del dE/dx a rr < 2 cm > 6, solo para las rodajas
  con rr >= 3 cm, umbral bajo para no sesgar los ángulos grandes): pasa 0,82 en datos / 0,83 en MC; bulto en rr 8-10 de 15 a
  7 % de los hits. **Ajuste de dos componentes** (señal + bulto, otra Landau⊗Gauss con la MPV < 0,85 del pico): chi2/ndf del
  MC de ~9 a ~2. **El cociente de MPV cambia < 0,5 % con cualquier limpieza** (logs `stopping_protons_lg_6GeV_h10_{b6,2c,b6_2c}.log`);
  la FWHM sigue ~1,4 más ancha en datos. Propuesto nominal: etiqueta de Bragg + dos componentes; una componente, variación.
  Figura `figs_stopping_protons/lg_b6_2c_slices.png` (`stopping_protons_slices2.C`).
- **Smearing y comparación con el BDT (9-dic, noche).** Smearing gaussiano por hit tras la escala: sigma_extra = a x min(dE/dx, 8)
  con a = 0,061 / 0,066 / 0,054 / 0,059 / 0,060 por theta_XZ (ajuste de sqrt(sG_d^2 - sG_MC^2); por encima de 8 MeV/cm la
  anchura la domina el gradiente de la rodaja y el lineal sobre-ensancha). Cierre (logs `stopping_protons_lg_6GeV_ss_cap8*.log`):
  MPV 1,00 +- 0,01, FWHM datos/MC 1,0-1,1 (antes 1,4); x0,5 deja 1,2-1,35 y x1,5 0,8-0,9: banda del sistemático.
  **Cósmicos a dE/dx de MIP:** mediana de dedx_stop datos/MC sube con theta_XZ: 1,004 / 1,025 / 1,040 / 1,059 / 1,062 (intpeak
  igual): al revés que los protones (que bajan). Hay que anclar g a dE/dx bajo con muones: extrapolar la g de protones a la MIP
  empeora los cósmicos (1,17 -> 1,31). **BDT** (`dataMC_bdtcontrol.C` con `corrFile`, `smearScale`, `muAnchor`; aproximación a
  nivel de variable: g(theta_XZ de la cuerda, v) v + Gaus(a min(v,8)/sqrt(n)); logs `data/dataMC_bdtcontrol_6GeV_d01i_{c0,ms,mss*}.log`):
  fracción sobre el corte datos/MC, cósmicos 1,167 -> 1,110 (escala + anclaje) -> 1,108-1,114 (smearing x0,5-1,5); protones
  1,096 -> 1,072 -> 1,059-1,070. El smearing apenas mueve el BDT (variables promedio de 5-7 hits). El exceso que queda en
  cósmicos va con k_n (+15 %), no con el dE/dx. Pendiente: hacerlo por hit en el código (`dEdxMCCorrection`, tablas nuevas,
  ángulo por hit) y g en 2D con muones y protones juntos (necesita volcado de hits de cósmicos).
- **¿Smearing por hit o por traza? (9-dic, noche; pregunta del usuario).** Medido: u = dE/dx/mediana(rr, theta_XZ) - 1 (mediana
  de la propia muestra y del propio intervalo de ángulo: la escala se cancela), coherente = covarianza entre las medias de las
  dos mitades de la traza, por hit = resto (`stopping_protons_angle.C`, bloque "Descomposición"; logs `stopping_protons_dec_{nocorr,scale,ss}.log`).
  Exceso de los datos sqrt(d^2 - MC^2): **coherente por traza ~0,045-0,055 y por hit ~0,06-0,07**, iguales en rr 3-10 y 10-30
  y en theta_XZ 0-45 (a 45-90 coherente ~0,02-0,04, poca estadística). La escala g no lo cambia (el ángulo ya estaba separado).
  El smearing por hit actual (a ~0,06) cierra la parte por hit (resto 0-0,04) y deja la coherente intacta. **Hace falta un
  término por traza (factor gaussiano ~5 %) además del por hit**, y entonces el por hit debería bajar algo (a se sacó de la
  anchura total). En el BDT (aprox. a nivel de variable, factor común a dedx_stop e intpeak, otro a k_dedx; logs
  `data/dataMC_bdtcontrol_6GeV_d01i_t*.log`): cósmicos 1,108 -> 1,120 / 1,133 / 1,137 (2,5 / 5 / 7,5 %), protones 1,070 ->
  1,071 / 1,045 / 1,055; **con otra semilla (5 %) protones 1,063: el ruido del smearing en el MC es ~0,02**, del orden del efecto.
  Pendiente: origen de la parte coherente (¿calibración en x/YZ o por run, vida media?: correlacionar la media de u por traza
  con x, y, z y el run); semilla por evento (hash de run, subrun, evento) en `dEdxMCCorrection` para que no dependa del troceo.
- **Origen de la parte coherente (9-dic, noche).** (1) **Es una escala por traza, no un error del extremo:** exceso de los datos
  (varianzas datos - MC) en rr 3-6: 0,0024 (4,9 %), rr 15-30: 0,0018 (4,3 %), covarianza entre las dos: 0,0021 (4,5 %): igual en
  las dos regiones y entre ellas (un rr mal medido daría mucho más en 3-6 que en 15-30). `test/phase2/dedx_coherence_regions.C`.
  (2) **Con la deriva:** media de u por traza datos - MC frente a |x| de la parada: 0,000 (0-40 cm), +0,003, +0,013 (80-120),
  +0,024 (120-160), +0,029 (160-200): los datos suben con la deriva (como el arrastre de los cósmicos a 7 GeV: vida media /
  calibración en x); en z también (+0,02-0,03 a z > 200), correlacionado con x por la dirección del haz. Explica solo ~1 % de
  los ~4,5 %. (3) Con theta_YZ y theta_XZ (dentro del intervalo): plano (< 1 %). (4) **Run: no se puede mirar** (los 600
  ficheros del volcado son todos del run 5757): con los volcados nuevos de FNAL. Log `stopping_protons_dec_pos.log`.
  Conclusión provisional: smearing en dos niveles (escala por traza ~4,5 % + por hit) y, aparte, corrección de la deriva en x
  de los datos (o como sistemático); quedan ~4 % por traza sin origen identificado (¿calibración YZ fina, run a run?).
- **g con toda la estadística y tabla de validación (9-dic, tarde de FNAL).** Volcados de protones con hx/hy/hz en local
  (`data/prot_data_6GeV{,_p00b,_p01,_p02}.root`: 600 + 2.577 + 3.176 + 3.177 ficheros de `data_6GeV_p0X`, sin solapes;
  `mc/prot_mc_v10[0-5].root`). `stopping_protons_angle.C` lee listas separadas por comas (TChain). Pasada con 600 + `p00b` +
  `p02` (`p01` llegó después; sin usar aún) y v100-v105: 47.456 / 43.199 trazas rectas (antes 4.908 / 8.724). Logs
  `stopping_protons_full_{b6_2c,b6_2c_s,ss_cap8}.log`, g = `figs_stopping_protons/full_b6_2c.root`.
  - Escala: misma forma que con 600 ficheros; cierre de la MPV a 0,5 % en 0-60 grados (60-90: 1.038 trazas, ajustes sueltos).
  - Smearing por hit a = 0,051 / 0,053 / 0,059 / 0,073 / 0,118 (45-90 con poca estadística y el MC ya más ancho por hit tras
    el smearing: se usa 0,059). Cierre: FWHM datos/MC 1,05-1,15 (queda la parte coherente).
  - Coherente por traza tras el smearing por hit: exceso 0,061-0,068 (0-30 grados), 0,054 (30-45), ~0,04 (45-90); RMS de la
    media por traza datos 0,098 / MC 0,078. Nominal del smearing por traza 0,06.
  - **Run (12 runs de 6 GeV, 5758-5776): la media de u por traza varía < 1 %** (5771-5772 +1 %, resto 0 +- 0,5 %): el run no
    explica la parte coherente; la deriva en x da +2 % a |x| > 120 cm.
  - **Tabla de validación** (`test/phase2/run_bdtcontrol_var.sh` + `bdtcontrol_table.py`; logs y `tabla.txt` en
    `files/minitrees/bdtvar_full/`; ronda previa con la g de 600 ficheros en `bdtvar_g600/`). Fracción BDT > corte, datos/MC;
    nominal = media de 5 semillas (escala g + anclaje de muones + por hit x1 + por traza 0,06); sistemático = mayor
    desviación de las variaciones (por hit x0,5/x1,5, por traza 0/x1,5) con la dispersión de semillas en cuadratura:

    | | cósmicos 3 | 6 | 7 | protones 3 | 6 | 7 |
    |---|---|---|---|---|---|---|
    | sin corrección | 1,122 | 1,167 | 1,254 | 1,002 | 1,096 | 1,237 |
    | nominal | 1,085 +- 0,032 | 1,118 +- 0,027 | 1,204 +- 0,034 | 0,923 +- 0,042 | 1,035 +- 0,045 | 1,163 +- 0,064 |
    | semillas | 0,006 | 0,011 | 0,011 | 0,016 | 0,011 | 0,015 |
    | sist. dE/dx | +0,015/-0,031 | +0,019/-0,021 | +0,028/-0,021 | +0,026/-0,017 | +0,024/-0,011 | +0,025/-0,034 |

    El sistemático del dE/dx es 1-3 %; la variación que más pesa es la del término por traza. **Lo que no cubre:** (a) el
    exceso de cósmicos (k_n, +15-18 % en la cola); (b) 7 GeV (+16-20 %, calibración por run); (c) **las variables de carga
    calibrada no las toca la corrección y están lejos: en protones `ar_charge10_cal` datos/MC 1,21 / 1,08 / 1,19 (3/6/7 GeV),
    `as_mean5_cal` 0,98 / 0,99 / 1,07**; tras corregir, `k_dedx` 1,01 / 1,04 / 1,10, `dedx_stop` 0,98 / 0,98 / 1,03, `intpeak`
    1,05 / 1,01 / 1,08. A 3 GeV la corrección deja los protones en 0,92 (sin corregir 1,00): la g de 6 GeV no vale tal cual
    para otros periodos (el nivel de calibración cambia con el momento/run). Pendiente: anclaje T0 (con la d01i de MC) y
    decidir cómo tratar la carga calibrada y la calibración por periodo.
- **Campo eléctrico y cadena dQ/dx -> dE/dx (9-dic, tarde).** En la reconstrucción (`CalibrationdEdXPDSP`, duneprototypes
  v09_56) el dE/dx se calcula con el Box modificado ArgoNeuT (0,93/0,212), `CalAreaConstants` plano 2 = 1,038e-3 (datos) y
  1,0156e-3 (MC) (`calorimetry_pdune.fcl`), y el campo LOCAL: `detProp.Efield()` = 0,4867 kV/cm (`protodune_detproperties`,
  sin override) corregido con los offsets del mapa de calibración del SCE (media 0,525 kV/cm, RMS 0,019 en los hits de los
  protones). La simulación usa los mismos parámetros (nota técnica de la tesis, intro: el MC recupera 0,93/0,212).
  **Cierre hit a hit** (`test/phase2/dqdx_closure.C`, `run_dqdx_closure.C`): C implícita MC 1,01563e-3 (dispersión 8e-5),
  datos 1,03787e-3 (9e-4; colas del 4 % por deshacer la corrección con 0,553): la cadena se reproduce exactamente; con E fijo
  0,4867 la dispersión es 1,3 %. **`RecombinationDataCorrection` usaba E = 0,553 kV/cm fijo** (commit `2c2aec5`, ene-2024, sin
  origen en dunesw ni en la nota técnica): ahora usa el campo local de cada hit (`Calorimetry::GetLocalEfield`, mismo código
  que `ApplyRecombination`). Con el volcado nuevo del run 5770, el cierre es exacto (dispersión 8e-5, 0 hits sin solución).
  **Efecto en el dE/dx de datos: -0,18 % (-0,27 % por encima de 12 MeV/cm)**, despreciable para todo lo hecho. **0,995**: con
  la forma de la nota técnica (C_old/C_new multiplica a la exponencial), el factor que deja el dE/dx de MIP sin cambio es
  0,992-0,997 para 1,6-2,5 MeV/cm y el campo local: 0,995 corresponde a ~2 MeV/cm, compatible a <= 0,2 %. Si C se pusiera
  dentro de la exponencial (recalibración estricta) saldría 0,98-0,99: se mantiene la fórmula de la nota, con la que se calibró.
  Ojo: `Calorimetry` usa `CalAreaConstant.Plane2` = 1,0156e-3 (la del MC) también en datos si se recalcula el dE/dx allí.
- **Corrección en carga: dQ/dx datos/MC por rodaja y theta_XZ (9-dic, tarde).** `stopping_protons_angle.C` con `var = 1`:
  histogramas en carga dQ/dx / C_cal de cada muestra (10^4 e/cm; datos 1,038e-3, MC 1,0156e-3), selección igual (con dE/dx).
  Toda la estadística (600 + p00b + p01 + p02 = 73.594 trazas rectas de datos; v100-v105 = 43.199 de MC). MPV = par[1] (MPV
  de la Landau), anchura = FWHM de la convolución. Logs `stopping_protons_all_{q,e}_b6_2c.log`, comparación
  `test/phase2/dqdx_vs_dedx_ratio.py` -> `dqdx_vs_dedx_ratio.log`.
  - **Carga, MPV datos/MC:** 0-15 grados 1,00 (rr 25-30, ~4 MeV/cm) -> 1,04 (rr 3-10) -> 1,01 (rr 1-1,5); 15-30: 0,995 -> 1,03;
    30-45: 0,98-1,01; 45-60: 0,92-0,98; 60-90: 0,86-0,94. Dependencia fuerte con theta_XZ (escala) y suave con dQ/dx (2-4 %
    dentro de cada intervalo, máximo a dE/dx intermedio). FWHM datos/MC 1,2-1,5 (como en dE/dx).
  - **Cierre carga -> dE/dx:** f_datos(r_Q Q_MC)/f_MC(Q_MC) (datos: Box ArgoNeuT + RecombinationDataCorrection; MC: Box ArgoNeuT;
    E 0,525 kV/cm) reproduce el cociente medido en dE/dx a ~1 % (sesgo medio -0,8 %, por usar E fijo en la predicción) en
    0-60 grados. **Una corrección en carga da el dE/dx: vale el planteamiento del usuario.**
  - **A ángulo pequeño los datos tienen +3-4 % de carga y el dE/dx de datos sale por debajo del MC por la corrección de
    recombinación de datos** (0,92/0,195 baja el dE/dx alto): la parte de "dE/dx alto más bajo en datos" a 0-30 grados viene de
    la corrección, no de la carga. La dependencia con el ángulo sí está en la carga.
  - **Ojo, carga calibrada del BDT:** `cand_qcal_*` = dQdx·pitch/Integral está en ADC calibrados (XYZ, vida media) SIN dividir
    por C_cal: `as_mean5_cal` y `ar_charge10_cal` de datos y MC difieren de entrada en 1,038/1,0156 = 1,022. Hay que pasarlas a
    electrones (dividir por la C_cal de cada muestra) antes de comparar o de entrenar.
- **Cósmicos con T0 y ancla de MIP (9-dic, tarde; `test/phase2/cosmic_anchor_t0.C`, log `cosmic_anchor_t0_6GeV.log`, MC d01i
  v101+v104+v105, datos 6 GeV d01i).** Mediana de `dedx_stop` datos/MC por theta_XZ (cósmicos de control, parada x < 0):
  todos 1,006 / 1,023 / 1,039 / 1,059 / 1,062; **con T0 1,001 / 0,999 / 1,009 / 1,004 / 0,981 (+- 0,013-0,024)**: la subida
  con el ángulo de los cósmicos (lo único "al revés que los protones") era un artefacto de la x mal puesta sin T0 (vida media
  y X aplicadas en el sitio equivocado). Media ponderada 1,002 +- 0,007, chi2 1,2/5. **Decisión del usuario: ancla de MIP =
  1,00 en todos los ángulos**, variación +-0,7 %. Fracción con T0 distinta: MC 9,3 %, datos 5,8 % (selección amplia). La
  columna qcal del log es el factor de calibración (dQdx·pitch/Integral), datos/MC 1,10: NO es un cociente de carga.
- **Corrección en carga en el BDT (`dataMC_bdtcontrol.C`, `corrMode = 1`, `ccalUnits`).** r_Q de
  `figs_stopping_protons/all_q_b6_2c.root`; smearing por hit en carga a = 0,0317 / 0,0349 / 0,0381 / 0,0468 / 0,0468
  (`stopping_protons_all_q_ss.log`; 60-90 con el valor de 45-60); por traza nominal 0,045 (descomposición en carga: exceso
  coherente 4,5-5 % a 0-30 grados, 3,7 % a 30-45, 2,8 % a 45-90). Variables de dE/dx: dE -> Q (Box ArgoNeuT inverso) -> r_Q Q
  -> dE con la cadena de datos; carga: x r_Q y factor por traza común. `run_bdtcontrol_var.sh` con `MODE=1` añade la fila
  "solo unidades C_cal". Tablas: `bdtvar_q/` (ancla vieja, sin T0), `bdtvar_t0/` (cósmicos solo con T0, MC parcial; macro
  con `cosT0`/`t0Anchor` aún en el scratchpad: pasarla al repositorio).
- **Tabla definitiva en carga (9-dic, noche; `bdtvar_q1/tabla.txt`; corrección de 6 GeV en carga, ancla de MIP 1,00, por hit
  aQ, por traza 0,045, variaciones + ancla +-0,7 %).** Fracción BDT > corte, datos/MC:

    | | cósmicos 3 | 6 | 7 | protones 3 | 6 | 7 |
    |---|---|---|---|---|---|---|
    | sin corrección | 1,122 | 1,167 | 1,254 | 1,002 | 1,096 | 1,237 |
    | solo unidades C_cal | 1,096 | 1,146 | 1,250 | 0,995 | 1,086 | 1,235 |
    | nominal | 1,116 +- 0,034 | 1,141 +- 0,028 | 1,255 +- 0,036 | 0,918 +- 0,041 | **1,018 +- 0,044** | 1,163 +- 0,061 |
    | sist. calorimetría | +0,020/-0,009 | +0,016/-0,021 | +0,018/-0,031 | +0,009/-0,014 | +0,038/-0,036 | +0,025/-0,036 |

  **Protones a 6 GeV (donde se mide la corrección): 1,10 -> 1,02 +- 0,04 +- 0,04: cierra.** Cósmicos (todos, 96 % sin T0):
  1,14; con el ancla vieja (todos los cósmicos) salían 1,06 y los protones igual (1,01): el ancla vieja compensaba el sesgo de
  la x mal puesta de esa muestra, por la razón equivocada. **Los cósmicos sin T0 no valen para validar la calorimetría.**
  Cósmicos solo con T0 (6 GeV, MC parcial; `bdtvar_t0/`): 1,15 -> 1,07 +- 0,18 (47/126 sobre el corte; no decide); entradas
  calorimétricas casan al 1 % sin corregir; k_n +6 % (todos: +15 %); Michel datos 0,78-0,84.
- **Escala de MIP por periodo y por run con cósmicos con T0 (9-dic, noche; `test/phase2/cosmic_mip_runs.C`, log
  `cosmic_mip_runs.log`; MC de referencia 6 GeV d01i v101+v104+v105).** dedx_stop datos/MC (normalizado al MC del mismo
  theta_XZ): **3 GeV 0,970 +- 0,004, 6 GeV 1,007 +- 0,004, 7 GeV 1,059 +- 0,005**, plano en theta_XZ. Por run: 3 GeV RMS
  1,8 % (11 runs, ≈ estadística), 6 GeV 1,0 % (14), **7 GeV 3,6 % (12 runs, 0,995-1,115; 5145 = 55 % a 1,063, 5815 a 1,009)**.
  Frente a |x| (x < 0): la diferencia entre periodos es mayor junto al cátodo (|x| < 50, deriva larga: 0,934 / 0,982 / 1,055),
  donde paran los protones del haz: tipo vida media (idea del usuario). **Prueba con una escala de carga global por periodo**
  (0,969 a 3 GeV, 1,043 a 7 GeV; copia en el scratchpad, `bdtvar_per/`): protones 0,92 (3) y 1,18 (7): no cierra; cósmicos
  sin T0 de 3 GeV empeoran (1,12 -> 1,23: en esa muestra dedx_stop datos/MC +3 % frente a -3 % con T0). Conclusión: la
  corrección hay que medirla por periodo con protones y en función de la deriva, no como escala global.
  **Aparte: `ar_charge10_cal` de protones datos/MC 1,19-1,23 a 3 GeV (1,08 a 6) y no lo mueve ninguna escala** (suma de carga
  en 10 cm: ¿número de hits?).
- **Volcados de protones de 3 y 7 GeV (lanzados por el usuario el 9-dic, ~10:45 CST)**: gpvm04 `prot_data_3GeV_p00`, gpvm05
  `_p01`, gpvm06 `_p02`, gpvm07 `prot_data_7GeV_a` (líneas 1-2420 de `data_7GeV.txt`), gpvm08 `prot_data_7GeV_b` (2421-fin);
  `run_dump_parallel.sh`, 3 trozos; código FNAL `53f4a7d` (mismo que los de 6 GeV). Referencia de MC: los de 6 GeV (la
  simulación del detector no depende del momento). Cuota FNAL: 96,5 de 110 GiB antes de borrar; propuesto al usuario borrar
  trozos ya juntados y salidas ya en local (comprobadas byte a byte), ~27 GB.

## 10-dic: validación cerrada con macros, bandas laterales de B, corrección del MC en código, d01j preparada

- **Validación del BDT con macros (tabla 15 de la nota, technote `cb17bbf`).** Cósmicos solo con T0: datos/MC 1,00 / 1,03 /
  0,92 (+-0,14) a 3/6/7 GeV (la subida de la muestra entera era la vida media de los cósmicos sin T0). Protones: 0,92 / 1,01 /
  1,16; el desacuerdo a 3 y 7 GeV es de **composición**: los piones son ~3 % de los candidatos y ~30 % de los que pasan el
  corte (un pion pasa ~15 veces más que un protón); con `cand_chi2p < 10` (99,4 % protones) 1,07 +- 0,10 / 1,05 +- 0,09 / 1,10
  +- 0,12. El repesado entrada a entrada (`dataMC_bdtcontrol.C`) no señala ninguna variable. Barrido del umbral: pendiente
  suave, 5-10 %. Macros: `run_bdtcontrol_{t0rw,pclean,var2}.sh`, `rq_periods.C`, `stopping_protons_selection.C`, `width_figs.C`.
- **Bandas laterales de B a ciegas** (`measB_data.C` con la corrección nominal de la calorimetría y espectros por categoría y
  traza/cascada; figura `measB_sidebands.C` -> `figs/measB_sidebands_6GeV.{png,pdf}`; logs
  `data/measB_data_6GeV_d01i_hcal_gap10_corr_blind*.log`). Banda 150-190: datos/MC 1,119 +- 0,039; 260-400: 1,040; chi2 85/45
  (99/45 sin la corrección). Eficiencia del BDT datos/MC: 1,02 y 0,97. El exceso viene de antes del BDT (1,09-1,12); el codo, en
  candidatos tipo traza a 150-160 tras el BDT (1,41 +- 0,12, ~2,3 sigma con la estadística del MC); cascadas: iguales tras el
  BDT, +10-19 % antes. Conclusión: compatible con una fluctuación. **Propuesto: ajuste nominal 150-400 y 170-400 como
  sistemático del intervalo.** No se exige traza ni se da `isshower` al BDT (21-49 % de los mu de señal son cascadas y la
  variable está mal modelada); el sistemático de traza/cascada, con los mu del haz de 1 GeV. **Ojo: en la d01i los candidatos
  tipo shower no llevaban la recombinación de datos (abajo): mirar si cambia el exceso de cascadas antes del BDT.**
- **Decisión del usuario: opción B** (corrección en código, pasada d01j, reentrenar el BDT y su gemelo, rehacer la validación,
  congelar y desblindar). Reentrenar es obligado: se corrigió el MC tras ver diferencias en la calorimetría.
- **Corrección del MC en código (`ade78c9`).** `dEdxMCCorrection` reescrita (la vieja, en dE/dx con `dEdxMC_1/2`, no la usaba
  nadie; tablas viejas quitadas): por hit del plano 2, Q = dQdx/C_cal(MC); Q' = r_Q(Q, theta_XZ)·Q·f_traza + N(0, a·min(Q',16));
  dQdx e Integral x Q'/Q (el factor de calibración no cambia); dE/dx = ModBox de la reconstrucción con el campo local +
  `RecombinationDataCorrection::DataRecombination` (la cadena de datos). theta_XZ de la cuerda inicio-fin con SCE. Trazas
  forzadas con su ángulo y el f_traza de la partícula; HitsNoCalo que son hits corregidos de la partícula, el mismo factor;
  el resto de hits sin calorimetría (y los no asociados): solo smearing relativo con la a media (opción ii, **confirmada
  por el usuario el 10-dic** con los hits vecinos, abajo). Semilla por evento y partícula. Tablas: `src/pdCorrections/data/dEdxMC_charge.dat` (`export_rQ_table.C` desde
  `figs_stopping_protons/all_q_b6_2c.root`); **ancla de la MIP PROVISIONAL** (la de las macros, dE/dx 1,00 pasado a carga
  con E fijo): se sustituye por la medida en carga. r_Q no depende del campo (es un cociente de cargas): no se remide.
  Comprobación local (`test_dEdxMCCorrection.C`, 720.000 hits): la cadena del MC cierra exacta (dE/dx guardado =
  ModBox(dQdx/C_cal, E local)); r_Q aplicado exacto; dE/dx frente a la macro 1,0001 (RMS 2,2 %: campo local frente a fijo);
  anchura relativa 5,8/5,5/5,2/5,4/5,5 % frente a 5,7/5,5/5,2/5,5/5,5 % esperado. Ejecutable de xs con la corrección
  (510 eventos de MC local): sin errores nuevos, CPU +3,5 %; medias: trmean -0,3 %, k_dedx -3,3 %, dedx_stop -4,1 %,
  intpeak -4,1 %, qcal_stop/start +-0,01 %, ar/as_charge10 +0,5 %, prange igual.
- **Fallo arreglado en datos (`f49d762`):** `RecombinationDataCorrection` no corregía los hits de la traza forzada: en todas
  las pasadas hasta la d01i, el dE/dx de los candidatos tipo shower en datos era el de la reconstrucción. Ahora sí, con el chi2
  de la traza forzada recalculado (`pdAnaUtils::Chi2PID` sobre un vector de hits). Además, `dataChargeUnits` (encendido en xs y
  pairXS): dQdx de datos x 1,0156e-3/1,038e-3 (lo que en las macros era `ccalUnits`). La tesis no cambia (false y sin trazas
  forzadas). Orden de las correcciones: 0 SCE (datos y MC), 1 `dEdxMCCorrection` (MC), 2 `RecombinationDataCorrection` (datos).
  Las variaciones `RecombinationVariation`/`LifetimeVariation` recalculan el dE/dx del MC con la cadena del MC y deshacen la
  corrección: revisar antes de encenderlas (ahora apagadas).
- **Volcados en FNAL (lanzados por el usuario ~08:01 CST; highlandPD `8a935c9`):** gpvm03 `cos_t0_data_6GeV.root` (`p00`
  entero) y `cos_t0_mc_v100.root` (`dump_stopping_hits.C` sample 1: cósmicos con T0); gpvm04 `around_data_6GeV.root`
  (**acabado** 10:23, 150.000 eventos, 233.000 candidatos, 17,5 M hits; **en local** `data/around_data_6GeV.root`) y
  `around_mc_v100.root` (v100 entero; a las 10:57 seguía, 148 MB). Los de cósmicos guardan el árbol al final (238 bytes hasta
  entonces). Primer vistazo de los hits vecinos con el MC viejo local (510 eventos, no vale para decidir): no asociados
  datos/MC 1,00 (theta < 30) y 0,89 (>= 30); calo de otras partículas 0,98 / 1,07; propios sin calo 0,83 / 0,93.
- **Hits vecinos con toda la estadística (10-dic, 12:40 CST; `around_cmp.C`, log `test/phase2/around_cmp_20261210.log`;
  MC v100 entero, 73.070 eventos, 15,7 M hits, `mc/around_mc_v100.root`).** Mediana de la carga a < 10 cm de la parada, datos/MC
  sin corregir (theta_XZ < 30 / >= 30; todos los candidatos | trmean_body > 3): no asociados 0,965/0,979 | 0,976/0,957; calo
  de otra partícula 1,026/1,026 | 1,050/1,031; sin calo de otra partícula 1,000/1,003 | 1,004/1,016; propios sin calo
  0,975/0,949 | 0,960/0,912; referencia (propios con calo) 1,010/0,968 | 1,045/0,993. El signo cambia con la categoría: una
  escala común no ayuda. **Decisión del usuario: opción (ii), solo smearing** en los hits sin calorimetría; el resto (+-3-5 %,
  hasta -9 % en propios sin calo de protones inclinados) como sistemático de las variables de carga cercana (`ar_charge10`,
  etc.) en la validación del BDT. Solo 6 GeV: no explica `ar_charge10_cal` 1,19-1,23 de protones a 3 GeV.
- **Ancla de la MIP en carga: el volcado de cósmicos con T0 NO VALE (10-dic, 16:47 CST).** `cos_t0_{data_6GeV,mc_v100}.root`
  (`dump_stopping_hits.C` sample 1): 1.281 trazas en datos (`p00`) y 798 en MC, de 32 cm de media y con hits solo hasta ~6 cm
  de la parada; en rr 30-150 cm quedan 37/28 y el ajuste sale absurdo. Causa: el volcado no exige guardado completo
  (`cand_savemode == 2`, que sí exige `cosmic_anchor_t0.C`) y aplica el corte de eje (AxisMin <= 150) de la preselección.
  Arreglo pendiente (no se relanza ahora). Lección: probar en local con pocos ficheros y la macro de después antes de lanzar.
  **Comprobación con la d01i** (`test/phase2/cosmic_anchor_body.C`, `cand_trmean_body` de cósmicos con T0, x < 0; MC
  v100-v105, datos de 6 GeV): datos/MC 1,022 +- 0,010 / 1,012 +- 0,007 / 0,998 +- 0,008 / 0,999 +- 0,010 / 0,953 +- 0,017
  (0-15 ... 60-90 grados), media ponderada **1,004 +- 0,004**. **Decisión del usuario: ancla provisional (dE/dx de la MIP 1,00
  pasado a carga) como nominal de la d01j**; sistemático +-0,7 % y la cola de 60-90 grados (-4,7 %).
- **d01j: `run_d01j.sh` borra los `.root` de los trozos tras un hadd bueno** (cuota de `/exp` 110 GiB, 67 GB usados el 10-dic;
  una pasada son ~23 GB más los trozos).
- **d01j lanzada (10-dic, 17:02 CST)** por el usuario en gpvm01-09 con `51fedf4` (recompilado 17:01), `run_d01j.sh 01..09`
  en tmux `d01j`. Colas: 01 v100, datos 6 GeV p00, v106; 02 v101, p01, v107; 03 v102, p02, v108; 04 v103, datos 7 GeV; 05 v104,
  datos 3 GeV p00; 06 v105, p01; 07 3 GeV v100, p02; 08 7 GeV MC; 09 3 GeV v101, v102, v109.
- **1 GeV (muestras de control):** listas hechas; **23911 = MC v1_01, 23912 = v1_02, 23913 = v1_03** (tarball `368a779a`,
  `FCL_TAG=1GeV`, 10 ficheros por trabajo). v1_00 (97 % en disco), v1_04 (10 %) y datos (20 %) esperan al prestage.
- **C (propuesta del usuario, aparcada hasta desblindar B):** MCS y resolución angular medidas con los mu y protones de 1 GeV
  (`camino_prd.md`, sección 8). Los minitrees de 1 GeV lo permiten (hits 3D de la partícula del haz).

## 11-dic: d01j traída, BDT reentrenado, validación del BDT con la d01j

- **d01j:** 18/21 muestras acabadas sin errores y en local (v106, datos y MC de 7 GeV seguían a las 02:55 CST, 70-92 %).
  Juntados `mc/xs_v100to105d01j.root` (366.460 eventos, mismo orden que la d01h: mismas mitades por paridad),
  `mc/xs_3GeV_v100to102_d01j.root`, `data/xs_data_{3,6}GeV_d01j.root`.
- **BDT reentrenado** (`opt_flat.C` -> `mc/opt_flat_v100to105d01j.root`; `opt_bdt2.C` con las opciones de `opt_bdt_h_cal`):
  `opt_bdt_j_cal` ROC 0,902, B 4,19 % a **0,19**; gemelo `opt_bdt_j_cal_h1` ROC 0,882, 4,41 % a **0,16** (0,18 en la mitad de
  entrenamiento, 4,42 %: curva plana). **Umbrales 0,19 / 0,16 decididos por el usuario.** kfoldRef `xs_v100to105d01j.root`.
- **Validación del BDT** (`run_bdtcontrol_d01j.sh 3 6`, logs `bdtvar_d01j/`; sin corrección en la macro: va en el código).
  Fracción sobre el corte datos/MC (3 / 6 GeV): cósmicos con T0 0,98 +- 0,11 / 0,99 +- 0,09; protones todos 0,99 +- 0,04 /
  1,11 +- 0,04 (composición: piones); protones limpios hseg 1,10 +- 0,10 / 1,01 +- 0,07, chi2p 1,11 +- 0,08 / 1,07 +- 0,07.
  Barrido del umbral: cósmicos con T0 0,9-1,0 en -0,2..0,25; protones limpios suben con el umbral (~0,95 a 0, ~1,0-1,05 a
  0,10-0,15, 1,13-1,23 a 0,20; estadística pequeña por encima). Trazas de las bandas 300-400 sin cortes del haz: eficiencia
  del BDT datos/MC 0,94 +- 0,06.
- **Alcance (usuario, 11-dic): validar el BDT ≠ validar la selección de B.** El déficit de las bandas de B a 300-400 MeV/c
  tras el BDT (trazas 0,77 +- 0,06; d01i 0,89; `data/measB_data_6GeV_d01j_blind.log`) solo aparece con la selección del haz
  de pi: **pendiente de B**, no del BDT. Cascadas antes del BDT: +10-18 %, igual que en la d01i (la recombinación en las trazas
  forzadas no lo cambia). `dataMC_bdtinputs.C` admite SB_PLO/SB_PHI/SB_SHW.
- **Sistemático del BDT (propuesto, "medio bien" para el usuario):** incertidumbre de eps_BDT(datos)/eps_BDT(MC) de la señal
  estimada con las muestras de control limpias (cósmicos con T0: parada y Michel; protones limpios: inicio de la K), ~5-10 %
  dominado por su estadística. **Se afina con las muestras de control de 1 GeV** (mu y protones del haz).
- **7 GeV** (d01j completa en local, 21/21): cósmicos con T0 1,13 +- 0,12, protones 1,09 +- 0,05, limpios hseg 0,90 +- 0,07,
  chi2p 0,98 +- 0,08 (d01i: protones 1,16, limpios 1,10).
- Falta: luego congelar y desblindar B (decisión del usuario).
- **Correcciones d01i -> d01j a nivel de candidato** (`test/phase2/cmp_corr_d01ij.C`, figuras y log en
  `claude/plots/corr_d01ij/`, 6 GeV; medianas). Se aplican donde deben: datos, trazas: dE/dx igual (0,994-1,000); datos,
  cargas calibradas x 0,978 en el inicio (`as_mean5_cal`), pero solo x 0,984-0,990 en `ar_charge10_cal` (por entender);
  datos, cascadas: dedx_stop -2,2 %, intpeak -1,5 % (recombinación en las trazas forzadas); MC: protones trmean -3 %,
  dedx_stop -7 %, k_dedx -4 %; MIP sin cambio (ancla). Cargas de actividad (`as/ar_charge`): solo smearing, por diseño
  (excluyen los hits de calorimetría propios). Datos/MC antes -> después: MIP trmean 1,006 -> 1,003, dedx_stop 1,003 ->
  1,005; protones trmean 0,990 -> 1,020, intpeak 0,992 -> 1,000, **dedx_stop 0,883 -> 0,946 (en el pico de Bragg el MC
  corregido sigue alto, 11,1 frente a 10,5, y es MÁS ANCHO que los datos)**, k_dedx 1,043 -> 1,078 (peor). Protones limpios
  por evento datos/MC 0,78 -> 0,89 (el corte trmean_body > 3 depende del dE/dx). Falta la prueba hit a hit (dE/dx frente a rr
  por theta_XZ) con el MC corregido: necesita un volcado con `dEdxMCCorrection`.
- **Ajustes de las rodajas de r_Q (`plot_rQ_fits.C`, `claude/plots/corr_d01ij/rQ_fits_thetaXZ<ib>.png`, log `rQ_fits.log`).**
  El reajuste reproduce la tabla exacta. Fiables: 15-30 y 30-45 grados en todo rr (salvo 30-45, rr 8-10: ajuste de datos
  fallido, bulto 2 %, chi2 9,7); 0-15 de rr 1,5 a 30 (falla rr 12-15 en datos: bulto 2 %, chi2 14; falta la rodaja rr 4-5,
  sin histograma); 45-60 aceptable (3.000-6.000 hits por rodaja). **No fiables: 60-90 a rr < 6 cm** (400-1.100 hits, bulto
  entre 0 y 68 %, r_Q salta 0,86-0,97). **El punto que se extrapola (rr 1-1,5) es el menos fiable de cada ángulo**: a 0-15
  bulto 29 % en datos frente a 18 % en MC (la MPV de la señal depende de cómo se reparte el bulto); a 60-90, 652/444 hits y
  bulto 61/66 %. Datos más anchos que el MC en todas las rodajas (conocido). A 0-15 la carga de datos está POR ENCIMA del MC
  (r_Q > 1) aunque el dE/dx de datos esté por debajo: la diferencia en dE/dx viene de la conversión carga -> dE/dx
  (recombinación de datos), no solo de la carga.

## 14-dic: reinicio tras el colapso del 11-dic; principio de la corrección de la calorimetría (decisiones del usuario)

- **Lectura de los números (bdtvar_d01j_cmp/ y bdtvar_d01j/, BDT `opt_bdt_j_cal`, 6 GeV):** la fracción sobre el corte
  datos/MC NO empeora con la corrección en las muestras limpias (sin corregir / macro / código): cósmicos con T0 1,01 / 1,01
  / 0,99 (+-0,09); protones hseg 1,05 / 0,99 / 1,01 (+-0,07); chi2p 1,03 / 1,04 / 1,07 (+-0,07); todos los protones (con
  piones) 1,07 / 1,04 / 1,11 (+-0,04). Lo que falla es la corrección (pico de Bragg, k_dedx, punto extrapolado), no el BDT.
- **Principio (acordado):** la moneda común es la carga en electrones, Q = dQdx/C_cal (cada C_cal ancla su MIP: el C_cal
  distinto de datos y MC no es un problema). Al MC no se le cambia R: se trata como generador de carga, se corrige su Q para
  que se parezca a la de datos y datos y MC pasan por la MISMA conversión (la de datos: ModBox de la reconstrucción con el
  campo local + recombinación de datos). Si la carga casa hit a hit, todas las variables de dE/dx casan por construcción;
  un error en R_datos mueve igual datos y MC. (Así ya está diseñada la d01j; la duda es la ejecución.)
- **El rango residual solo para MEDIR el mapa, nunca para aplicarlo** (usuario: el rr solo vale para partículas que paran).
  El mapa se aplica con propiedades locales del hit (Q, theta_XZ; quizá x, ángulo con el campo). Hipótesis a comprobar: la
  diferencia datos/MC de un hit no depende de la historia de la partícula -> rodajas de rr distintas a la misma Q deben dar
  el mismo factor, y la MIP de cósmicos caer en la misma curva; muestras que no paran: media truncada datos/MC.
- **Reparto (decisión del usuario):** la corrección de carga tiene que cerrar del todo en los hits de traza: `dedx_stop`,
  `intpeak`, `k_dedx` (y el inicio de la K). La actividad (`as_mean5_cal`, `ar_charge10_cal`: hits de otros objetos y no
  asociados, sobre todo el Michel; solo smearing en no asociados) y `cnn_michel` NO se fuerzan con la corrección: se miden
  con muestras de control (Michel de cósmicos con T0, inicio de protones limpios) y lo que no cierre va al sistemático del
  BDT. Recuentos (`k_n`, `michel_own`, `nmich10`) y `cosbeam` no dependen de la calorimetría.
- **Forma de trabajar (usuario): un frente cada vez.** Primero, y solo, la corrección del dQdx y del dE/dx: revisión del
  código (`dEdxMCCorrection`, tabla, cadena de datos) y después validación jerárquica (i) carga hit a hit por rr y
  theta_XZ, posición y anchura; (ii) solo si (i) cierra, variables derivadas. Comprobación de cimientos: MC sin corregir
  frente a Bethe-Bloch por rr.
- **Revisión del código de la corrección (14-dic).** Bien: (1) conversión carga -> dE/dx: MC = ModBox 0,93/0,212 con el
  campo local + `DataRecombination`; datos = dE/dx de la reconstrucción (misma ModBox, campo local) + `DataRecombination`;
  cerrada hit a hit el 9-dic (dispersión 8e-5). (2) C_old/C_new multiplica a la exponencial (forma de la nota de la tesis):
  igual en datos y MC, no toca el acuerdo. (3) `dQdx` e `Integral` se escalan igual (el factor de calibración local no se
  mueve en el MC). (4) Ángulo: medido con la dirección de trazas rectas (hseg < 10), aplicado con inicio-fin: compatible.
  **Problemas:** (a) la tabla es el cociente de MPV de Landau por rodaja frente a la MPV del MC, aplicada en la Q de cada hit;
  fuera de [MIP, Q de rr 1-1,5] es constante: **los hits de rr < 1 cm (Q > ~25) no están medidos** (0-15 grados: r = 1,011
  fijo). (b) **Cierre dentro de la macro (logs del 9-dic, 0-15 grados): en CARGA cierra** (`all_q_ss`: MPV +-0,3 %, FWHM
  1,005-1,013 en todo rr >= 1); **en dE/dx, con los mismos hits, no** (`all_e_qcorr_ss`: MPV de Landau 0,975-0,99 y pico
  0,99-0,995 en rr 1,5-15, FWHM datos/MC 1,04-1,10; cierra a rr > 15). Interpretación (por comprobar): casan posición y
  anchura de la carga pero no la FORMA (sigma de Landau de datos 2-3 veces la del MC; el smearing añade una gaussiana); la
  conversión carga -> dE/dx es convexa (exponencial) y amplifica la cola alta. Igualar MPV y FWHM en carga no basta: hay
  que igualar la distribución entera (cuantiles). (c) `dedx_stop` = MEDIA del dE/dx a rr < 5 cm (`EndsdEdx`), con los
  hits de rr < 1 y sensible a la cola: puede explicar que a nivel de candidato falle más (MC 11,1 frente a 10,5) que por
  rodajas (1-2 %). (La macro usa E = 0,525 fijo, no la librería: el volcado de FNAL con `applyMCCorr` es la prueba final.)
- **Diagnóstico sin ajustes (14-dic; `calib_flat.C` -> `claude/files/minitrees/calib/flat.root`, misma selección que la
  medida: 73.594 / 43.199 trazas; `calib_quant.C`, log `calib/quant_nom.log`).** (1) **Saturación de la carga de datos en el
  pico de Bragg**: la mediana de Q de datos se queda en ~25 x 10^4 e/cm de rr 1,5 a 0,5 cm a todos los ángulos (por cm, no
  por hit: no es saturación de amplitud), el MC sigue subiendo a ~28; datos/MC 0,90-0,92 a rr < 1 cm, también en el último
  hit (pitch igual en datos y MC, +0,5 %; hits por traza iguales). Frente a Bethe-Bloch por rango: **el MC con su cadena
  reproduce la teoría en todo rr; los datos con la cadena de datos la reproducen de rr 1,75 a 25 cm al 1 % y se quedan en ~15
  MeV/cm por encima de ~14** (teoría 16-21). La tabla de la d01j es constante por encima de Q ~25: de ahí el pico de Bragg
  del MC alto (dedx_stop, k_dedx). (2) **Por debajo, el factor medido = cociente de recombinación datos/simulación**
  calculado (1,021 a Q 11 -> 1,042 a Q 22; medido 1,018-1,05 a 0-15 grados) más un término de detector con el ángulo.
  (3) **No es función de la Q del hit** (pares de cuantiles: a la misma Q del MC el cociente depende de la rodaja): la
  saturación depende de la densidad local; argumento nuevo X = mediana de la Q del hit y de +-2 vecinos. (4) Los datos son
  más anchos con un "hombro" alto (p90-p95 de Q/mediana +3-7 %) y ~0,5 % más hits extremos (Q > 35) cerca de la parada.
- **Modelos ajustados (`calib_fit.C`, cuantiles 10-95 % de todas las rodajas; parámetros en `calib/fitm<m>_ib<ib>_par.txt`):**
  modelo 1 = Rrec(X) (c0 + c1 (X - X_MIP)) x Sat(X') con Sat = (1 + (X'/Q_s)^n)^(-1/n) y escala del smearing por hit;
  modelo 2 = modelo 1 + fluctuación asimétrica (semi-normal) y la media del dE/dx en el chi2. c0 = 1,000 en todos los
  intervalos: el ancla de la MIP decidida coincide con la recombinación pura. Q_s ~ 22-26 (tope duro a 0-30 grados, suave a
  ángulos grandes). Probados y descartados: nodos libres (pico artificial), cola de Landau (el ajuste la deja en 0),
  saturación solo del núcleo (peor). Figuras para elegir: `claude/plots/calib_models/` (`calib_plots.C`).
- **Decisión del usuario (14-dic): modelo 2 nominal** (modelo 1 = variación para el sistemático). Tabla nueva por defecto
  `src/pdCorrections/data/dEdxMC_charge.dat` (`MODEL 2`, parámetros de `calib/fitm2_ib*_par.txt`); la de la d01j guardada en
  `dEdxMC_charge_d01j.dat`. **Prueba local de la librería** (`calib_libtest.C`, 50 minitrees de `around_mc.txt`, volcados sin
  corregir / nominal / tabla determinista sin fluctuaciones): factor por hit = macro con desviación máxima 2e-6 en las 1.005
  trazas con hits; dE/dx con el campo local frente a E fijo: mediana 1,000, p16-p84 +-0,4 %; cuantiles por rodaja
  librería/macro dentro de la estadística (media de medias 0,9985-1,0031 con cuatro semillas). Ojo: varios
  `run_dump_stopping_hits.C` a la vez compilan el mismo .so de ACLiC y se rompen: compilar una vez antes.
- **`dedx_stop` (media del dE/dx a rr < 5 cm) con el modelo 2 (`calib_dedxstop.C`, logs `calib/dedxstop_b{0,1}.log`):**
  mediana MC/datos +2 a +4 % (S_lo, rr < 1,5: +3-5 %; S_hi, rr 1,5-5: +1-2 %); anchura igual a 0-30 grados y **10-15 % más
  estrecha en el MC a 30-90**. Las anchuras de cada zona por separado casan: lo que falta es la **correlación entre la zona
  topada y el resto de la traza**: corr(S_lo, S_hi) datos 0,25-0,30, MC sin corregir 0,21-0,30, modelo 2 0,13-0,20 y ~0 a
  45-90. La culpa es de la saturación con la densidad local X (sin ella la correlación vuelve a 0,25-0,31; con la Q del propio
  hit se pasa, 0,39-0,47): en datos el tope varía de traza a traza. El tope de datos no depende de la deriva (24,7-24,8 de
  |x| 0 a 160 cm). Con +-1 vecino (`calib/fitm2nw1_*`): correlación más cerca de datos y anchura algo mejor a 30-45, pero chi2
  de los cuantiles por hit el doble y S_lo peor: se queda +-2 (nominal), +-1 como variación. Además, la anchura de la escala
  por traza en el cuerpo (mediana de Q a rr 5-30) sale 12-14 % mayor en el MC a 0-30 grados: TRKSMEAR (4,7 / 4,3 %) quizá
  grande; **pendiente**: volver a medirlo con la covarianza de las dos mitades sobre el MC del modelo 2 y reajustar k_hit, t_L.
- **Cada periodo con su calibración (decisión del usuario, 14-dic).** Árboles planos de 3 y 7 GeV (`calib/flat_{3,7}GeV.root`,
  datos d01i frente al MC de 6 GeV; 50.879 y 47.073 trazas) y `calib_period.C` (datos / MC con el modelo 2, mediana de Q en
  cuerpo, subida de Bragg y zona topada, por ángulo, |x| y run): **3 GeV = 6 GeV** (0,996 / 1,001 / 0,982); **7 GeV +2 % y
  variable con el run (0,991 en 5204 a 1,077 en 5152) y con la deriva** (5146, 5152, 5181-5203: hasta +12 % junto al cátodo,
  ~1,0 junto al ánodo: vida media mal corregida en esos runs); la zona topada se mueve con el cuerpo: es la calibración de los
  datos, no el MC. Los cósmicos con T0 del 9-dic (0,970 / 1,007 / 1,059) no casan con esto a 3 GeV: miden otra región del
  detector; **pendiente** mirarlo al validar con cósmicos.
  **Corrección en los datos** (`calib_runscale.C` -> `src/pdCorrections/data/dataChargeScale.dat`, 43 runs): por run,
  s = exp(a + b max(D, Dmin)), D = (358 - |x|)/358, referida a los datos de 6 GeV juntos; Dmin = el extremo medido (los protones
  no llegan a |x| > ~200: no se extrapola). `RecombinationDataCorrection` divide dQdx e Integral por s(x del hit) y rehace el
  dE/dx ((alpha + beta' dEdx)^(1/s) - alpha)/beta' antes de la recombinación; HitsNoCalo: el factor del mismo hit con
  calorimetría o la escala en la x mediana de su partícula; no asociados y partículas sin calorimetría: la del extremo de la
  partícula del haz (x por PeakTime probada y descartada: rms 40 cm, `xtime_check.C`). Parámetro `ApplyDataChargeScale = 1` en
  xs y pairXS. Cierre: 7 GeV queda como 6 GeV en las tres zonas, por ángulo, por |x| y por run (cuerpo 0,986-0,999; la subida
  y la zona topada, independientes del ajuste, también). Prueba en el código (tabla de prueba con la escala de 5146 en el run
  5770): dQdx e Integral = 1/s(x) a 1e-7, dE/dx coherente con la cadena de datos, actividad escalada. Run 5792 (3 GeV, 505
  sucesos) fuera de la tabla: s = 1.
- **TRKSMEAR revisado (`calib_trksmear.C`):** la covarianza de las dos mitades no es robusta (la dominan trazas atípicas que
  la saturación del modelo aplasta); con medianas de cada mitad y anchuras 16-84 % (var(suma/2) - var(dif/2)), el modelo sin
  smearing por traza = MC sin corregir (como debe) y la escala coherente de los datos pide **por periodo** 1,6-3,2 % (3 GeV),
  1,8-2,8 % (6 GeV), 3,3-4,0 % (7 GeV, ya con la escala por run): la tabla de la d01j (4,7 / 4,3 / 3,6 %) era grande. Respuesta
  ~1,2 veces la cuadratura (iterado y comprobado: m2 = datos a <= 4 % de la anchura en los 15 casos). `TRKSMEARP <p>` en la
  tabla, elegido por `NominalBeamMom` (otros momentos: el de 6 GeV). **Modelo 2 reajustado** (`calib/fitm2t_*`, con el
  smearing nuevo y la escala de datos; chi2 igual que antes). Tabla final en `dEdxMC_charge.dat`; librería = macro (2e-6).
  Figuras finales por periodo: `claude/plots/calib_final/p{3,6,7}GeV_*`. Residuos para el sistemático: dedx_stop mediana MC
  +3 %, media +0-3 % (-4 % a 60-90 grados), correlación zona topada / resto (ver arriba).
- **d01k preparada, no lanzada** (`test/phase2/run_d01k.sh`, mismas colas que la d01j, comprueba parámetros y tablas; ensayo
  local del ejecutable en 10 minitrees de MC y 4 de datos sin errores, ~2 s por minitree de MC). Hay que repetir también datos.
- **Modo de 1 GeV (14-dic, `d321c47`):** con `NominalBeamMom` < 1,5 GeV/c el p de rango de mu del candidato llega a 1500 MeV/c
  (`EventContext::pMax`, `muCandUtils::kPMax1GeV`); a 3, 6 y 7 GeV no cambia nada. MC v1_01 (30 minitrees, 144 sucesos): 11 de
  14 mu del haz son candidatos (9 con p de rango > 600); los 3 restantes no tienen la traza del haz en el TPC (fin en z = 0).
  El p de rango de los mu del haz sale ~630-840 MeV/c con p true 0,8-1,0 GeV/c: trazas del haz partidas (la parada puede ser
  de una hija). Datos (minitree de prueba del 10-dic, run de 1 GeV): 17 candidatos primarios en 27 sucesos, sin errores.
  **Pendiente para validar con 1 GeV:** (1) los runs de 1 GeV no están en `dataChargeScale.dat` (s = 1): medir su escala con
  los protones del haz que paran (muestra limpia por TOF); (2) `TRKSMEARP` sin 1 GeV (usa el de 6 GeV); (3) selección de los
  mu del haz en datos sin la BI (a 1 GeV no separa mu de pi): p de rango frente al momento del haz, en estudio.
- **Cadena tras la pasada (`test/phase2/after_pass.sh fetch|merge|train|validate`, 14-dic):** trae de FNAL lo que tiene el
  hadd bien hecho (solo lectura), junta como la d01j, entrena `opt_bdt_<x>_cal` y `_h1` con las opciones de la d01j
  (ensayado con la d01j: 0,19 / 0,16, 4,19 / 4,41 %, idéntico; 4 min) y valida con `run_bdtcontrol_pass.sh` (antes
  `run_bdtcontrol_d01j.sh`, ahora con PASS, BDT, T1, T2).
- **Validación con 1 GeV preparada (14-dic):** `dataMC_bdtcontrol.C` con `beamMode = 1` (último argumento): muestra 0 = partícula
  del haz que para con r = p de rango / p de la BI > 0,5 (MC v1_01, 400 minitrees: 119, mu 70 %, pi 30 %: la BI no separa mu
  de pi a 1 GeV y beam_species del MC es siempre 2; pi+ -> mu+ a 4 mm da la misma parada y Michel), muestra 1 = protones del
  haz (r < 0,45, sin hijas, trmean_body > 3: 351, p 99,4 %). **Escala de la carga de los runs de 1 GeV:** volcado de la
  partícula del haz (`run_dump_stopping_hits.C` sample 3, applyMCCorr 0, sin tabla, como los del 9-dic), `calib_flat.C` con
  facesStartMin -1e9 -> `calib/flat_1GeV.root`; `calib_mcbias.C` (sesgo de muestra en MC: 0,972 +- 0,003 con 400 minitrees)
  y `calib_runscale.C` con los cuatro planos y `lnBias = "0,0,0,<ln del MC>"`. Orden cuando acaben 24053-24055: collect ->
  volcados de 1 GeV en FNAL (datos y MC) -> tabla con los runs de 1 GeV (y TRKSMEARP 1 con `calib_trksmear.C`) -> pasada xs
  de 1 GeV (datos y MC, código con la tabla nueva) -> validación con beamMode = 1.
- **d01k LANZADA (14-dic, 08:31 CST)** en gpvm01-09 con `run_d01k.sh` (highlandPD `8c61dde`, compilado 08:21 CST; logs
  `d01k_gpvmNN.log` con "empieza", "acaba" y "trozos de X borrados" = hadd bueno). Los logs muestran el modelo 2 con 3 periodos
  y la escala de datos de 43 runs. Estado a las 10:32 CST: acabados v102 (09:14; 174.456.545 bytes, d01j 174.440.703), v101
  (10:17) y v105 (10:19); siguen v100, v103, v104, 3 GeV v100 y v101, 7 GeV MC (27.284 minitrees, gpvm08, el más lento:
  E/S, 18 % de CPU) y datos 6 GeV p01/p02 y 3 GeV p01. Carga de las máquinas (10:20 CST): 3 procesos nuestros por máquina,
  <= 2,4 núcleos de 8 y ~4-5 GB de 23; las cargas altas de gpvm05/06/08/09 (10-20) son sobre todo de otros usuarios. Si la
  gpvm08 apenas avanza, opción (decisión del usuario): pasar el MC de 7 GeV a una máquina libre.
  **Al acabar:** `PASS=d01k test/phase2/after_pass.sh fetch` (repetible; en `claude/files/minitrees`), `merge`, `train`; el
  usuario elige los umbrales; `PASS=d01k T1=.. T2=.. after_pass.sh validate`.
- **1 GeV (14-dic):** 23911-23913 (v1_01, v1_02, v1_03) recogidos en `pdsp/mc/20261211_1GeV_0{1,2,3}`; lanzados por el usuario
  24053 (MC v1_00, 503 trabajos), 24054 (v1_04, 608) y 24055 (datos, 1.002 trabajos, 10.013 ficheros), `FILES_PER_JOB=10
  FCL_TAG=1GeV SITES=US_FNAL-FermiGrid`. Al acabar: collect y summarize de los seis, listas en FNAL, y el orden de arriba
  (volcados sample 3 -> tabla -> pasada xs de 1 GeV -> validación beamMode = 1 -> persistent). Los volcados necesitan el push
  de `d1a6234` y siguientes.
- **Objetivo del usuario para esta semana: validar el BDT de la d01k y desblindear B** (decisión final suya). Pregunta abierta
  al usuario: si la validación de 1 GeV se retrasa, ¿desblindar con 3/6/7 GeV y el sistemático, o esperar a 1 GeV?
- **d01k en justIN (workflow 24071, 14-dic):** 700/700 trozos, 138.408 minitrees, badopen 0; traída por `/exp/dune/data` +
  rsync; juntada (`after_pass.sh merge`). **Validación de la corrección a nivel de candidato** (`cmp_corr_pass.C`, logs y
  figuras en `claude/plots/corr_d01k/c{6ik,6jk,3jk,7jk}`; medianas datos/MC, error estadístico <= 0,2 % en protones):
  protones limpios: trmean_body 0,999 / 1,002 / 1,004 (6/3/7 GeV; antes 0,990 d01i, 1,019/1,051 d01j) **cierra**; intpeak
  0,985 / 0,990 / 0,992; **dedx_stop 0,968 / 0,965 / 0,981** (d01i 0,883, d01j 0,945): MC aún +2-3,5 % en el pico de Bragg,
  anchura ya bien (1,03/1,04/1,00; d01j 0,83); **k_dedx 1,063 / 1,100 / 1,084: NO cierra** (d01i 1,043: peor que sin
  corregir) y datos 20-25 % más anchos que el MC. Cósmicos con T0: trmean_body 1,007 / 1,008 / 1,022, dedx_stop 0,992 / 0,990 /
  1,028, ar_charge10_cal 0,996 / 0,993 / 1,002 (cierra), **as_mean5_cal 0,933 / 0,911 / 0,934** (protones 1,032 / 1,040 /
  1,067: signo opuesto, actividad del inicio, no se fuerza: va al sistemático del BDT por muestras de control). 7 GeV:
  cósmicos +2-4 % en dE/dx (la escala por run viene de protones en otra región). Pendiente (usuario): decidir el sistemático
  por variable y qué hacer con k_dedx.
- **Por qué k_dedx empeora con la d01k (14-dic, `kdtail.C`, 6 GeV, protones limpios, fracción de k_dedx > 15 MeV/cm):**
  datos 17,6 % (trazas), MC d01i 17,2 %, d01j 15,8 %, **d01k 5,5 %**; igual con partículas largas que SALEN del vértice
  (L > 20: datos 16,8, MC i 16,1, k 5,2: no hay pico de Bragg en su inicio) y en cósmicos con T0 (7,4 / 7,8 / 2,2). El MC
  sin corregir ya reproducía la cola: **la saturación del modelo 2 (función de la carga del hit y sus vecinos) recorta en el
  MC hits de carga alta que en datos NO se saturan** (solapes en el vértice). En datos el tope solo aparece en el pico de
  Bragg de partículas que paran: depende de la densidad de ionización de UNA partícula, no de la carga recogida. La
  construcción cierra solo en la población con la que se ajustó (protones aislados que paran, sin nada en la parada). Además,
  en esta muestra k_dedx mide la actividad del vértice de la interacción: el pico de MIP sale datos/MC 0,8 igual en d01i y
  d01k (composición, modelo hadrónico; no es calibración). Opciones para el usuario en la conversación del 14-dic.
- **Solo recombinación de datos (datos d01i + MC sin corregir d01h/d01i) frente a la d01k, 3/6/7 GeV** (`cmp_corr_pass.C`,
  logs `claude/plots/corr_d01k/c{3hk,6ik,7hk}`). OJO: las cargas `_cal` de los datos d01i están en ADC de datos; para comparar
  hay que multiplicarlas por 0,978 (las de la d01j/k ya van en unidades del MC). Protones: trmean_body 0,989/0,990/1,017 ->
  1,002/0,999/1,004; dedx_stop 0,883/0,883/0,924 -> 0,965/0,968/0,981; k_dedx 1,065/1,043/1,124 -> 1,100/1,063/1,084;
  intpeak 0,993/0,992/1,034 -> 0,990/0,985/0,992; as_mean5_cal (x0,978) 1,007/1,011/1,079 -> 1,040/1,032/1,067. A 7 GeV la
  d01k mejora todo (escala por run de los datos); a 3 y 6 solo mejora el pico de Bragg y empeoran k_dedx y as_mean5_cal de
  protones. Cósmicos a 6 GeV con las unidades arregladas: as_mean5_cal 0,940 -> 0,933, ar_charge10_cal 0,999 -> 0,996: NO
  empeoran (era un artefacto de unidades).
- **Prueba directa, candidato a candidato (`kd_matched.C`, MC v100-v105 d01i -> d01k, mismos eventos, 74.118 protones):** la
  corrección multiplica k_dedx por 1,00 hasta 6 MeV/cm, 0,95 a 8-10, 0,85 a 12-15, 0,71 a 15-20 y **0,46 por encima de 20**,
  igual en partículas largas que salen del vértice (sin Bragg allí); as_mean5_cal alto x 0,97-0,99. Los datos tienen la
  misma cola que el MC sin corregir: **el modelo 2 satura en el MC hits que en datos no se saturan**. El ajuste solo vio carga
  alta en el pico de Bragg de protones aislados, y la saturación como función de la carga (hit y vecinos) no distingue eso de
  un solape en el vértice.
- **Último intento (decisión del usuario, 14-dic): saturación según la ionización verdadera.** Verdad disponible
  (`truth_coverage.C`, `truth_gate.C`, 50 minitrees): el `TrueID` del hit falta a menudo (45 % de hits con Q > 25 sin
  partícula true guardada), pero la verdad de la partícula RECO (`TrueObject`) está siempre. Puerta: Sat solo si su partícula
  true para (MomentumEnd < 0,2 GeV) y el hit está a < 5 cm (posición con SCE) de su final true; distancia hit-final true en el
  pico de Bragg: mediana 1,5 cm, p75 2,2. Hits de carga alta del inicio de trazas largas de la beam slice (solapes del
  vértice): pasan el 4 %. Implementado: línea `TRUESAT 0.2 5` en `dEdxMC_charge.dat` (`dEdxMCCorrection::SatGate`; sin la
  línea, como antes). Prueba local (50 minitrees de MC, `kd_matched.C` base -> TRUESAT, 93 protones limpios): dedx_stop
  idéntico (1,000 en todos los intervalos: el pico de Bragg de la calibración sigue saturado) y k_dedx alto recuperado (x1,4-1,7,
  la inversa de lo que quitaba). Siguiente: pasada d01l SOLO de MC en justIN (los datos no cambian: d01k) y `cmp_corr_pass.C`.

## 15-dic: d01l (MC con TRUESAT, justIN 24099)

- 650/650 trozos, badopen 0; traída por `/exp/dune/data` + rsync; juntada (`fetch_ana.sh` con NOFETCH, `after_pass.sh merge`;
  solo MC: los datos son los d01k). Tamaños como la d01k.
- **`cmp_corr_pass.C` MC d01k -> d01l frente a datos d01k** (`claude/plots/corr_d01l/c{6,3,7}kl`), medianas datos/MC, 6/3/7 GeV.
  Protones limpios: **k_dedx 1,063/1,100/1,084 -> 1,051/1,079/1,078** (sin corregir d01i: 1,043/1,065/1,124); **anchura de
  k_dedx datos/MC 1,25/1,20/1,25 -> 0,97/0,97/0,95** (la cola vuelve: lo que quería arreglar TRUESAT); dedx_stop 0,968/0,965/
  0,981 -> 0,964/0,963/0,976 (anchura 1,03/1,04/1,00 -> 0,98/1,00/0,95); trmean_body ~1,00 sin cambio; **as_mean5_cal
  1,032/1,040/1,067 -> 1,005/1,000/1,044**. Cósmicos con T0 y cascadas: sin cambios apreciables (intpeak de cascadas -1,5 %).
  La mediana del MC de k_dedx casi no se mueve (5,04 -> 5,09 a 6 GeV): el desacuerdo que queda está en el grueso, no en la
  cola (composición del vértice: el pico de MIP ya salía 0,8 en d01i y d01k).
  Criterio del usuario (k_dedx <= ~1,04-1,06 y dedx_stop ~0,97): cumple a 6 GeV, no del todo a 3 y 7 (1,08). Decisión: usuario.
- **BDT reentrenado con la d01l** (`after_pass.sh train`, 90 min, casi todo `opt_flat`): `opt_bdt_l_cal` error de B (mitad 1)
  4,15 % a 0,23 (4,22 % a 0,20), gemelo `_h1` 4,29 % a 0,20; d01j 4,19 / 4,41 %. **Umbrales (usuario): 0,23 / 0,20.**
- **Validación d01l** (`bdtvar_d01l/`, datos = d01k enlazados como `data/xs_data_{3,6,7}GeV_d01l.root`), fracción sobre el
  corte datos/MC, 3/6/7 GeV (d01j entre paréntesis): cósmicos con T0 0,83+-0,15 / 1,00+-0,14 / 0,89+-0,15 (0,98/0,99/1,13);
  protones secundarios que paran 0,96+-0,05 / 1,02+-0,05 / 1,06+-0,07 (0,99/1,11/1,09); limpios hseg 1,03+-0,13 /
  1,29+-0,15 / 0,84+-0,11 (1,10/1,01/0,90); limpios chi2p 0,99+-0,11 / 1,03+-0,10 / 0,98+-0,12 (1,11/1,07/0,98). Cósmicos
  sin T0 1,12/1,15/1,20 (sin cambio; no valen para la calorimetría). Con el umbral más alto hay ~2,4 veces menos candidatos
  (error mayor). Todo compatible con 1 (hseg a 6 GeV a 1,9 sigma, chi2p de la misma región 1,03). Los cósmicos con T0 usan
  el mismo MC de 6 GeV en los tres periodos (correlados).
- **¿Mejora la corrección el BDT? Prueba limpia (15-dic, `bdtvar_d01l_mcsincorr/`):** mismo BDT (`opt_bdt_l_cal` 0,23 /
  0,20), mismos datos (d01k), solo cambia el MC: sin corregir (d01i a 6 GeV, d01h a 3 y 7; enlaces `*_d01u.root`) frente a
  d01l. Fracción sobre el corte datos/MC, 3/6/7 GeV, sin corregir -> corregido: protones secundarios 1,00/1,13/1,23 ->
  0,96/1,02/1,06; limpios chi2p 1,10/1,37/1,31 -> 0,99/1,03/0,98; limpios hseg 1,20/1,45/1,08 -> 1,03/1,29/0,84; cósmicos
  con T0 0,82/0,99/0,89 -> 0,83/1,00/0,89 (sin cambio: MIP, ancla 1,00); cósmicos sin T0 1,12/1,15/1,19 sin cambio. Mismos
  eventos de MC: el desplazamiento (p. ej. fracción del MC de protones a 6 GeV 0,00353 -> 0,00391) es mucho más
  significativo que los errores independientes. **Sí: la corrección lleva al MC a los datos en las variables de dE/dx alto
  (protones), y no toca la parada de MIP.**
- **Pasos previos al desblindeo (15-dic, decisión del usuario: (1) y (2)).**
  (1) Cósmicos con T0 con TODO el MC de la d01l (`run_cosT0_allmc.sh`, `bdtvar_d01l_cosall/`; cada periodo con su MC, 6 GeV
  con v100-v109): 0,84+-0,16 / 1,02+-0,13 / 1,06+-0,20 (3/6/7 GeV); **juntos 0,938+-0,086** (MC 312, datos 193 sobre el
  corte: ahora limitan los datos). Barrido del umbral plano 0,89-0,93 desde -0,20 (0,933+-0,004) hasta 0,25: deficit de ~7 %
  que no es de la cola. Variables: Michel en datos/MC 0,82 (cnn_michel), 0,81 (michel_own), 0,88 (nmich10) en toda la muestra;
  repesar michel_own lleva la fracción a 1,15: el modelado del Michel lo mueve.
  (2) `measB_mock` d01l (`mc/measB_mock_d01l_picut1.log`, BDT l 0,23/0,20, PD = v106-v109 d01l): N_K 478,7+-42,8 (true 527,
  -9,2 %); nivel reconstruido PD/MC 0,916+-0,091 (verdad 1,008): -1,0 sigma; pulls media -0,22/+0,40, anchura 1,10/1,05; sin
  plantilla -26,6 % (plantilla/bandas 1,24, 1,6 sigma). `measB_data` a ciegas (`data/measB_data_{3,6,7}GeV_d01l_blind.log`,
  datos d01k, MC d01l del periodo), haz pi, bandas tras el BDT 150-190 / 260-400 (300-400): 3 GeV 1,02+-0,04 / 1,02+-0,05
  (0,94); **6 GeV 1,17+-0,04 / 1,05+-0,05 (0,92+-0,06; d01j 1,11 / 0,93 (0,86))**; **7 GeV 1,30+-0,05 / 0,98+-0,06 (1,12)**.
  El déficit de 300-400 desaparece; aparece una tendencia en la banda baja tras el BDT (1,02 -> 1,17 -> 1,30) que antes del
  BDT no está (1,15 / 1,10 / 1,13): eficiencia del BDT datos/MC en 150-190 0,89 / 1,07 / 1,15. chi2 del ajuste 116/98/87
  para 45. Haz K a 6 GeV: ajuste sin converger.
- **Banda 150-190 tras el BDT (15-dic).** Composición del MC tras el BDT (espectros de `measB_data`, haz pi): pi 77 %, e/gamma
  9 %, p 5-6 %, otros mu 3-4 %, señal 2 % (antes del BDT: pi 41 %, p 25 %, e/gamma 30 %): tras el BDT la banda es una muestra
  de pi+ que paran (pi -> mu -> e). Haz pi con calidad, datos/MC por partícula del haz, antes -> después del BDT: 3 GeV
  1,146 -> 1,023 (trazas 1,04, cascadas 0,94); 6 GeV 1,103 -> 1,170 (1,18 / 1,16); 7 GeV 1,129 -> 1,298 (1,25 / 1,58).
  Sin cortes del haz (`dataMC_bdtinputs.C`, SB_PLO 150, SB_PHI 190, `bdtin_sb150_d01l/`), candidatos por evento datos/MC
  antes -> después: 0,93 -> 0,88 / 1,05 -> 1,17 / 1,24 -> 1,24 (eficiencia del BDT datos/MC 0,95 / 1,11 / 1,00: sin
  tendencia). Entradas sobre el corte: as_mean5_cal 0,98-1,01, dedx_stop 0,97-0,99, Michel 0,94-1,05 (bien); **k_n 1,13 /
  1,03 / 0,87** y cosbeam 0,76 / 0,81 / 1,02, k_dedx 1,05 / 0,94 / 0,94. Lectura: la tendencia aparece solo con la selección
  del haz y en una banda dominada por pi que paran: rendimiento de pi (modelo hadrónico, cambia con el momento) más que
  eficiencia del BDT; el ajuste deja libre la normalización del fondo por periodo. Propuesto: inyectar en los pseudo-datos
  +-30 % de pi (categoría 2) y medir el cambio de N_K.
- **Prueba del fondo de pi en los pseudo-datos (15-dic, `MEASB_PDCATW=211:<w>` en `measB_mock.C`, cuentas enteras por
  candidato con semilla fija; logs `mc/measB_mock_d01l_picut1_pi{0.7,1.3}.log`):** candidatos de fondo con pi true (sin los
  de K -> pi pi0) 1.149 -> 802 / 1.479. N_K 478,7 (nominal) -> 501,0 (x0,7, +4,7 %) / 481,3 (x1,3, +0,5 %), error 40-46
  (9 %): el ajuste absorbe +-30 % de pi (cambio < 5 %, no monótono: fluctuación de los candidatos quitados). chi2 del ajuste
  99 / 117 / 154 para 45: los chi2 de los datos (87-116) son los de los pseudo-datos nominales (117): no indican un problema
  de los datos. Sin plantilla: -17 / -27 / -30 %.
- **¿Triggers o BI detrás de la banda 150-190? (15-dic, composición por run de los datos d01k):** `beam_trigger` = 12 en
  TODOS los eventos de 3, 6 y 7 GeV: no hay información del tipo de trigger que filtrar. El 5815 (7 GeV, trigger de todas
  las partículas según la hoja) tiene la misma composición de la BI que el resto (e/mu/pi 0,83, K 0,06, p 0,11) y es el
  3,6 % de los eventos de 7 GeV. A 6 y 7 GeV los Cherenkov no separan e de pi (los dos disparan); a 3 GeV sí (baja 1 = e),
  pero el código de especie los junta (especie 0 = 0,80, especie 3 = p/K 0,20). Lectura: una fuga de e cambiaría la
  normalización antes y después del BDT por igual; las trazas antes del BDT están planas (1,10 / 1,06 / 1,09) y después no
  (1,04 / 1,18 / 1,25): es eficiencia del BDT sobre trazas de la banda (pi que paran), no composición del haz. Aparte: 6 GeV
  5758-5760 sin Cherenkov (162.192 eventos, 25 %, fuera de B; conocido); 7 GeV 5146 con calidad del haz 4 % (19.718).
- **Hoja de runs (enlace del usuario, 15-dic):** https://docs.google.com/spreadsheets/d/1O4o9_q8F-KynQltKDAfmco3e_s1eKItFkzZ4-g_Vls0
  (se lee como CSV con `/export?format=csv&gid=0`). Comentarios de nuestros runs: **5181 "First beam run with
  np04_WibsReal_Ssps_BeamTrig_00023"** (7 GeV: 5141-5174 con la configuración anterior, ~295.000 triggers); 5778 (3 GeV) "Half
  cosmics"; 6 GeV con RCE perdidos: 5759 (cob3 rce4, APA 2, y dos picos de corriente del HV), 5769 (cob4 rce4, APA 1), 5771
  (cob5 rce8, APA 4), 5774 (cob8 rce8); 5775 errores del SSP503; 5146 con el cátodo a 160 kV (resto 180). "electron
  contamination" solo en 5216-5244 (no nuestros).
- **7 GeV por configuración del trigger (`data/runsplit/`, `measB_data` a ciegas, haz pi):** banda 150-190 tras el BDT
  5141-5174 1,254 +- 0,061 (antes del BDT 1,130), 5181-5815 1,435 +- 0,113 (antes 1,129); 260-400: 0,956 / 0,893.
  Compatibles (1,4 sigma) y los dos altos: la configuración del trigger no explica la banda.
- **B DESBLINDADA (15-dic, usuario; configuración de `congelacion_B.md`; logs `data/measB_data_{3,6,7}GeV_d01l_unblind.log`,
  espectros `data/measB_spectra_*_d01l_unblind.root`, figuras `claude/plots/measB_unblind/B_{3,6,7}GeV[_shape].png` con
  `plot_measB_unblind.C`).** Haz pi, clase pi reconstruida, Y_reco = N_K/N_haz:
  3 GeV N_K 498,5 +- 43,6, Y 0,00384 +- 0,00034, **datos/MC 0,982 +- 0,098** (modelos: BERT 10.6 0,993, FTFP_BERT 11.2 0,975);
  6 GeV N_K 521,1 +- 47,0, Y 0,00481 +- 0,00043, **datos/MC 0,862 +- 0,086** (BERT 10.6 0,763, FTFP_BERT 11.2 1,148);
  7 GeV N_K 408,1 +- 40,2, Y 0,00493 +- 0,00049, **datos/MC 0,936 +- 0,106** (BERT 10.6 0,771, FTFP_BERT 11.2 1,245).
  chi2 116/98/87 para 45 y escala 1,006/1,013/1,008 (las de las pruebas a ciegas). En la figura de 6 GeV el pico de datos está
  desplazado hacia arriba (déficit en 220-230, exceso en 240-250): lo absorbe la escala libre (+1,3 %).
  **Cocientes dobles (estadístico solo, 3 GeV como control):** (datos/MC)6/3 = 0,878 +- 0,124, 7/3 = 0,953 +- 0,144. Predicción
  relativa al nominal: BERT 10.6 1,14 / 1,23 (a 2,1 / 1,9 sigma), FTFP_BERT 11.2 0,75 / 0,75 (a 1,1 / 1,4 sigma), nominal 1.
  Pendiente: sistemáticos (modelo del fondo, BDT, correlaciones), el Michel se cancela en los cocientes.
  Figuras de Y (`plot_measB_Y.C`, lee los logs): `claude/plots/measB_unblind/Y.png` (Y_reco y cociente al nominal) y
  `Y_double.png` (cociente doble a 3 GeV). Con solo el estadístico de los datos (sin el del MC) los cocientes dobles son
  6/3 0,878 +- 0,110 y 7/3 0,954 +- 0,127 (con el del MC, 0,124 / 0,144, los de arriba).
- **6 GeV con todo el MC (v100-v109, `mc/xs_v100to109d01l.root`; log `data/measB_data_6GeV_d01l_mc10_unblind.log`):**
  N_haz MC 93.186 -> 178.945; chi2 97,7 -> **63,2/45**; escala 1,0121; N_K 521,1 +- 47,0 -> **552,4 +- 41,2** (+6 %, error
  9,0 -> 7,5 %); MC nominal Y 0,00557 +- 0,00018 (997 mu de K); **datos/MC 0,862 +- 0,086 -> 0,915 +- 0,074**; datos/BERT 10.6
  0,814, datos/FTFP_BERT 11.2 1,205; bandas 150-190 1,128 +- 0,041, 260-400 0,994 +- 0,050. Lectura: el chi2 malo era sobre
  todo la estadística de la plantilla del MC (no la forma de los datos), y la plantilla mueve N_K un 6 %: con 3 y 7 GeV
  (MC más pequeño) pasa lo mismo -> más MC de 3 y 7 GeV, o plantilla alisada, antes de afinar el modelo del fondo.
  Figuras rehechas con v100-v109 como nominal de 6 GeV (el de v100-v105 queda con sufijo `_mc6`): cocientes dobles 6/3 0,932 +-
  0,108 (BERT 10.6 1,135, FTFP_BERT 11.2 0,754), 7/3 0,954 +- 0,127. Usuario: no se puede producir más MC; hay que ir a
  funciones suaves para el fondo.
- **Ajuste de B con formas suaves (15-dic).** La forma de la señal del MC no depende del momento (3/6/7 GeV: media
  232,4/232,6/232,9, RMS 7,4/7,7/7,1, colas 11 % / 4-5 %; KS 0,92-1,0): `fit_sigshape.C` ajusta una Crystal Ball doble a los
  1.743 mu de K de los tres periodos (mu 232,1, sigma 6,1, aL 1,18, nL 1,90, aR 1,22, nR 2,77; chi2 40/32; `mc/sigshape_d01l.txt`;
  para los pseudo-datos, sin v106-v109: `mc/sigshape_d01l_mock.txt`). Opción en `measB_mock.C`/`measB_data.C`:
  `MEASB_SIGSHAPE=<fichero>` (señal = CB doble, media x s, N_K = integral en 150-400; el MC se ajusta igual: "MISMO AJUSTE EN
  EL MC", datos/MC = ajuste/ajuste) y `MEASB_FREEWIDTH=1` (anchura libre). Pseudo-datos (`mc/measB_mock_d01l_fit_*.log`;
  verdad 527, PD/MC verdadero 1,008):
  nominal (plantillas, bkg 2): chi2 117, N_K 479 +- 43, PD/MC 0,916 +- 0,091, pulls 1,10;
  **plantilla de señal + fondo alisado (bkg 4): chi2 42,6/45, N_K 479 +- 39 (plantillas 3,9 %), PD/MC 0,917 +- 0,083, pulls
  1,01-1,07**; CB fija + bkg 2: chi2 126, N_K 457, ajuste/ajuste 0,889, pulls 1,11-1,20; CB con anchura libre: error 15 %
  (bkg 2) / 11 % (bkg 4) y pulls 1,3-1,6 (malo). Todos los métodos dan ~-9/-13 % en estos pseudo-datos: fluctuación de la
  muestra, no del método. Mejor por ahora: fondo alisado; la CB no mejora frente a la plantilla de señal.
- **C: parejas K -> mu en datos con la d01l (15-dic, usuario; `measC_count.C`, logs `data/measC_count_{3,6,7}GeV_d01l.log`).**
  Dentro de la beam slice (el BDT de fuera no está reentrenado), BDT l 0,23/0,20, p en [205, 240], fmc traza a < 5 cm, chi2 K
  < chi2 p, L > 5 cm; MC escalado a datos por evento. 3 / 6 / 7 GeV: parejas en datos 798 / 1.179 / 656 (**2.633**), datos/MC
  0,76 / 0,86 / 0,96; pureza de pareja (MC) 0,567 / 0,614 / 0,629 -> correctas esperadas 452 / 724 / 413 (**~1.590**).
  Uniones > 20 grados en datos 274 / 368 / 181 (**823**), pureza de pareja 0,76 / 0,75 / 0,73 (aparte, la fracción
  quasi-elástica entre las correctas, ~44 % en la d01f).
- **B en datos con fondo alisado (15-dic, usuario: "sí"; logs `data/measB_data_{3,6,7}GeV_d01l_{b4,cb_b4}_unblind.log`).**
  chi2/ndf nominal (plantillas) -> fondo alisado: 3 GeV 115,8 -> 54,4; 6 GeV 63,2 -> 42,2; 7 GeV 86,7 -> 57,0 (ndf 45).
  N_K y datos/MC (Y_reco): 3 GeV 498,5 +- 43,6 / 0,982 -> 479,7 +- 39,4 / 0,945 +- 0,090; 6 GeV 552,4 +- 41,2 / 0,915 ->
  539,6 +- 39,3 / 0,894 +- 0,071; 7 GeV 408,1 +- 40,2 / 0,936 -> 387,9 +- 34,7 / 0,889 +- 0,094. Con la CB doble (colas fijas,
  `mc/sigshape_d01l.txt`) + fondo alisado y el mismo ajuste en el MC (ajuste/ajuste): 0,946 +- 0,101 / 0,884 +- 0,075 / 0,911
  +- 0,110; chi2 56/44/60; el ajuste del MC da -1,7/-2,4/-2,3 % respecto a la verdad. Cambio coherente de -2/-5 % en los tres
  (se cancela en los cocientes dobles). Pendiente: decidir nominal (usuario) y apuntarlo en `congelacion_B.md` (sección 9).
- **C con TODAS las K (15-dic, usuario: para C valen todas, sin BI): BDT de fuera reentrenado con la d01l** (`opt_bdt2.C`,
  pop 1, 13 variables con carga calibrada, señal = todos los signal muons, ventana 210-245; `mc/opt_bdt_l_calout{,_h1}`;
  error de B en la mitad no vista 7,6 % a 0,24 / gemelo 8,2 % a 0,29; antes, d01e, 7,9 % a 0,26). **Umbrales provisionales
  0,24 / 0,29 (decisión del usuario pendiente).** Parejas (`data/measC_count_{3,6,7}GeV_d01l_all.log`), fuera de la beam
  slice: datos 154 / 441 / 312, pureza de pareja 0,36 / 0,47 / 0,43, datos/MC por evento 0,94 / 0,49 / 0,50 (los mu del BDT
  fuera ya dan 1,01 / 0,61 / 0,57: normalización de lo de fuera en el MC de 6 y 7 GeV, pileup del haz y cósmicos; ya visto el
  4-dic, 0,80). **Todas: datos 952 / 1.620 / 968 = 3.540 parejas; correctas esperadas (pureza del MC) 513 / 904 / 518 =
  ~1.935; uniones > 20 grados 318 / 502 / 272 = 1.092** (pureza de pareja 0,74 / 0,67 / 0,59).
- **C, parejas con el corte chi2_K de la madre forzada (15-dic; `measC_count.C` con `chi2KMax`, `3c2cd0b`; logs
  `data/measC_count_{3,6,7}GeV_d01l_all_chi2k{10,5}.log`).** chi2_K < 10: parejas en datos 454 / 804 / 480 = **1.738**
  (dentro 1.417, fuera 321), pureza (MC) 0,93 / 0,90 / 0,88 (dentro 0,95 / 0,92 / 0,93; fuera 0,79 / 0,86 / 0,80) ->
  **correctas esperadas ~1.570** (dentro ~1.320, fuera ~265); uniones > 20 grados 212 / 306 / 158 = 676 (pureza 0,97 /
  0,90 / 0,90). chi2_K < 5: 334 / 593 / 329, pureza 0,95 / 0,92 / 0,90, correctas ~1.160. El corte guarda el ~91 % de las
  correctas en el MC, pero **en datos pasa menos de lo esperado** (dentro, con la pureza del MC: 403 / 645 / 369 frente a ~432
  / ~711 / ~410, un 7-10 % menos; fuera, ~20-25 % menos): la eficiencia del chi2_K en datos es menor (dE/dx de la K: pico de
  Bragg, `k_dedx`) -> sistemático o calibrar la eficiencia con datos.
- **C, elásticas en las parejas (15-dic; `measC_elastic_count.C` sobre el volcado de `measC_count.C`, log
  `data/measC_elastic_count_d01l_chi2k10.log`; ventana 205-240, chi2_K < 10).** De ~1.570 parejas correctas esperadas en
  datos, K con una elástica hadrónica (hadElastic) > 5 / 10 / 20 / 30 grados: ~109 / ~36 / ~2 / 0 (verdad, sin eficiencia de
  ver el codo); quasi-elástico > 20 grados: ~495. De las uniones reco > 20 grados correctas en el MC (751), solo 284 son
  quasi-elástico > 20 en la verdad y ~1 elástica: **la elástica de K+ en Ar es de ángulo pequeño; por encima de 20 grados no
  hay**. Para verla haría falta bajar a 5-10 grados (la resolución angular con dispersión múltiple, pendiente desde el 1-dic).
- **B, composición del haz datos/MC (15-dic; `beam_composition.C`, logs `data/beam_composition_{3,6,7}GeV_d01l.log`).**
  `beam_trigger` = 12 siempre; especie por la BI en datos y por la verdad en MC. Con slice + calidad: e/mu/pi datos/MC
  0,972 / 0,954 / 0,969; K 1,51 (6) y 1,38 (7); p 1,16 / 1,07; a 3 GeV K + p (ambigua) 1,11. **Dentro de e/mu/pi, la subclase
  mu (final > 550 cm) es x1,63 / 1,64 / 1,65 en datos**, e 1,17 / 0,94 / 1,09, pi 0,915 / 0,933 / 0,917. Con la migración
  del MC: mu true en datos ~19-20 % frente a ~10-11 % en el MC; pureza de pi en la clase pi 0,913 / 0,911 / 0,917 frente a
  0,953 / 0,950 / 0,957 -> **Y_reco datos/MC x 0,958 / 0,959 / 0,959** (igual en los tres: se cancela en los cocientes).
  Supone que P(reco | true) es igual en datos: el exceso de "mu" podría ser en parte pi que no interaccionan (longitud de
  interacción o trazas empalmadas): por separar con la forma del final en z. Estable por run (pi reco 0,74-0,79); run 5146
  (7 GeV): 19.718 eventos pero solo 617 e/mu/pi con slice + calidad (mirar).
- **Pesos del haz en `pdSystematics` (15-dic, revisión):** `BeamCompositionWeight` (`beamComp.dat`): peso por |PDG| true y
  momento nominal, solo 6 y 7 GeV (sin 3 ni 1 GeV: peso 1 y sin sistemático), e, mu y pi con el mismo 0,97 +- 0,03 (no
  puede corregir la mezcla mu/pi de la clase pi, que es lo que mueve B; un peso común a e/mu/pi se cancela en N_K/N_haz),
  K 1,47 +- 0,47 / 1,37 +- 0,37 (cuadra con lo de hoy: 1,51 / 1,38), p 1,10 / 1,05 (hoy 1,16 / 1,07). `BeamPartIdEffWeight`:
  no es el PID de la BI sino si la partícula de Pandora del haz es la verdadera (Origin 4), tipo eficiencia; columna "real"
  (meanMCANA) en PORCENTAJE (90,9) en vez de fracción: en las ineficiencias da (1 - 90,9 x r)/(1 - 90,9), sin sentido;
  datos 0,986 > MC 0,948 iguales para e/mu/pi; solo 6 y 7 GeV.
- **B, final en z del haz e/mu/pi sin e (15-dic; `beam_endz.C`, logs `data/beam_endz_{3,6,7}GeV_d01l.log`, figuras
  `claude/plots/beam_endz/`).** Datos/MC (normalizado al total): z < 300 0,91 / 0,89 / 0,88; 300-550 1,12 / 1,15 / 1,14;
  550-690 1,3-1,7; salida (690-750, 86 % mu en el MC) 1,67 / 1,67 / 1,70. Dos efectos: (a) **más mu de verdad**: con los pi
  de la salida escalados como los de 550-690, los mu salen x1,73 (6) y x1,75 (7); (b) **los pi sobreviven más en datos**
  (menos fin temprano, más a 300-690): sección eficaz pi+ Ar inelástica efectiva menor en datos o reconstrucción (picos en
  los huecos de las APA, 230 y ~470: en el MC más trazas acaban en el hueco). (b) toca B directamente (menos pi que
  interaccionan en el TPC = menos K): candidato a peso tipo Geant4Reweight de pi+, constreñido con esta misma distribución.
- **Ideas de la nota de 1 GeV (pi+ Ar, respuestas de la primera ronda, 15-dic):** ±1 sigma por fuente con covarianza
  (ec. 11) y conjuntos de universos para el momento del haz; (1) eficiencias de traza y de emparejamiento del haz por
  truncamiento de trazas largas (Liu21: 10 cm, datos 87,2/62,7 %, MC 92,5/88,4 %) como pesos W = c y (1 - c f)/(1 - f),
  c = 1,71 +- 0,26, cósmico como haz c = 1 +- 1 (mejor que nuestro `BeamPartIdEffWeight`); (2) secciones eficaces de p y
  pi+ aguas abajo con Geant4Reweight, 33 % a priori, pi+ en dos regiones de momento; (3) **peso del raspado del tapón del
  haz** (anillos de Al; fuera de una región XY 0,30 MC / 0,35 datos), ±50 %, separado para pi y mu (mu de pi que decaen al
  final de la línea): relacionado con nuestro exceso de mu; (4) momento del haz BI frente al rango de mu que paran (nuestra
  muestra de 1 GeV); (5) Ccal 2 % -> ±3 % en el dE/dx; (6) espectros y multiplicidad del estado final con pesos de modelos;
  (7) SCE ±8 % (con MC rehecho; para nosotros `SCEGeometricVariation`); (8) estadística del MC con Poisson por suceso;
  (9) MC normalizado a datos por intervalos del momento reconstruido del haz; en datos, exactamente un momento.
- **B, momento del haz y TOF (15-dic; `beam_bi.C`, logs `data/beam_bi_{3,6,7}GeV_d01l.log`, figuras `claude/plots/beam_bi/`).**
  Datos con un solo momento: 96,2 / 95,7 / 96,5 % (MC 100 %). **Generador del MC (dunesim `ProtoDUNETriggeredBeam`, fcl
  `prod4_gen_protoDUNE_beam_cosmics_datadriven_{3,6,7}GeV.fcl`):** a 6 GeV `NominalP "6"` -> primario datadriven (momento y
  posiciones muestreados de PDF de datos, `6GeV_PDF.root`), p_BI en GeV/c, recortado a [5,0, 7,0] GeV/c; **a 3 y 7 GeV
  `NominalP "1"` (error de configuración: `Setup1GeV`, sin rango en `SetMinMax`, LB del espectrómetro de 1 GeV)** -> el
  primario sale de la simulación pura de G4beamline y `beam_mom` viene en fracción del nominal (correlación con el true 0,77
  frente a 0,89 a 6 GeV). Clase pi reco, p_BI/p_nom datos - MC: media +0,17 / +0,66 / +0,66 %, rms datos/MC 1,15 / 1,02 /
  0,87; pesos por intervalo: 6 GeV 0,75 -> 1,3 (suave), 3 GeV en U (0,82 en el centro, ~2 en las colas), 7 GeV joroba
  (0,35-1,34). TOF (datos, pico pi 95,0-95,5 ns; p 96,4 a 6 GeV, 99,8 a 3 GeV): bulto a ~100 ns en TODAS las especies (2,4
  / 3,3 / 4,0 % de e/mu/pi y también en K y p a 6 y 7): artefacto del TOF, no protones; a 6-7 GeV p y pi a ~1 ns (rms 1,4):
  el TOF no mide la pureza del PID de la BI ahí.
- **Artículo de Pandora en ProtoDUNE-SP (arXiv 2206.14521, 15-dic):** eficiencia de reconstrucción e identificación del haz
  en MC (tabla 1) pi+ 86,1 / 87,3 / 87,5 / 78,8 / 75,3 % a 1/2/3/6/7 GeV, p 84,1 ... 73,8, K 80,7 / 78,3 (6/7), mu 95,4
  (6); datos dentro del 5 % del MC (fig. 20), pi/mu algo sobreestimado en MC. Sistemáticos que usan: SCE apagado (banda
  simétrica), halo del haz -15 % (**el MC sobreestima la tasa de trigger y el pileup**, ref. [14]: cuadra con nuestro 0,5
  fuera de la slice), corte de 3D hits 8/12. Causas citadas de la diferencia pi/mu: SCE subestimado en el MC, **cociente
  mu/pi distinto en datos y MC**, y **trazas de pi y mu rotas en la frontera de las dos primeras APA en datos por un
  desviador de electrones averiado** (nuestro pico a z ~ 230 en `beam_endz`). La normalización global se cancela.
- **Pesos del haz en highland (15-dic, `03fba42`; propagación numérica, regla del usuario).** Tres pesos, flags a 0 en
  `secondaryKaonAnalysis.parameters.dat` (decisión del usuario: se encienden solo con override en la pasada de toys):
  `xsAnalysis.Apply{BeamPIDEfficiency,BeamPartWeight,BeamMomWeight}Systematic = 1`, `NumberOfToys`, `EnableAllSystematics = 1`.
  (1) `BeamMomentumWeight` (nuevo, `pdSystematics`): datos/MC en x = p_BI/p_nom, tabla `BeamMomentum_d01.dat` (68 intervalos
  de 0,02 en 0,8-1,2, clase pi reco, error estadístico; generada con `beam_bi.C(..., datOut)`); el MC de 3 y 7 GeV lleva p_BI
  en fracción del nominal. Sustituye a `NominalBeamMomWeight` (normalización global, se cancela en Y) en xs y pair.
  (2) `BeamCompositionWeight` con `beamComp_d01.dat` (`beam_composition.C(..., datOut)`): e 1,24 / 0,90 / 1,13, mu 1,72 / 1,76
  / 1,83 (+-7 %, diferencia con el final en z), pi 0,852 / 0,854 / 0,852 (+-1,9 %), K 1,11 / 1,51 / 1,38, p 1,11 / 1,16 / 1,07
  (+-10 %; a 3 GeV K y p con K + p) a 3 / 6 / 7 GeV.
  (3) `BeamPartIdEffWeight` con `BeamPartIdEffWeight_d01.dat`: la columna de la eficiencia del MC de la tabla vieja estaba en
  % (rompía la rama de no encontrados); en fracción y con 3 GeV (tabla 1 de Pandora; datos/MC como a 6 GeV, la figura 20
  no da más). Comprobado: encontrado 0,962, no encontrado 1,142 (pi a 6 GeV).
  **highland solo calcula los pesos de los eventos que pasan una rama entera** (`AnalysisLoop::FinalizeSelection`,
  `SuccessfulBranch > -1`); en la tesis (conteo) bastaba; en B no (denominador y penúltimo nivel). Solución en el análisis:
  `beamw_corr[NTOYS][3]` y `beamw_syst[NTOYS][3]` (0 identificación, 1 composición, 2 momento) en todos los eventos
  guardados de `all_syst` (1 en `ana` y en datos). Probado en local con 10 minitrees de 6 GeV y 10 toys.
  **Decisión del usuario (15-dic): los pesos se aplican también como corrección nominal**, sin contar dos veces el
  sistemático: `Systematic` de highland = valor central + error x variación, así que en el toy t el peso es
  prod beamw_syst[t] y SUSTITUYE a prod beamw_corr (no se multiplica). Hecho:
  - `measB_data.C`: `beamW` (0 sin pesos, árbol ana; 1 corrección, árbol all_syst; 2 corrección + toys), `toyOut`, `beamComp`
    (bitmask 1 identificación, 2 composición, 4 momento). Probado: beamW 1 con beamComp 0 = beamW 0 (idéntico); el modo de
    toys corre (MC local de 50 minitrees, sin estadística para el número). `measB_beamsyst.C`: dispersión por energía y
    cocientes dobles toy a toy.
  - Selección de xs: sin variaciones no se rehace en cada toy (`CheckRedoSelection`; 92 s -> 24 s por 10 minitrees y 10
    toys, salida idéntica).
  - justIN: `OVERRIDE=<fichero>` en `pack_analysis.sh` (va como `pdsp_ana/override.dat`; el jobscript lo pasa con `-p`),
    `justin/override_beamtoys.dat` (100 toys, semilla 4357); probado con `LOCAL_TEST=1`.
  - Nota técnica: subsección "Beam: momentum, composition and identification" en los sistemáticos de B (`94612f7`), con
    figuras del momento y del final en z (pdf en inglés con `BEAM_PLOT_EN=1`) y la tabla de pesos; el resultado, TODO.
  **Siguiente:** pasada de toys del MC (d01lw, solo MC: los datos no cambian; código = d01l + pesos) en justIN; traer,
  comprobar que `ana` reproduce la d01l, y `measB_data.C` con beamW 2 a 3/6/7 GeV (resto de argumentos = nominal) ->
  `measB_beamsyst.C`; resultado con y sin la corrección (regla de la sección 9 de la congelación). Pendiente aparte (c):
  selección en datos `beam_nmomenta == 1` y, a 6 GeV, x en [0,835, 1,165].
- **Haz de K para la forma de la señal (15-dic; logs `data/measB_data_{6,7}GeV_d01l_cbw{0,1}_unblind.log`: CB doble con colas
  fijas, fondo alisado, anchura fija (0) o libre (1)).** Escala s, datos (pi / K del haz): 6 GeV 1,0116 +- 0,0024 / 1,0228 +-
  0,0040 (2,4 sigma; con plantillas 1,012 / 1,029, ~4 sigma); 7 GeV 1,0133 / 1,0136 +- 0,0036 (iguales). MC: s 0,995-1,004.
  Anchura w (libre), datos: haz pi 1,12 +- 0,10 (6) y 1,04 +- 0,10 (7), compatibles con 1; haz K 1,58 +- 0,67 y 1,39 +- 0,20.
  **El ajuste del haz de K no cierra ni en el MC** (N_K +9 / +14 % con w fija, +17 / +20 % con w libre; w del MC 1,24 / 1,19):
  el fondo de los eventos de K cerca del pico no lo describe el fondo alisado. Conclusión: el haz de K no sirve para fijar la
  anchura; para la escala es una comprobación (de acuerdo a 7 GeV, 2,4 sigma a 6). La anchura se mide mejor en el propio haz
  de pi (w = 1,08 +- 0,07 combinando 6 y 7): compatible con el MC; variante de sistemático: w libre (N_K +5 % a 6 GeV, +2 % a 7).
- **3 GeV, K del haz con el TOF (15-dic, idea del usuario).** En datos de 3 GeV `beam_species` nunca es 1 (K): las K caen en
  la especie 3 (ambigua, la BI da K y p; 96.313 sucesos, 51.289 con calidad). En su TOF se ven los p en ~99,7 ns y un hombro
  de K en ~96,4 ns (pi de la especie 0 en 95,28, sigma 0,87; la separación p-pi de 4,45 ns da el vuelo y K-pi = 1,19 ns,
  donde cae el hombro). Ajuste de tres gaussianas (malo, chi2 3.718/111, sólo orden de magnitud; scratch `tofk2.C`): ~2.100 K
  con calidad; ventana [95,96, 96,97] ns: ~1.440 K, pureza ~0,54 (p 560, pi 680). Esperables ~30-40 mu de K (Y ~0,02 por K del
  haz): poco para la forma; posible como comprobación. Si se usa: variable en el árbol (corte de TOF en la especie 3) y
  ajuste de la forma del TOF por run.
- **B, sistemático del modelo del ajuste (15-dic, usuario: "dale al sistemático").** `measB_mock.C` con `MEASB_FITLO` (borde
  inferior del ajuste; N_K sigue siendo la señal en 150-400) y `MEASB_SMOOTHDEG` (grado del exp(pol n) del alisado). Tabla y
  regla en `congelacion_B.md`, sección 6: Y 4,8 / 4,5 / 10,1 % a 3/6/7 GeV; cocientes dobles 3,3 % (6/3) y 9,3 % (7/3).
  A 7 GeV domina el rango (desde 190: +9,0 %, 2,3 sigma por encima de lo estadístico; en pseudo-datos -1,6 %): el exceso de
  trazas cortas en datos a 150-190 (bandas 1,30) no lo describe el fondo. Pendiente: entender ese exceso a 7 GeV.
- **Fase 0.2 hecha (15-dic, tarde): configuración nominal de B en `test/phase2/measB_nominal.cfg`** + `measB_run.C` (log con
  hashes y el .cfg entero; variantes "clave=valor"). Logs idénticos a los nominales a 3/6/7 GeV (`ce66f37`).
- **Fase 1.1: sesgo y cobertura del ajuste de B con toys (15-dic, `measB_toys.C`; volcado de candidatos del MC con
  `MEASB_CANDOUT` en `measB_data.C`, solo salida: logs idénticos; logs `mc/toys/measB_toys_{3,6,7}GeV_d01l_b{4,2}[_f<f>].log`).**
  (B) Cobertura del error del ajuste (Poisson del modelo ajustado a los datos, plantillas nominales): pull 0,05 / 0,01 / -0,04
  de media y **anchura 1,00 / 0,93 / 0,97** (3/6/7 GeV, fondo alisado); sesgo < 0,5 %. Con la plantilla sin alisar, 0,93-1,05.
  (A) Sesgo con remuestreo del MC por suceso (mitad A = plantillas, mitad B remuestreada con Poisson al tamaño de los datos =
  pseudo-datos con N_K verdadero), 500 toys, barrido de la fracción f del MC para las plantillas 0,15-0,85. **Fondo alisado
  (nominal):** f = 0,5: -2,4 / -1,2 / -5,2 % (+-0,3-0,5); en f 0,5-0,85: 3 GeV -0,4 a -2,4, 6 GeV 0 a -1,2, 7 GeV -2,7 a
  -5,5 %; no escala con el ruido de las plantillas (ajuste a0 + a1/f + a2/(1-f): chi2 11-23 para 2): sesgo propio del alisado.
  **Plantilla sin alisar (bkg 2):** positivo, crece con el ruido de las plantillas; extrapolado a f = 1 sin ruido de muestra:
  **+2,1 +- 0,9 / +2,8 +- 0,7 / +3,0 +- 1,0 %** (chi2 1,7-7,3 para 2). Lectura: los dos métodos se sesgan en sentidos
  opuestos, lo que explica su diferencia en datos (+3,9 / +2,3 / +5,3 %); el sistemático del modelo del fondo (4,7 / 4,4 / 5,3 %)
  cubre el sesgo del nominal. Criterio del plan (> 1/3 del estadístico, 2,7 / 2,4 / 3,0 %): a 7 GeV el sesgo del alisado lo
  pasa (-2,7 a -5,5 %), dentro del sistemático del ajuste (10,1 %). En los cocientes dobles (f = 0,5) 6/3 +1,3 %, 7/3 -2,8 %.
  Prueba conservadora: el desajuste plantilla/pseudo-datos va como 1/f + 1/(1-f) (>= 4) frente a ~1 en la medida.
  **Decisión del usuario (15-dic): cubierto por el sistemático del modelo del fondo, sin añadir nada.** Pendiente de 3 GeV
  con el umbral: investigar (usuario).
- **Fase 1.3: N_K / Y_reco datos/MC de B frente al umbral del BDT (15-dic, `measB_thr.C`; volcado `pre` con el margen del BDT
  sobre su corte en `MEASB_CANDOUT`, logs idénticos; logs `data/thrscan/measB_thr_{3,6,7}GeV_d01l[_to033].log` y, con
  `measB_run.C` y variantes cut/cut2, `data/thrscan/measB_data_*_cut*.log`).** Los dos BDT desplazados igual (nominal 0,23 + d,
  gemelo 0,20 + d), d de -0,13 a +0,17 (0,10-0,40); plantillas con el mismo umbral; bootstrap por suceso (Poisson(1), datos y
  MC, 300) para la covarianza entre umbrales (muestras anidadas). datos/MC a 0,10 / 0,15 / 0,20 / 0,23 / 0,28 / 0,33 / 0,40:
  3 GeV 1,055 / 1,026 / 1,059 / 0,945 / 0,883 / 0,831 / 0,738; 6 GeV 0,857 / 0,870 / 0,912 / 0,894 / 0,854 / 0,879 / 0,786;
  7 GeV 0,881 / 0,843 / 0,930 / 0,889 / 0,981 / 0,829 / 0,720 (a 0,40 el ajuste no converge en algunos bootstraps).
  Pendiente (por unidad de d, covarianza completa): **3 GeV -0,97 +- 0,46 (-2,1 sigma; hasta 0,33: -1,7)**, 6 GeV -0,08 +-
  0,31 (plano), 7 GeV (hasta 0,33) -0,12 +- 0,54 (plano); combinadas -0,31 +- 0,23 (1,3 sigma). A 0,40 los tres caen
  (0,74 / 0,79 / 0,72, -1,1 a -1,7 sigma frente al nominal): en datos hay menos mu de K en la cola alta del BDT (el lado del
  Michel, 0,81-0,88 en cósmicos, encaja). **A 6 y 7 GeV (A1) se sostiene; a 3 GeV, el punto de control, hay indicio de
  pendiente**: los cocientes dobles se mueven con el umbral (6/3: 0,81 a 0,10, 0,95 a 0,23, 1,06 a 0,33; 7/3: 0,84 / 0,94 /
  1,00). Pendiente (usuario): tratarlo como sistemático de la eficiencia en los cocientes (p. ej. la dispersión en 0,15-0,33
  menos la estadística esperada) y/o investigar la diferencia de 3 GeV (composición de los mu de K por origen y momento de la
  K, actividad del evento). Siguiente: ajuste por intervalos de la salida del BDT.
- **Pendiente de 3 GeV con el umbral: investigación (15-dic, usuario: "investiga").**
  (1) Intervalos exclusivos de la salida del BDT (`measB_thr.C` con excl = 1, `data/thrscan/measB_threxcl_*`): ruidosos; a 3 GeV
  > 0,33 da 0,83 +- 0,10 y los intermedios 1,1-1,9 (la señal de datos tiene la puntuación más baja). (2) No es el ajuste: chi2
  normal y escala estable (1,005-1,014) en todo el barrido. (3) **Sin ajuste, cuenta en la ventana 220-245 con los cortes del
  haz, datos/MC por haz**: cae con el umbral en los TRES periodos (3 GeV 1,04 -> 0,99 -> 0,82 -> 0,76 a d -0,13 / 0 / +0,10 /
  +0,17, pureza 0,31 -> 0,98; 6 GeV 1,00 -> 0,94 -> 0,875 -> 0,79; 7 GeV 1,04 -> 0,95 -> 0,77 -> 0,60): con pureza alta hay
  menos mu de K de puntuación alta en datos en los tres. A 6 y 7 GeV el ajuste lo aplana al atribuir al fondo el exceso de
  datos de umbral bajo (bandas 1,17-1,30); a 3 GeV no hay ese exceso y la caída se ve en el ajuste. (4) Entradas del BDT en la
  ventana del pico (`dataMC_bdtinputs.C` con `SB_PEAK=1 SB_PLO=220 SB_PHI=245`, sin cortes del haz, figuras
  `claude/plots/bdtin_peak/`): en datos k_dedx, dedx_stop e intpeak ~5 % más bajos en los tres; a 3 GeV, el doble de
  candidatos con `k_n = 0` (sin partícula que acabe en el inicio = K no reconstruida) en la puntuación alta.
  (5) **`k_n == 0` en la ventana con los cortes del haz** (volcado con k_n y k_dedx): MC, mu de K preseleccionados sin K
  reconstruida 0,278 / 0,405 / 0,422 (3/6/7 GeV); eficiencia del BDT nominal 0,18 sin K, 0,58 con K. Fracción en la señal de
  datos (corrigiendo por pureza con el fondo del MC), umbral bajo / nominal: **3 GeV 0,345 / 0,198 frente a MC 0,236 / 0,104**;
  6 GeV 0,31 / 0,21 frente a 0,35 / 0,20; 7 GeV 0,41 / 0,27 frente a 0,38 / 0,22. Bandas laterales (fondo), datos / MC: 3 GeV
  0,539 / 0,523 y 0,309 / 0,318 (casa: el exceso de la ventana es de señal); 6 GeV 0,587 / 0,576, 0,423 / 0,392; 7 GeV 0,619 /
  0,574, 0,432 / 0,346 (a 7 GeV el fondo de datos también tiene más k_n = 0). **Explica la pendiente de 3 GeV:** con las
  eficiencias del MC por clase y la fracción de datos, de -0,13 al nominal se predice x0,92 (ajuste 0,90) y del nominal a
  +0,10 x0,92 (ajuste 0,88). Extrapolado a la preselección: K perdida en datos ~0,40 a 3 GeV (MC 0,28; ~el valor del MC de 6
  y 7 GeV) -> eficiencia del BDT nominal datos/MC ~0,89 a 3 GeV (6 GeV ~1). Si se corrigiera, datos/MC a 3 GeV 0,945 -> ~1,06 y
  el cociente 6/3 0,945 -> ~0,85: **afecta al punto de control**. Hipótesis por comprobar: el MC de 3 GeV (generado con la
  configuración de 1 GeV, haz no datadriven) produce K más fáciles de reconstruir (longitud, ángulo, actividad del vértice)
  que los datos; mirar en la verdad del MC la probabilidad de reconstruir la K frente a su longitud y ángulo a 3 y 6 GeV, y en
  datos la longitud de las K reconstruidas.
  (6) **Verdad del MC (mu de K en 220-245, preselección):** K sin reconstruir 0,294 a 3 GeV y 0,411 a 6 GeV. La longitud true
  de la K se reparte igual (< 2 cm 25 / 21 %, > 10 cm 58 / 62 %), pero A IGUAL LONGITUD a 6 GeV se pierde más (K > 10 cm: 0,24
  a 3 GeV frente a 0,38 a 6 GeV): no es la cinemática de la K sino la topología/actividad del evento alrededor de su final.
  Los datos de 3 GeV (~0,40) se parecen al MC de 6 GeV: el MC de 3 GeV tendría eventos demasiado limpios (¿haz de la
  configuración de 1 GeV, actividad del haz, pileup?). Siguiente: actividad alrededor del inicio del mu (as_mean5, número de
  partículas cerca) en datos y MC de 3 GeV con K reconstruida y sin ella; decidir con el usuario si corregir la eficiencia de
  3 GeV o tomarlo como sistemático del punto de control.
  (7) **Origen (15-dic, noche):** la actividad del suceso casa datos/MC en los tres periodos (hijas del primario +2-3 %,
  candidatos en la slice +-1 %); la fracción de candidatos preseleccionados con k_n == 0 es mayor en datos a 3 GeV
  (+2,4 a +5,7 % por run, uniforme en los 11 runs: no es el estado del detector) y casi igual a 6 GeV (+0 a +3 %). La dirección
  del haz difiere igual en los tres periodos (dir y -0,25 datos / -0,19 MC; x de entrada +2-4 cm): no explica algo de 3 GeV. En
  la verdad del MC la K se pierde menos a 3 GeV para todos los orígenes y trozos de la cadena (origen 0: 0,24 frente a 0,34):
  propiedad del MC de 3 GeV (generado con la configuración de 1 GeV), sin identificar.
  (8) **Prueba de consistencia: MC repesado por clase** (mu de K con k_n == 0 x w0, con K x w1, para llevar la fracción en
  la preselección a la estimada en datos: 3 GeV 0,278 -> ~0,40, w0 1,428 / w1 0,835; 6 GeV 0,405 -> ~0,37, 0,904 / 1,066;
  7 GeV 0,422 -> ~0,46, 1,081 / 0,941 (7 GeV menos fiable: el fondo de datos también tiene más k_n = 0); `measB_thr.C` con
  wKn0/wKn1, logs `data/thrscan/measB_thr_*_knw.log`): **pendiente de 3 GeV -0,97 +- 0,46 -> -0,39 +- 0,53 (-0,7 sigma)**;
  6 GeV -0,24 +- 0,30, 7 GeV +0,05 +- 0,56. datos/MC nominal: 3 GeV 0,945 -> 1,050, 6 GeV 0,894 -> 0,856, 7 GeV 0,889 -> 0,899;
  **cocientes dobles 6/3 0,945 -> 0,815, 7/3 0,940 -> 0,856.** El mecanismo explica la pendiente; su tamaño en los cocientes
  (-9 a -14 %) es del orden del estadístico. La fracción de datos tiene un error de ~+-0,05 (corrección por pureza) ->
  ~+-5 % en la eficiencia de 3 GeV. **Decisión del usuario:** ¿corrección (repeso por clase con su error como sistemático) o
  sistemático del punto de control (diferencia repesado - nominal)? Antes, quizá entender por qué el MC de 3 GeV reconstruye
  la K mejor.
  (9) **Usuario (15-dic noche): el repeso de (8) NO vale como corrección ni como sistemático** (se estima con la muestra en
  la que se mide: es ajustar el MC a los datos). Queda como diagnóstico. Hace falta una muestra independiente: **haz de K a
  3 GeV** (`measB_kbeam_kn.C`). En datos la K va con los protones (especie ambigua de los Cherenkov, 20 % del haz); el TOF
  separa p (99,7 ns) de K (~96,3 ns), pero K y pi solo ~0,9 ns (rms 1,3): la ventana de K (95-97,5) lleva pi con Cherenkov
  ineficiente, que dan 13 veces menos mu de K por haz (0,0029 frente a 0,041 con los cortes): la señal de la ventana es de K.
  En el MC la fracción k_n == 0 de la señal es igual con haz de K y de pi (0,173 / 0,171 con cortes del mu; 0,26 / 0,28 sin
  ellos): se transfiere. Con los cortes del lado del mu: datos, ventana de K del TOF 226 candidatos en 220-245, k_n == 0
  0,261 +- 0,029; exceso sobre las bandas 2,27 frente a 1,23 de la ventana de p (sin señal) -> pureza ~0,46; fondo con
  k_n == 0 0,444 (ventana de p) -> **señal sin K en datos ~0,05 +- 0,07 frente a 0,17 en el MC**: NO confirma que los datos
  pierdan más la K (si acaso al revés, ~-1,7 sigma). Contradice la estimación de dentro de la muestra (0,35 frente a 0,24).
  Pendiente: pureza con un ajuste del espectro (no la cuenta con la forma de la ventana de p), error del fondo, y lo mismo a
  6 y 7 GeV (K separadas por Cherenkov) como comprobación.
  (10) **Control con el haz de K, con ajuste (`measB_kbeam_kn.C`, logs `data/kbeamkn/kn_{3,6,7}GeV_b{0,1}_c{0,1}.log`).**
  Hipótesis del usuario (K de muy baja energía en el MC de 3 GeV): NO; la KE de la última K al nacer es algo menor a 3 GeV
  (mediana 122 frente a 141 MeV) pero el MC de 3 GeV pierde MENOS la K en cada intervalo de KE (< 20 MeV 0,37 frente a
  0,44; > 200 MeV 0,15 frente a 0,28). A cada momento el haz de K y el de pi pierden igual la K en el MC (se transfiere).
  Ajuste conjunto del p de rango (150-400, 5 MeV/c) en los subconjuntos k_n == 0 y k_n > 0: señal = mu de K del MC del haz
  de K alisados, escala libre; fondo = protones del haz de datos (b0) o exp(pol2) libre (b1); con (c1) y sin (c0) cortes del
  lado del mu. Referencia = el MISMO ajuste sobre el MC del haz de K (la verdad en 150-400 no vale: el ajuste mide el pico, y
  los mu de K sin K tienen más cola). f datos / f MC (ajuste):
  3 GeV: b0c1 0,094 +- 0,065 / 0,224 +- 0,055; b1c1 0,076 / 0,165; b0c0 0,222 / 0,241.
  6 GeV: b0c1 0,384 +- 0,083 / 0,263 +- 0,052; b1c1 0,334 / 0,269; b0c0 0,282 / 0,247.
  7 GeV: b0c1 0,381 +- 0,069 / 0,381 +- 0,158; b0c0 0,395 / 0,387 (b1c1 del MC mal: 0,67).
  **A 3 GeV los datos NO pierden más la K que el MC (-0,13 +- 0,09 a -0,02 +- 0,13); la estimación de dentro de la muestra
  (+0,11) queda a ~1-3 sigma.** 6 y 7 GeV compatibles. La hipótesis "K no reconstruida" no explica la pendiente de 3 GeV.
  Lo que sí se ve en los tres periodos (cuenta en la ventana sin ajuste): menos mu de K de puntuación alta en datos.
  **Siguiente propuesto:** eficiencia del BDT datos/MC directamente con el haz de K (ajuste del pico antes y después del BDT,
  3 GeV con el TOF), comprobando antes en el MC que la eficiencia del BDT del haz de K y del de pi es la misma.
  (11) **Eficiencia del BDT con el haz de K (16-dic, `measB_kbeam_eff.C` sobre el volcado `MEASB_KDUMP` de `measB_data.C`,
  `mc/toys/measB_kdump_{3,6,7}GeV_d01lw.root`; logs `data/kbeamkn/eff_*`).** Ajuste del pico antes y tras el BDT (señal del
  MC del haz de K, fondo = haz de protones de la misma muestra, escala libre; eps = S_pasan/(S_pasan+S_fallan)). Haces con
  slice y calidad: datos 6.021 / 10.340 / 8.422, MC 2.882 / 14.472 / 5.302. MC: el haz de K y el de pi tienen la misma
  eficiencia del BDT a 6 y 7 GeV (0,430 / 0,431, 0,426 / 0,396 al nominal); a 3 GeV algo menor con haz de K (0,376 / 0,471).
  datos/MC de eps al nominal (sin cortes del mu / con ellos): 3 GeV 1,33 +- 0,34 / 1,06 +- 0,27; 6 GeV 0,87 +- 0,23 / 1,26 +-
  0,34; 7 GeV 0,97 +- 0,40 / 0,81 +- 0,40; a d +0,17: 1,43 +- 0,49 / 1,22 +- 0,43, 1,09 +- 0,33 / 1,18 +- 0,39, 1,11 +- 0,66 /
  0,80 +- 0,57. Media ponderada al nominal (sin cortes) 1,01 +- 0,17. **El control NO ve menos eficiencia en datos a 3 GeV,
  pero su precisión (20-40 % por punto) no llega al 10-20 % de la pendiente**: no la confirma ni la excluye. Volcado de
  `measB_data.C` solo salida (logs nominales idénticos). Opciones para el usuario: sistemático de eficiencia con la
  precisión de este control (~17 % combinado, mayor que el estadístico), o reducirlo con controles por variable (cósmicos
  que paran para las variables del mu; el haz de K para las de la K) y el ajuste por intervalos del BDT.
- **¿La caída de datos/MC con el umbral del BDT se debe a entrenar solo a 6 GeV? (16-dic; ficheros en
  `claude/files/minitrees/mc/bdt1216/` y `1GeV_xs/`).** Dos BDT nuevos con las opciones del nominal y k-fold:
  `bdt_3gev[_h1]` (10 entradas, MC de 3 GeV `opt_flat_3GeV_d01l.root`, umbrales 0,15 / 0,22) y `bdt_nomich[_h1]` (MC de 6 GeV sin
  `cnn_michel`, `michel_own` ni `nmich10`, 0,24 / 0,18). `measB_data.C` y `dataMC_bdtcontrol.C` leen ahora las entradas del
  fichero de pesos (`bdt_reader_vars.h`; nominal idéntico: 477,0 / 0,977); `measB_thr.C` con `cand2` compara dos BDT con el mismo
  bootstrap. (1) **BDT de 3 GeV a 3 GeV:** 0,949 frente a 0,945 (dif. +0,005 +- 0,081) y el barrido cae igual (1,17 a 0,10 ->
  0,83 a 0,40): **el momento de entrenamiento no es la causa**. A 6 y 7 GeV: +0,07 +- 0,06, +0,01 +- 0,09. (2) **Sin el Michel:**
  6 y 7 GeV iguales (+0,02 +- 0,07, +0,02 +- 0,10); **3 GeV 0,945 -> 0,767 (-0,178 +- 0,082, -2,2 sigma)**, barrido casi plano
  0,77-0,85: el BDT se apoya más en las variables de la K y a 3 GeV los datos tienen menos "K" (encaja con la cola alta del
  nominal, 0,74, y con la hipótesis k_n = 0 a 3 GeV, sin confirmar con el haz de K). El Michel no es la causa de la caída.
  (3) **1 GeV (pasada xs local, sin escala de carga de sus runs ni TRKSMEARP propio; datos 62.734 sucesos, MC 9.424):**
  mu/pi del haz que paran (MC 568, datos 4.366 candidatos) y protones (1.756 / 9.020) no llegan al corte (no hay K en el inicio):
  no miden la eficiencia sobre la señal, solo el modelado del cuerpo de la salida. mu/pi: fracción sobre umbral datos/MC
  1,11 (-0,20), 0,86 (-0,10), 0,77 +- 0,15 (0,00), 0,71 +- 0,29 (0,10) con el nominal; igual con el de 3 GeV y sin el Michel:
  la cola del BDT de los mu va baja en datos con los tres BDT. Protones: plano dentro de errores. Entradas de los mu: michel_own y
  nmich10 1,16, cnn_michel 0,88, carga (sin calibrar) 0,88-0,95, as_mean5 1,53 (inicio en la cara: actividad del haz, no vale).
  Límite: MC de 1 GeV pequeño. Siguiente propuesto: calibrar la carga de los runs de 1 GeV y repetir; sistemático de eficiencia.
- **Escala de la carga de los runs de 1 GeV (16-dic, todo en local).** Volcados de la partícula del haz (sample 3, sin
  corrección del MC ni escala) de los 1.974 minitrees de datos y 2.000 de MC (`1GeV_xs/dump_{data,mc}_1GeV.root`), `calib_flat.C`
  con facesStartMin -1e9 -> `calib/flat_1GeV.root` (datos 7.040 trazas, MC 1.239); sesgo de muestra del MC (`calib_mcbias.C`):
  **lnBias -0,0320 +- 0,0012** (0,9685; el 14-dic con 400 minitrees 0,972); `calib_runscale.C` con los cuatro planos y
  `lnBias "0,0,0,-0.0320"` -> **26 runs de 1 GeV, s = 0,984-1,005** (5311 con pendiente, chi2 120, s 0,990-1,005); los 43 runs
  anteriores idénticos. Tabla instalada en `src/pdCorrections/data/dataChargeScale.dat` (69 runs; solo cambia 1 GeV).
  TRKSMEAR de 1 GeV (`calib/trksmear_1GeV.log`): 1,6 +- 0,5 % (0-15 grados), 2,3 +- 0,3 % (15-30): compatible con el de 6 GeV
  (por defecto), sin línea TRKSMEARP 1. Pasada de datos repetida (`1GeV_xs/xs_data_1GeV_cs.root`) y control del BDT
  (`1GeV_xs/bdtctl_cs/`): casi igual que sin escala (era ~1 %). mu/pi: datos/MC sobre umbral 1,11 / 0,87 / 0,79 / 0,81 / 0,76
  (-0,20 a 0,10), igual con los tres BDT; protones planos hasta 0,05. **Lo que queda no es la calibración de los datos:**
  dedx_stop 0,95-0,96 y ar_charge10_cal 0,87-0,89 (datos/MC) en mu y protones del haz de 1 GeV (MC alto cerca de la parada;
  a 6 GeV con protones secundarios ~0,97). Repesado del MC variable a variable (umbral -0,10, 0,866): solo as_mean5_cal (0,94;
  no vale aquí: inicio en la cara) y cnn_michel (0,92) lo acercan a 1; MC de 1 GeV pequeño (128 mu sobre el umbral).
- **Primera estimación del sistemático de la eficiencia sobre la señal (16-dic, nota técnica `sec:syst:bdtalt`):** máximo, por
  momento, de (1) el cambio con el umbral en d de -0,03 a +0,05 y (2) la diferencia con los BDT alternativos, con la parte
  estadística restada en cuadratura (errores del bootstrap común): **17 / 4 / 6 % a 3 / 6 / 7 GeV; 6/3 ~17 %, 7/3 ~18 %**
  (la parte de 3 GeV, de las variables de la K, no se cancela; suelo común 1,6 % de la pendiente combinada). Igual que la
  precisión del haz de K (~17 %). Domina 3 GeV y los cocientes dobles. Pendiente: como toys y con los pesos del haz.
  Figura `B_thr_bdtalt` (`measB_techplots_1216b.C`, solo logs).
- **El 17 / 4 / 6 % RECHAZADO por el usuario (16-dic noche: sobreestimado; reevaluar).** Máximo de comparaciones ruidosas con
  resta en cuadratura = sesgado hacia arriba. Las 12 diferencias (2 BDT alternativos + umbral -0,03 y +0,05, a 3/6/7 GeV):
  chi2 frente a 0: 3 GeV 9,46/4 (p 0,05), 6 GeV 2,37/4, 7 GeV 1,94/4, todas 13,8/12 (p 0,32); sigma_sys común con chi2/ndf = 1:
  8,7 % / 0 / 0, todas 2,8 % (diferencias correladas: aproximado). Propuesta en el handoff de `CLAUDE.md`.
