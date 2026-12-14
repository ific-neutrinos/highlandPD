# Grid, producción y FNAL: justIN, workflows, tokens, persistent, compilación del módulo

Movido de CLAUDE.md el 23-nov-2026 (sin cambios de texto). Lo de la sección "Análisis nuevos (19-nov)" está en notes/analisis_produccion.md.

## Estado anterior (20-nov-2026)

Corriendo en FNAL (lanzadas el 20-nov con `nohup`, desde highlandPD con `98622d5`): `mu_candidates_minitrees.C` sobre `mc_big19.txt` → `mu_cand_big19v2.root` (variables nuevas) y `kaon_origin_minitrees.C` → `kaon_origin_big19.log`. Traer el root a `~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees/mc/`.

Módulo listo para el tag (highlandAnalysis `bc6e41d`, sin push): ventana de candidatos a mu 150-350 MeV/c (`MuCandidateLength: [21.20, 104.53]`), `SaveTrueAncestors` (antecesores de las partículas true guardadas fuera de la cadena del haz; las cadenas se rompían sobre todo en hijas de `neutronInelastic`: en 3 eventos, 105 enlazadas y 0 rotas) y `MuCandidateShowers` (código listo, apagado: +61 % de tamaño). Probado en FNAL con 10 eventos de MC: +4 % de tamaño, `count_module` sin incoherencias. Falta probar con datos.

Hecho por la tarde: prueba con datos (+9 % de tamaño, 0,254 MB por entrada), recompilación desde cero en FNAL (salida idéntica a la de antes de recompilar), las diez listas `filelist_mc_6GeV_v1_00`-`v1_09` completas y en el tarball, prueba corta en FermiGrid de MC y datos bien. Prestage de `v1_01`-`v1_03` aún lejos (`v1_01` 23 % en disco, `v1_02` y `v1_03` 0 %). **Producción de `v1_00` con el módulo nuevo lanzada (20-nov): workflow 23410**: recoger en `pdsp/mc/20261120v100`, copiar a persistent; será la muestra de referencia para la medida A (truth completa). Commits del tarball (para el tag, que el usuario quiere poner cuando se lance la producción completa): highland `50e0989` (develop), highlandPD `ca2e848`, highlandAnalysis `bc6e41d`. Nombre de tag propuesto, sin decidir: `dunesw_v09_56_00d00` en los tres.

Siguientes pasos (antiguos): prueba con datos (10 eventos), tag (recompilar highlandPD desde cero, tarball, prueba corta en FermiGrid, tags de highland, highlandPD y highlandAnalysis), producción de MC a 6 GeV por bloques (`v1_01`-`v1_03` primero: `check_locality.sh`, `submit.sh`, `collect.sh`, `to_persistent.sh`). Con `mu_cand_big19v2.root`: variables nuevas (Michel alrededor de la parada, lo que acaba en el inicio, media truncada, z de los extremos para los diverters) y origen de la K con toda la estadística.

### Compilación en FNAL (compila desde el 17-nov-2026)

- Push hecho de `phase2/minitrees` (highlandPD y highlandAnalysis) y del tag `pre-phase2`. Commits finales: highlandPD `25c54dc` (y la actualización de este fichero), highlandAnalysis `8388374`.
- Área de mrb del usuario: `/exp/dune/app/users/miagarc/larsoft/dunesw_v09_56_00d00` (dentro de Apptainer SL7 en dunegpvm). `srcs/` solo tiene `protoduneana` (v09_56_00d00 más 5 commits locales del usuario); highlandAnalysis se compila desde ahí. Su CMake busca highland y highlandPD en `$MRB_INSTALL/highland/{highland,highlandPD}` (ficheros `HIGHLANDConfig.cmake` y `HIGHLAND_PDConfig.cmake`, que generan sus builds).
- highland y highlandPD ya están compilados allí con la rama nueva, en el entorno de dunesw v09_56_00d00 (`-q e20:prof`). El `setup.sh` de highland solo carga sus productos fijos (los de dunesw v10) si `TBBROOT` y `ROOTSYS` están vacíos, así que hay que hacer el `setup dunesw ...` antes. Para compilar el módulo no hace falta cargar los `setup.sh` de highland y highlandPD.
- **Resuelto (17-nov-2026): compila e instala.** El fallo de `mrb i` en protoduneana (`CetAddTransitiveDependency.cmake`, "Unknown arguments" en el `find_package` de Pythia6 de nusystematics) venía de que mrb configuraba cetmodules v3_27_04 / cmake 3.27.4; larsoft v09_56_00 pide cetmodules v3_16_00 (y protoduneana cetbuildtools v8_20_00). mrb v4_04_06 no vale (el área pide mrb >= v5).
- Receta, en el `setup_larsoft.sh` del usuario (raíz del área): `setup mrb v5_19_12`, `setup cmake v3_22_2`, `setup cetmodules v3_16_00`, `setup dunesw v09_56_00d00 -q e20:prof`, `localProducts*/setup`, `mrbsetenv`. Además algún setup deja `/products/cmake/v3_27_4/bin/` (con `/` final) en el `PATH` por delante del de ups: el script define `fixcmake` (quita con `awk` los cmake que no son v3_22_2, sin tocar el `PATH` si queda vacío, y `hash -r`) y `checkenv`; repetirlos tras cada `mrbsetenv` (p. ej. `mrb z && mrbsetenv && fixcmake && checkenv && mrb i -j8`).
- Enlazado: la librería de duneprototypes se nombra `duneprototypes::ProtoDUNEDataUtils` (como en `protoduneana/Utilities/CMakeLists.txt`), commit `1193661` de highlandAnalysis (sin push; en FNAL se aplicó a mano con `sed`). El módulo compiló sin errores a la primera.
- Pendiente: tag `dunesw_v09_56_00d00` en highlandAnalysis y la receta en un README de highlandAnalysis (el `setup.backup` que la guardaba para v09_14 sigue en `pre-phase2`).
- Para ejecutar: `dEdxrestemplates.root` tiene que estar en el directorio de `lar` (o poner la ruta completa en `PIDFilename`).
- **Primeras pruebas (17-nov-2026)** con 10 eventos de MC de 6 GeV (`PDSPProd4a_protoDUNE_sp_reco_stage1_p6GeV_35ms_sce_datadriven_44121960_1087_...root`, stage1: el fcl de MC corre la etapa 2 de calibración): funciona de principio a fin. Tamaño por evento según `CosmicsMode`: 0 → 0,31 MB, 1 → 0,44, 2 → 0,57, 3 → 2,3, 4 → 9,4. Memoria ~3,5 GB.
- Rendimiento: al principio ~98 s/evento por `truthUtil.GetCompleteness` (backtracking de todos los hits en cada llamada): pureza y completitud desde la caché de `BuildEventCaches` (commit `64be7fd`), ~9 s/evento. Después, ~8,5 s en cualquier `CosmicsMode > 0` (0,4 s con 0) por las utilidades de protoduneana, que construyen las asociaciones de todo el evento en cada llamada: el módulo las construye una vez por evento con la misma lógica (`f582013`). Validado en FNAL: salida idéntica (`compare_module_minitrees.C`) y 0,69 s/evento en `CosmicsMode` 3 (~1,1 s con la etapa 2 de reco); por paso: backtracking ~0,25 s, cósmicos ~0,25 s, árbol ~0,1 s. Validar con `test/phase2/compare_module_minitrees.C(antes, después)` (compara los spills serializados; `IDÉNTICAS` si no cambia nada).
- Salida por pantalla: `Verbose` (por defecto true) da el flujo de cada evento con el tiempo de cada paso; `Debug` (false también en los fcl de MC y datos) solo el detalle por partícula (`e6af471`).
- Commits de highlandAnalysis del 17-nov (todos subidos y compilados en FNAL): `1193661`, `64be7fd`, `e6af471`, `f582013`, `aecaa6c`, `5f60dcf`, `9fd7ea3`, `5a583a7`, `d644fe2`, `5204000`, `255f9cf`. El push lo hace el usuario (remotos por SSH desde el 18-nov).
- Observado en esos 10 eventos (para mirar): sin beam slice en 4 de 10; el primario de la beam slice no coincide con la partícula true del haz en 3 de los 6 restantes.
- Datos: usar `CreateHighlandMiniTree_data.fcl` (con el de MC la recalibración de la etapa 2 sale como MC). `5f60dcf` configura `LifetimeCalibService` como producción (`UseCondbLifetime: true`, tag `v1.1`): sin eso devolvía 0 (`channel not found!`) y el dE/dx de los showers de la etapa 2 era `exp(x/0)`; las trazas no estaban afectadas.
- **Tamaño (decidido con el usuario, 17-nov-2026).** Desglose con `test/phase2/size_breakdown_minitree.C` (por diferencia de serialización). Por defecto ahora: cósmicos solo en eventos con beam slice (`CosmicsWithoutBeamSlice: false`: sin beam slice no hay análisis; se guardan EventInfo, Beam, DQ y truth para normalización y eficiencia); `CosmicsMode: 2` (completos los cósmicos con algún space point de su jerarquía a < 50 cm de un extremo de cualquier partícula de la beam slice: inicio y fin de trazas, inicio de showers, hasta `MaxGeneration` 10; el resto en resumen); traza forzada solo extremos, longitud y χ² (`SaveForcedTrackHits: false`; el χ² se calcula igual que antes); cósmicos completos con todo (como la beam slice); compresión LZMA (`CompressionSettings: 208`).
- Resultado: MC 2,3 → 0,25 MB/evento; datos (run 5768, 134 eventos, 70 con bunch, 49 con beam slice) 0,86 → 0,16 MB/entrada (21 MB/fichero). Estimación: datos 13.568 ficheros → ~285 GB; MC ~135.000 ficheros de ~10 eventos → ~320 GB. Lo que más pesa ahora en datos: `HitsNoCalo` de la beam slice (22 %), resumen de cósmicos lejanos (12 %), cósmicos completos (~40 %). Recortes posibles si hace falta: sin resumen de cósmicos lejanos, `HitsNoCalo` solo plano 2; `TVector3` → floats (Fase 4).
- Muestras de prueba en FNAL (xrootd): MC `PDSPProd4a_protoDUNE_sp_reco_stage1_p6GeV_35ms_sce_datadriven_44121960_1087_20210520T185003Z.root` (stage1, 10 eventos); datos `np04_raw_run005768_0002_dl10_reco1_40417823_0_20201221T133559Z_reco2_24902671_0_20211006T044511Z.root` (reco2, 134 eventos).
- Propuesta pendiente de respuesta del usuario: en el `setup.sh` de highland, usar el entorno de ups si ya hay un ROOT configurado y tomar `NLOHMANN_JSON_DIR` de ups (`${NLOHMANN_JSON_DIR:-$nlohmann_json_dir}`), para que el mismo script valga para v09 y v10.

### Pendiente

- **Muestra de ~100 ficheros en la grid con justIN (en curso, 17-nov-2026).** Objetivo: validar estabilidad, tiempo, tamaño medio y eventos por fichero. Scripts en `highlandAnalysis/justin/` (commits `43112ec` a `971eb88`, en `phase2/minitrees`; el push lo hace el usuario). En FNAL están en `srcs/protoduneana/protoduneana/singlephase/highlandAnalysis/justin/`. El usuario quiere ir paso a paso, explicando qué hace cada paso y qué debería salir.
  - Flujo único para datos y MC (decidido con el usuario): `make_filelist.sh <def> 100 lists/filelist_<mode>.txt` (URLs xrootd desde SAM; crea `${USER}_<def>_N100` con los mismos ficheros, por nombre) → `samweb --no-cert-auth prestage-dataset --defname=...` (en tmux) → `pack_runtime.sh lists pdsp_runtime.tar.gz` (con el entorno de mrb) → `justin-cvmfs-upload` (ruta guardada en `justin/tardir.sh`) → `submit.sh <mode> <N> $INPUT_TAR_DIR_LOCAL [nevents]` (`--monte-carlo N`; apunta `<wf> <mode> <fecha>` en `workflows.txt`) → `collect.sh <wf>` (mueve de `scratch/users/$USER/fnal/<wf>/` a `scratch/users/$USER/pdsp/<mode>/<AAAAMMDD>/`) → `summarize.sh <dir> lists/filelist_<mode>.txt`.
  - Por qué así: MetaCat tiene parte del MC de Prod4a (`pdsp_mc_reco`, sin datasets de 6 GeV) pero no los reco2 de datos (`reco-recalibrated`, v09_30_00). Todo está en cinta (enstore). Los ficheros se leen por xrootd, nunca se copian.
  - Definiciones de SAM usadas: MC `PDSPProd4a_MC_6GeV_gen_datadriven_reco1_sce_datadriven_v1_00` (prestage `miagarc_PDSPProd4a_MC_6GeV_gen_datadriven_reco1_sce_datadriven_v1_00_N100`), datos `miagarc_protodune-sp_runset_6GeV_reco2_v09_30_00_v0` (prestage `miagarc_miagarc_protodune-sp_runset_6GeV_reco2_v09_30_00_v0_N100`). samweb funciona tras `justin get-token` con `--no-cert-auth`. Prestage de las dos lanzado el 17-nov en tmux (`tmux attach -t prestage`); estado con `.(get)(fichero)(locality)` en `/pnfs` (`ONLINE_AND_NEARLINE` = en disco).
  - Tarball (86 MB): highland y highlandPD enteros menos `.git` (preferencia del usuario: seleccionar ficheros acaba fallando en la grid), el módulo (sin dependencias del área local), fcl, `dEdxrestemplates.root` y las listas. Subido a `/cvmfs/fifeuser4.opensciencegrid.org/sw/dune/6ff5ba2943ac4187f6bd86ace4e1fd28cabf63c6`. Rehacer y resubir si cambian código, fcl o listas (el jobscript no va en el tarball).
  - Comprobado: `justin-test-jobscript` (DID `monte-carlo-000001-000001`, el contador es el último número) y workflow 23295 (2 ficheros × 2 eventos, terminó bien): la imagen por defecto es SL7.9 (no hace falta `--image`), cada trabajo coge su línea, memoria 2,6-2,9 GB, salida idéntica a la local (`compare_module_minitrees.C`). justIN lanza algún trabajo de más, que acaba con `No files available`.
  - justIN añade `fnal/<wf>/<stage>/<lote>` al destino de `--output-pattern`: el destino es `https://fndcadoor.fnal.gov:2880/dune/scratch/users/$USER` con `--scope usertests` (`971eb88`, aún sin probar en un envío; el 23295 salió en `fnal/fnal/23295` y se movió a mano).
  - Los trabajos del 23295 corrieron en SURF (Ámsterdam): 182-187 s frente a 39 s en dunegpvm (setup 12-15 s frente a 2 s; lectura xrootd transatlántica). Ver con los ficheros enteros si hay que restringir sitios.
  - ROOT en la grid avisa `Missing FileEntry for /exp/dune/app/.../OutputManager.hxx` (autoparsing): los diccionarios de highland guardan la ruta absoluta de la cabecera y `ROOT_INCLUDE_PATH` no lo evita. No cambia la salida (comprobado). Arreglo de fondo en highland: generar los diccionarios con el nombre de la cabecera (la línea `NODEPHEADERS` comentada del CMake).
  - La prueba quedó en `scratch/users/miagarc/pdsp/mc/20261117/` (2 minitrees y 2 stats de 2 eventos): borrarla antes de la muestra de verdad, o `collect.sh` no moverá esos dos ficheros si caen en la misma fecha.
  - **18-nov:** prestage completo (los 200 ficheros `ONLINE_AND_NEARLINE`; el `samweb prestage-dataset` se quedó en errores de DNS, sin importancia). Prueba borrada. Lanzados: workflow **23321** (datos, 2 trabajos × 2 eventos, primera vez del fcl de datos en la grid) y **23322** (MC, 100 ficheros; el 23332 que se apuntó antes era una errata). 23321 bien: 2/2 trabajos, `collect.sh` sin mover a mano (destino de `971eb88` validado), 1,5 GB, 0,10 MB/evento; 82 s/evento porque `wall_s` incluye la inicialización de `lar` (~160 s) y solo había 2 eventos. `summarize.sh` lista los ficheros sin stats solo si son ≤ 10 o con `VERBOSE=1` (`896f738`, push pendiente). Lanzado **23323** (datos, 100 ficheros). Para validar la muestra: `test/phase2/count_module_minitrees.C("lista.txt")` (lista de ficheros o patrón): eventos marcados e incoherencias entre flags y contenido, instrumentación del haz, tamaño de beam slice y cósmicos y, en MC, si el primario de la beam slice es la partícula true del haz (si no: sin truth, descendiente, cósmico u otra; PDG; pureza y completitud). Probada solo con los minitrees sintéticos.
  - **MC 23322 (100 ficheros, 1.000 eventos):** 100/100 bien. Por trabajo: CPU 100-230 s, pared 470-2.250 s (lectura xrootd desde Europa: PIC, RAL...; `SITES` en `submit.sh`, nombre del sitio de FNAL sin confirmar). RSS de `time` 3,7-25 GB según el sitio, sin trabajos muertos: casi seguro un fallo de medida (GNU time 1.7), pendiente mirar `MemReport` en los logs. Salida 0,49 MB/evento (3-7,6 MB/fichero) → MC completo ~660 GB.
  - Recuentos (`count_module_minitrees.C`): sin incoherencias; 30 % sin beam slice (π+ 33 %, e+ 35 %, p 24 %, K+ 16 %, μ+ 8 %: solo un 6 % porque el haz acaba antes del TPC; como los μ casi siempre la tienen, se interpreta como Pandora en topologías complicadas, no como fallo del módulo). Primario = haz en el 60 % de los eventos con beam slice (μ+ 92 %, e+ 79 %, K+ 61 %, p 57 %, π+ 54 %); si no, descendiente 24 %, traza rota 9 %, cósmico 9 %. El minitree antiguo (pduneana) daba ~63 %. En e+ no salen descendientes porque las secundarias EM no se guardan en la truth.
  - Tamaño: el resumen de los cósmicos lejanos es el 28 % del fichero (578 cósmicos guardados por evento, 14 completos; ~490 B comprimidos cada uno, `AnaParticlePD` entero). Propuesto: resumen solo de primarios y más ligero. Pendiente de decidir con el usuario.
  - **Plan para seguir (acordado el 18-nov, antes de una reunión del usuario).** La muestra de 100 ficheros de MC está validada (arriba). Decidido: **no recortar nada de los cósmicos todavía**. Antes se estudia la eficiencia de reconstrucción y selección de los kaones con una muestra grande de MC (~10.000 ficheros, ~100.000 eventos), para saber qué información de los cósmicos hace falta (¿se pierden K+ o sus μ+ porque Pandora los deja fuera de la beam slice o los marca como cósmicos?). Comprobado que se puede con la configuración actual: la truth guarda la cadena completa del haz (`MCMaxGeneration` 100, trayectorias de K±) y todos los PFParticles fuera de la beam slice se guardan (completos o en resumen) emparejados con esa truth.
    1. Usuario, en FNAL: `make_filelist.sh <def MC> 10000 lists/filelist_mc10k.txt` (en tmux: son 10.000 llamadas a samweb) y prestage de la definición que crea. Son decenas de TB desde cinta.
    2. Claude: jobscript con varios ficheros por trabajo (~5, una salida por fichero, sin cambiar `collect.sh`/`summarize.sh`; subir `WALL_SECONDS` a ~8 h) y macro con lo que le pasa a cada K+ true de la cadena del haz y a su μ+: en la beam slice (primario, hija), en un PFParticle fuera de ella (`IsClearCosmic`, otro slice, completo o en resumen) o sin reconstruir. Probarla con los 100 ficheros de `pdsp/mc/20261118`.
    3. Restringir sitios antes del envío grande (`SITES` en `submit.sh`, `ab06acf`): el sitio de FNAL en justIN es `US_FNAL-FermiGrid` (confirmado en la web de justIN, 18-nov; los nombres son los de `GLIDEIN_DUNESite`, p. ej. `UK_QMUL`, `NL_SURFsara`).
    4. Salida (~50 GB) a `/pnfs/dune/persistent/users/$USER` (el scratch se purga); mirar la cuota.
    5. Después: eficiencia de la selección de `secondaryKaon` sobre esos minitrees (árbol `truth`), separando pérdidas de reconstrucción y de selección. Con eso, decidir qué guardar de los cósmicos (propuesta aparcada: resumen solo de primarios y más ligero).
    - **23323 (18-nov):** el contador 17 (`run005770_0085`) falla siempre en el evento 124878, que no tiene `pandoraTrack` en el reco2: `pandoracali` lanza `ProductNotFound` y `lar` aborta; justIN lo reintenta hasta pausar el workflow. Arreglo en highlandAnalysis `504da75`: `MissingProductFilter` al principio del path `reco` (datos y MC) y el módulo guarda esos eventos marcados (`HasPandora = false`, `EmptyEvent = true`). Compilado en FNAL y probado en local con `run005770_0122_dl6` (otro de los fallidos): acaba bien; el evento 180093 no tiene ni `hitpdune` (nada de reco1). `3d2782f`: `submit.sh` pasa `LIST`. Resultado de 23323 (`summarize.sh`): 91/100 bien, 0,21 MB/evento, 13,6 s/evento de pared (lectura xrootd lejana), memoria de `time` 22 GB (no creíble: el trabajo fallido tenía 1,7 GB). Fallaron los contadores 13, 17, 19, 23, 43, 57, 81, 82 y 91 (líneas +1 de `filelist_data.txt`, que tiene cabecera); los 100 ficheros son del run 5770 (la lista no es representativa de los datos). Relanzados los 9 con `LIST=filelist_data_retry.txt` y tarball nuevo (18-nov, número de workflow en `workflows.txt`): falta `collect.sh`, `summarize.sh` y `count_module_minitrees.C` sobre los 100.
    - **23323 + 23325 (relanzados): 100/100 bien** (13.177 eventos, 0,21 MB/evento). `VmHWM` real de `lar` 1,5-1,7 GB (el 22 GB era GNU time). PID del haz a 6 GeV: un solo grupo por evento (e/μ/π, K o p); con trigger malo los Cherenkov están a 0 y sale protón: `count_module_minitrees` cuenta las hipótesis solo con trigger bueno (`71dff3c`).
    - **Estudio de K+ (18-nov) con los 100 de MC** (`kaon_fate_minitrees.C`): de 177 K+ secundarios, 31 % en eventos sin beam slice, 28 % absorbidas en otra partícula de la beam slice, 24 % emparejadas en ella, 7 % fuera. μ de K+: 53 % en la beam slice, 20 % fuera (la mitad en resumen). `cosmic_criteria_minitrees.C` probó criterios para guardar completos cósmicos (cilindro/extremos alrededor de la beam slice, momento por rango ~236 MeV/c, puntuación de Pandora del slice, slice cercano): ninguno separa (la actividad del haz fuera de la beam slice está en ~8 slices por evento; `TestBeamScore` casi siempre -999 o ~-1; el rango cuesta ~5x cósmicos completos). Decidido: para la muestra de 10k ficheros, volcado completo de los eventos de MC con un K+ secundario (`FullDumpTruePDGs: [321]` en el fcl de MC, highlandAnalysis `c362022`; `AnaEventInfoPD::FullDump`, highlandPD `3fd8c9d`) y afinar el criterio para datos después con esa muestra. Jobscript con `FILES_PER_JOB` y `VmHWM` (`0356f1b`).
    - **Estado (18-nov, noche): muestra grande de MC lanzada (23337), los 1.462 lotes aún `unallocated` (en cola) al cerrar.**
      - Lista: `lists/filelist_mc_6GeV_v1_00.txt` en FNAL (7.307 URLs de los 7.331 de `PDSPProd4a_MC_6GeV_gen_datadriven_reco1_sce_datadriven_v1_00`; 24 sin URL en SAM). `make_filelist.sh` no pudo crear la definición `_N7331` ("Argument list too long"; arreglado en `4334aae`: bloques de 500, o la original si la lista la cubre). Prestage lanzado con la definición original, pero `check_locality.sh` (`0188539`) dice que los 7.307 ya estaban `ONLINE_AND_NEARLINE`: no hace falta esperar.
      - Workflow **23328**: los 100 ficheros de MC de 23322 con el módulo nuevo (`FullDumpTruePDGs: [321]`), `FILES_PER_JOB=5`, 20 trabajos (26 finished y 4 processing al cerrar: justIN lanza de más). Al acabar: `collect.sh 23328 mc 20261118fd` (otra carpeta: los nombres coinciden con los de `pdsp/mc/20261118`), `VERBOSE=1 summarize.sh .../pdsp/mc/20261118fd lists/filelist_mc.txt` (esperado 100 bien, `VmHWM` ~2-3 GB, ~1,3 MB/evento: en local un evento con volcado completo pesa ~7 MB) y `kaon_fate_minitrees.C` (sección nueva: K y mu en eventos sin beam slice con `FullDump`).
      - **23328 (80 de 100 ficheros, 4 lotes colgados en `processing`):** 0 fallos, 1,0 MB/evento, 43 s/evento. Pero `VmHWM` de `lar` 12-26 GB, y depende del nodo, no del fichero ni del `FullDump`: `tdm006.pic.es` 22-26 GB, `tds434.pic.es` y Manchester 12-14 GB; `time` coincide, así que los 3,7-25 GB "según el sitio" del 23322 tampoco eran un fallo de medida. En dunegpvm el fichero peor (`_823_`, 10 eventos) da `MemReport VmHWM = 457 MB`. Sin explicar (¿hilos o arenas de `malloc` según los núcleos del nodo? ¿buffers de xrootd?); falta ver el `MemReport` de art en el log de un trabajo de PIC. Lanzado **23335**: 4 trabajos × 5 ficheros (las 20 primeras líneas de `filelist_mc.txt`) solo en `US_FNAL-FermiGrid`, para medir la memoria donde irá la producción grande. Al acabar: `collect.sh 23335 mc 20261118fnal` y `summarize.sh`. Si `VmHWM` < ~4 GB (se pide `--rss-mib 5000`), lanzar la producción grande; si no, investigar antes (probar `MALLOC_ARENA_MAX=2`, apuntar `nproc` y `Threads` en los stats).
      - **23335 (FermiGrid): 20/20 bien**, 9,2 s/evento (peor 12,6), 0,93 MB/evento, `VmHWM` media 3,85 GB y máxima 4,13 GB, casi constante entre ficheros (el triple de 1,3 GB y aún sin explicar frente a los 0,46 GB de dunegpvm; no bloquea). Decidido: producción grande solo en FermiGrid con `RSS_MIB=6000` (5000 deja poco margen) y `WALL_SECONDS` por defecto (4 h; un lote de 5 ficheros tarda ~20-30 min). Salida estimada ~68 GB. `kaon_fate` sobre los 80 ficheros del 23328: `FullDump` localiza todas las K de los eventos sin beam slice; fracciones como en el 23322; el μ es hija de la K en Pandora solo en 5 de 19 parejas en la beam slice (mirar en `secondaryKaon`).
      - **Producción grande lanzada: workflow 23337** (18-nov): 1.462 trabajos × 5 ficheros, solo `US_FNAL-FermiGrid`, `RSS_MIB=6000`, `WALL_SECONDS` 4 h, tarball `/cvmfs/fifeuser3.opensciencegrid.org/sw/dune/57b33a99c4840facc7fa8baabc9d7183f49c28b9` (en `tardir.sh`). Recoger con `collect.sh 23337 mc 20261118big` (no la carpeta por defecto: `pdsp/mc/20261118` tiene los 100 del 23322), luego `summarize.sh` con `lists/filelist_mc_6GeV_v1_00.txt`, copia a `/pnfs/dune/persistent/users/miagarc` y `kaon_fate_minitrees.C`.
      - Si 23328 sale bien: tarball nuevo con la lista grande (`pack_runtime.sh lists`, `justin-cvmfs-upload`, `tardir.sh`) y `SITES=US_FNAL-FermiGrid FILES_PER_JOB=5 WALL_SECONDS=28800 LIST=filelist_mc_6GeV_v1_00.txt ./submit.sh mc 1462 $INPUT_TAR_DIR_LOCAL` (~73.000 eventos, ~95 GB). Mirar antes la cuota de `/pnfs/dune/persistent/users/miagarc` (el scratch se purga).
      - Después: `kaon_fate_minitrees.C` y `cosmic_criteria_minitrees.C` sobre la muestra grande para elegir el criterio de cósmicos para datos (en eventos con `FullDump` todo está completo: `cosmic_criteria` aún no los distingue; adaptarla). Volcado completo pendiente de aligerar si pesa mucho (p. ej. hits solo del plano 2 en los cósmicos).
    - **19-nov: muestra grande de MC (23337) terminada y analizada.** `pdsp/mc/20261118big` en scratch (14.614 ficheros): 7.307/7.307 bien, 73.070 eventos, 10,9 s/evento, `VmHWM` media 3,97 GB y máxima 6,88 GB (por encima de `RSS_MIB=6000` sin que muriera ninguno: dar más margen si se relanza), 0,96 MB/evento (~70 GB). **Falta la copia a `/pnfs/dune/persistent/users/miagarc/pdsp/mc/`** (con `xrdcp`/`ifdh cp`, no `rsync` por NFS) antes de que se purgue el scratch.
      - Cómo se leen en FNAL: lista `mc_big.txt` en `highlandPD` (URLs `root://fndcadoor.fnal.gov:1094/pnfs/fnal.gov/usr/dune/...`, de `ls /pnfs/dune/... | sed`), macros con `nohup ... > log 2>&1 &`. El aviso `Plugin version SecClnt ... secztn` de xrootd es inofensivo. Ritmo: ~650 MB/min (~7 eventos/s) por macro; una pasada entera ~1,5-2 h. Las macros ya no llaman a `TChain::GetEntries()` (abría los 7.307 ficheros antes de empezar) y escriben `[avance]` por `std::cerr` (`minitree_loop.h`, `e137230`). Para ver el avance de una macro antigua: `rchar` de `/proc/<PID de root.exe>/io`.
      - Macros (`test/phase2/`, todas con test de eventos hechos a mano): `kaon_fate`, `kmu_pairing` (`5445b0a`, `which` 0 todos, 1 normales para el fondo, 2 volcado), `cosmic_criteria` (`which`; emula `CosmicsMode 2` en los eventos con `FullDump`; percentiles de la puntuación de Pandora sin los -999, `0c166a8`; criterios nuevos (f) candidato a mu = traza con p de rango (muón) en [180, 300] MeV/c y un extremo a < R de la trayectoria de la beam slice, y (g) entorno del mu = (f) con 50 cm más todo lo que pase a < R de un extremo de un candidato a mu, `c658618`).
      - **Resultados (6 GeV, 73.070 eventos):**
        - K+ secundarias: 11.395 (~16 por 100 eventos); 51 % acaban en inelástico, 49 % se desintegran (5.573); 67 % de esas dan un mu (3.730; lo esperado por los BR: el 45 % de los 100 ficheros era estadística). K+ del haz: 2.631 (3,6 %).
        - Un tercio de los eventos sin beam slice, con un tercio de las K y de los mu. En MC no son eventos vacíos (prueba de `EmptyEventFinder`): es Pandora. Con beam slice, ~13 trozos de la cadena del haz por evento quedan fuera, en ~9 slices, con 24 hits de media.
        - El mu: ~76 % es un PFParticle propio (beam slice 34 %, fuera 12 %, eventos sin beam slice 30 %), ~21 % dentro de otra partícula, ~2 % sin reconstruir. Fuera de la beam slice suele estar partido (el PFParticle emparejado tiene 50-67 % de sus hits).
        - La K: ~45 % PFParticle propio, ~46 % dentro de otra partícula (casi siempre la traza del haz): hace falta un buscador de quiebros propio.
        - K y mu en la beam slice: 1.588 parejas; el mu es hija de la K en Pandora en 326 (20,5 %), el 9 % de todos los mu: techo de la selección de la tesis antes de cortes. Con la K como PFParticle propio en la beam slice (776 parejas): mu hija única 22 %, en la beam slice colgando de otra 41 % (mediana 7,5 cm del final de la K; 17 % al revés), dentro de la traza de la K 13 %, dentro de otra 13 %, fuera 9 % (mediana 129 cm).
        - p de rango de los mu de K+ emparejados: mediana 229 MeV/c, cuartiles 205-310, 10 % < 152 (partidos) y 10 % > 508 (unidos a otra cosa). La ventana de la tesis (221-245) se queda con ~1/3.
        - Selección aproximada (sin chi2, ángulo, FV ni correcciones): "hija" 54 de señal (7 %) y 0,012 de fondo por evento; "vecino" 128 (16,5 %) y 0,089 (eventos normales; casi igual con todos). 2,4x señal por 7,4x fondo: no compensa sin mejor identificación del mu (Michel, Bragg, la K parada en el inicio del mu). Pendiente (no hecho, el usuario quiere decidirlo): desglose del fondo por PDG true de los candidatos a mu y K.
        - Cósmicos, eventos normales (20.000): por evento 106 slices de fuera, 164 jerarquías (4 completas), 560 PFParticles. Emulación de `CosmicsMode 2` validada (99,7 %). Coste en PFParticles por evento que pasan a completos: (c) solo p de rango 177; (e) slice cercano 50 cm 31; (d) puntuación p99 6 (recupera 25 % de los hits de la cadena del haz de fuera); (f) 0,04 (20 cm) y 0,33 (50 cm); (g) 0,7-1,9 (10-30 cm).
        - Cósmicos, eventos con volcado (4.562): 452 mu de K+ fuera de la beam slice, 164 (36 %) completos con `CosmicsMode 2` y 288 en resumen. Recuperan de los 288: (c) 189 (66 %), (d) p95 o (e) 112, (e) 50 cm 77, (b) 50 cm 49, (d) p99 46. Los mu de fuera están lejos de la beam slice: anclar a ella es débil. Falta `cosmic_fd_big_fg.log` (con (f) y (g); estaba corriendo al cerrar).
        - Con los minitrees nuevos la selección de la tesis coge 10-16 parejas de fondo con la K fuera de la beam slice en 73.000 eventos (no se toca: ver abajo).
    - **Antes de rehacer el tarball (una sola vez, con todos los cambios del módulo de esta ronda):**
      - Hecho, sin probar en la grid: `EmptyEventFinder` (highlandAnalysis `727838f`, highlandPD `49badcb`). `EmptyEvent` como `protoana::ProtoDUNEEmptyEventFinder` (< 10 space points de `reco3d` en una caja en la entrada del haz; datos x [-40,-10], y [400,440], z [30,50]; MC x [-45,-15], y igual, z [20,40]); `AnaEventInfoPD::NBeamRegionSpacePoints` (-1 sin `reco3d`, -999 sin rellenar) y `MissingReco` (lo que antes el módulo ponía en `EmptyEvent`); `count_module_minitrees` los cruza con la beam slice y, en MC, con si el haz true acaba antes del TPC. Los minitrees antiguos no lo usaban. Compilado y probado en FNAL con 10 eventos de cada muestra: `reco3d` está en datos y MC, ~0,01 s/evento; datos: trigger malo 0 space points, 3 de 7 buenos con actividad y sin beam slice, 1 vacío con beam slice; MC: ninguno vacío, 5 de 10 sin beam slice.
      - Hecho, sin compilar: sin los mensajes `FBM ... not found in list` (highlandAnalysis `8c004e5`: se silencia `std::cout` en las tres llamadas a `GetActiveFibers`; mismos valores).
      - **Hecho, sin compilar: criterio de cósmicos (i)** (highlandAnalysis `249b8cd`, highlandPD `6f49b1c`). Elegido con los logs `cosmic_*_hik` (19-nov): de los 288 mu de K+ en resumen, (i) a 150 cm recupera 101 (59 % de los 452 completos en total) por +5,5 PFParticles completos por evento; (h') 111 por 23; (i) 100 cm 81 por 2,7; (k) 47; anclar a la beam slice ((f), (g)) <= 16. Los mu en resumen están a una mediana de 129 cm de la beam slice y 91 del eje; techo: solo el 33 % es traza, en la ventana y se para (partidos o unidos a otra cosa). En el módulo: `MuCandidates` (desde `CosmicsMode` 2), traza con longitud en `MuCandidateLength` [31,76, 82,00] cm (p de rango de mu 180-300 MeV/c con `pdAnaUtils::ComputeRangeMomentum`), un extremo a > `MuCandidateStopMargin` 10 cm de las caras de `ActiveVolume` y un extremo a < `MuCandidateAxisRadius` 150 cm del eje (segmento de `BeamVolume*`); jerarquía entera completa. `MuCandidatesWithoutBeamSlice: true`: en eventos sin beam slice se guardan solo esas jerarquías (coste sin medir). `AnaParticlePD::CosmicCriteria` (bits 1 cerca de la beam slice, 2 volumen del haz, 4 candidato a mu; -999 en la beam slice) se rellena siempre desde `CosmicsMode` 2, también con volcado completo.
      - Decidido (19-nov): **`FullDumpTruePDGs: [321]` se queda en el MC** (sirve para la eficiencia); los análisis emulan un evento normal con `CosmicCriteria`.
      - Al relanzar, comprobar (macros listas): `count_module_minitrees.C` (sección "Cósmicos por criterio del módulo": completas por evento y cuántas solo por el candidato a mu; sin beam slice: eventos con alguna jerarquía, tamaño, incoherencias, pureza en MC; en MC con volcado y sin beam slice, fracción de mu de K+ que se guardarían y con su K en la misma jerarquía); `cosmic_criteria_minitrees.C` (bit 1 y bit 4 frente a la emulación; con `CosmicCriteria` la emulación de "hoy" es CosmicsMode 2 o (i)); `size_breakdown_minitree.C` (cósmicos por grupo: en resumen, cerca de la beam slice, solo candidato a mu, sin beam slice, volcado). Test: `test_count_module_crit.C`.
      - Decidido: el volcado completo no se aligera.
      - **Relanzamiento (19-nov), tarball nuevo con todos los cambios de la ronda** (`tardir.sh` en FNAL), solo `US_FNAL-FermiGrid`, `RSS_MIB=7000`:
        - **MC 23381** (100 ficheros, `pdsp/mc/20261119`): 100/100, 10,8 s/evento, `VmHWM` 3,9 GB (máx. 4,7), 1,06 MB/evento (+6 % frente al 23328). `CosmicCriteria` validado: bit 4 idéntico a la emulación de (i) 150 cm (1.197 jerarquías, 0 desacuerdos); bit 1: 2.681 de acuerdo, 5 solo módulo, 1 solo emulación; emulación de hoy 99,8 %; sin incoherencias. Coste: con beam slice 1,5 jerarquías (5,4 PFParticles) por evento solo por el candidato a mu; sin beam slice el 96 % de los eventos guarda alguna, 4,2 jerarquías (17 PFParticles) por evento, casi todo fondo (pureza 3 % en eventos con volcado). En disco: 3,2 % candidatos con beam slice, 2,2 % sin beam slice; el volcado, 42 % del fichero. Mu de K+ en eventos con volcado sin beam slice: 4 de 12 se guardarían (techo esperado ~1/3), la K en la misma jerarquía en 1 de 4. `EmptyEvent` en MC: 6 de 1.000; de los 81 con el haz acabando antes del TPC solo marca 4.
        - **Datos 23380** (100 ficheros, `pdsp/data/20261119`): 100/100 a la primera, 13.177 eventos, 2,1 s/evento, `VmHWM` 2,0 GB (máx. 2,4), 0,234 MB/evento (+11 % frente a 0,21; datos completos ~420 GB). Candidatos a mu: con beam slice 1,25 jerarquías (4,5 PFParticles) por evento; sin beam slice el 94 % de los eventos guarda alguna, 3,3 (13,8 PFParticles); en disco 3,5 % + 5,4 %. Se deja `MuCandidatesWithoutBeamSlice: true` también en datos. `EmptyEvent` en datos (7.151 eventos con bunch): sin beam slice y no vacíos 1.915 (26,8 %), sin beam slice y vacíos 104, **vacíos con beam slice 118** (¿primario que no entra por la caja?: mirar en el análisis con la traza del haz); los vacíos de verdad son casi todos de trigger malo (DQ malo 45,7 %, 4.837 con 0 space points). PID del haz con trigger bueno: e/mu/pi 83 %, p 12 %, K 5,1 %. 9 eventos `MissingReco`.
        - **MC grande 23390** (19-nov): 1.462 trabajos × 5 ficheros, `LIST=filelist_mc_6GeV_v1_00.txt`. Recogido en `pdsp/mc/20261119big` (scratch, sin copiar a persistent): 7.307/7.307 bien, 73.070 eventos, 12,9 s/evento (peor 40), `VmHWM` media 3,97 GB y máxima 6,96 GB (justo en `RSS_MIB=7000`: subir a 8000 si se relanza), 1,01 MB/evento (~74 GB). Lista `mc_big19.txt` en `highlandPD` (FNAL). Lanzadas con `nohup` (19-nov, noche) `count_module`, `kaon_fate` y `cosmic_criteria` → `count_big19.log`, `kaon_big19.log`, `cosmic_big19.log`. **Resultados (20-nov), todo como con los 100 ficheros:**
          - `count_module`: sin incoherencias; sin beam slice 33,7 %; primario = haz 59,4 %. Candidatos a mu: con beam slice 1,54 jerarquías (5,4 PFParticles) por evento solo por el bit 4; sin beam slice el 97,3 % de los eventos guarda alguna, 4,48 (18,8 PFParticles), pureza 0,1 % en eventos normales. Mu de K+ en eventos con volcado sin beam slice: 462 de 1.302 (35,5 %) se guardarían, con su K en la misma jerarquía 74 (16 %); 173 (13 %) sin PFParticle. `EmptyEvent`: 359 (0,5 %); de los 5.897 con el haz acabando antes del TPC solo marca 280; **206 vacíos con beam slice** (como los 118 de datos: mirar con la traza del haz). 343 eventos sin partícula true del haz.
          - `kaon_fate`: idéntico a la 23337 (mismos ficheros; (i) no cambia la reco). En los eventos con K+ secundario todo va completo por el volcado, así que "en resumen" vale 0.
          - `cosmic_criteria`: bit 1 196.953 de acuerdo, 719 solo módulo, 15 solo emulación; bit 4 84.702, 2 y 6 (bordes de cortes, no se persiguen); emulación de `CosmicsMode 2` 99,8 %. Mu de K+ fuera de la beam slice con volcado: 265 de 452 completos hoy (antes de (i), 164: (i) recupera 101, lo previsto). De los 187 que quedan en resumen solo 9 son traza, en la ventana y parados; mediana 136 cm a la beam slice. Lo que más recuperaría: (c) 89 por 17,7 jerarquías por evento, (d) p95 o (e) 60 por 15, (a)/(b) 50 cm 30-38 por ~2,5. Propuesto dejarlo así.
          - Macros arregladas tras estos logs (sin cambio de números): `cosmic_criteria` imprimía globales, no por grupo, los eventos con objetivos, los cuantiles de puntuación y de p de rango y los -999 (ahora por grupo; los umbrales de (d) siguen con los dos grupos juntos); en `kaon_fate` la línea de `IsClearCosmic` se llama "fuera (completo o en resumen): IsClearCosmic" (cuenta sobre completos + resumen, no era un subconjunto de "en resumen").
          - Los 70 GB de `pdsp/mc/20261118big` no se copian a persistent (decisión del usuario): se pueden borrar.
      - Decidido no tocar por ahora: `BeamTrackTime` (no lo usa nadie), lista de datos más representativa, memoria en la grid, `ConvertProcess` de K- (más adelante). Tag `dunesw_v09_56_00d00` y README de highlandAnalysis cuando el módulo esté listo para la producción completa.
      - 3 y 7 GeV: los cortes de calidad ya estaban en `pdUtils.parameters.dat` (1, 2, 3, 6 y 7 GeV); sus medias difieren de las de 6 GeV en 1-2 cm, así que el fcl vale para todas (un solo tag). Dirección del eje medida con `test/phase2/beam_axis_minitrees.C` (con test) en 21 ficheros de MC (210 eventos, copia local en `~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees/mc`; en FNAL `/exp/dune/data/users/miagarc/minitrees/dunesw_v09_56_00d00_2026_claude/mc`): la truth y la instrumentación cruzan z = 0 en (-30,5, 423) con dirección (-0,184, -0,197, 0,963), a 0,4° del fcl. El primario reco (posiciones sin corregir de SCE) empieza a z ≈ 30 cm con 7° de desvío inicial, pero su final queda a ~8-10 cm (mediana) del eje hasta z = 300 cm: es una distorsión local, no se separa. **El fcl no cambia.** Confirmado en FNAL con 20.000 eventos de `mc_big19.txt` (20-nov): truth e instrumentación en (-30,8, 422,6), a 0,4° del fcl.
      - **Plan (20-nov, decidido con el usuario):** producción solo a 6 GeV, pero el tag ya vale para 3 y 7 GeV; datos después: primero MC, para ver si todo es viable a gran escala. Antes del tag: dirección del eje, recompilar en FNAL, tarball nuevo, prueba corta, y tags de highland, highlandPD y highlandAnalysis sobre los commits del tarball. highlandAnalysis `6ea1d80` (sin push): README, `RSS_MIB` 8000 por defecto, comentario del eje en el fcl.
      - **Espacio:** `/pnfs/dune/persistent/users` hasta 5 TB por usuario (vacío el 20-nov): copia maestra de los minitrees. `/exp/dune/data` ~1 TB por usuario (196 GB usados; 62 TB en total, 65 % lleno), NFS sin acceso desde la grid: muestras de trabajo para las macros. `physicsgroups` ~50 TB por grupo si hace falta. `xrdcp` de scratch a persistent da `[3010] Access denied`: el token de DUNE solo tiene `storage.create:/scratch/users/miagarc` (y áreas de jobsub), no persistent. **Nunca copiar por NFS hacia dCache** (norma de DUNE, recordada en Slack el 20-nov). La submuestra `20261119big` se salva con `xrdcp` de scratch a `/exp/dune/data/users/miagarc/pdsp/mc/20261119big` (solo hace falta leer de dCache). Las muestras son privadas (decisión del usuario): nada de data management. **Escribir en persistent (20-nov):** el token de `htgettoken -i dune --vaultserver htvaultprod.fnal.gov -r interactive` sí tiene `storage.create`/`storage.modify:/persistent/users/miagarc` (el de por defecto no; `--scopes` no lo da). El `xrdcp` del contenedor SL7 no usa tokens (aviso `SecClnt v5.1.0 ... secztn`): se autentica con el proxy de `/tmp/x509up_u<uid>`, que `justin get-token` sobrescribe con uno de justIN (`justin-jobs-no-roles`): de ahí los `Access denied`. Subir por WebDAV con `curl` y el token: `highlandAnalysis/justin/to_persistent.sh <origen> <destino>` (`86b525b`, `085c5cf`; origen local o `/pnfs`, salta lo ya copiado, renueva el token). Validado a mano con `curl` (20-nov): hace falta `-L --location-trusted` (la puerta responde 307 y manda los datos al pool; sin eso queda un fichero vacío); subida 201, borrado 204. Pendiente: correr el script sobre `20261119big` (log `to_persistent_big19.log`) y medir el ritmo para la producción grande.
      - **Producción de MC a 6 GeV (20-nov):** `PDSPProd4a_MC_6GeV_gen_datadriven_reco1_sce_datadriven_v1_01`-`v1_09`: 4.891, 1.789, 11.628, 6.167, 4.870, 11.624, 6.987, 5.843 y 9.476 ficheros (63.275, ~633.000 eventos, ~630 GB de salida; con `v1_00`, ~706.000 eventos y ~700 GB). Estaban en cinta: prestage por bloques, lanzado `v1_01`-`v1_03` (tmux `prestage6`). Listas `lists/filelist_mc_6GeV_v1_<v>.txt` en marcha (tmux `listas6`, `SAMWEB_OPTS=--no-cert-auth`). Plan: cuando un bloque esté en disco (`check_locality.sh`) y haya tag, `submit.sh` por definición en FermiGrid, `collect.sh` a una carpeta por definición, `to_persistent.sh`; mientras, prestage del bloque siguiente.
      - Tokens en FNAL: `setup_larsoft.sh` hacía `htgettoken -r interactive` siempre, y con ese token SAM responde "Username 'interactive' is not registered". Versión nueva con `PD_TOKEN` (justIN por defecto, `interactive` para `to_persistent.sh`): `highlandAnalysis/justin/setup_larsoft.example.sh` (`de92335`). samweb siempre con `--no-cert-auth`. Una dunegpvm para cada token.
      - **Copia de `20261119big` a persistent hecha (20-nov)** con `to_persistent.sh`: 7.307 minitrees y 7.307 stats en `/pnfs/dune/persistent/users/miagarc/pdsp/mc/20261119big`; ~113 ficheros/min, ~1,1 GB/min (la producción, ~10 h). Las de scratch (`20261119big`, `20261118big`) se pueden borrar.
    - Push hecho (19-nov) de highlandAnalysis `249b8cd` y de highlandPD hasta `085f874`; lo posterior es solo este fichero. El push lo hace el usuario.
- Lista en orden que se seguía (17-nov), pasos 1-4 hechos: 5) etapa 2 en los datos reco2: **decidido (17-nov) que sí se recalcula** (se queda como está en `CreateHighlandMiniTree_data.fcl`, aunque sea ~0,7 de ~1,05 s/evento); sigue abierto si el cambio de `CalAreaConstants` del fcl de datos es a propósito; 6) quitar los mensajes `FBM XBPF0226xx not found in list` (hecho el 19-nov, `8c004e5`); 7) README de highlandAnalysis con la receta del entorno y tag `dunesw_v09_56_00d00`.
- Bug de highland en `ConvertProcess` (`"kaon.Inelastic"`, ver Fase 4): hace falta para los procesos de la cadena del K-.
- `BeamTrackTime` se guarda como `GetT0Sec() + 1e-9·GetT0Nano()`: en un double, los nanosegundos solo se resuelven a ~0,2 µs. No lo usa nadie: se deja así (19-nov).
- `TrueID` de los hits es el `trackID` del backtracker tal cual (negativo para secundarios de showers EM).
- Medir la dirección del eje del haz en datos y MC, y fijar los puntos de entrada para momentos distintos de 6 GeV.
- Los análisis de highlandPD aún no usan la información nueva.


## 3 y 7 GeV (30-nov, decisión del usuario: prestage para B a otras energías)

- Definiciones (del usuario): `PDSPProd4a_MC_7GeV_reco1_sce_datadriven_v1`, `PDSPProd4a_MC_3GeV_reco1_sce_datadriven_v1_00`,
  `_v1_01`, `_v1_02` (ojo: sin `gen_datadriven`, a diferencia de 6 GeV). Listas: `lists/filelist_mc_7GeV_v1.txt`,
  `filelist_mc_3GeV_v1_0X.txt` (make_filelist con N = 1000000: toda la definición). Prestage de uno en uno (7 GeV primero).
- Motivación (tablas de `tools/g4models`, K+ por interacción de pi+ en Ar frente al nominal): a 7 GeV la separación entre
  modelos es la misma que a 6 (Bertini +20 %, FTF 11.2 ~-33 % extrapolado; el nominal 10.6 ya es FTF puro por encima de 6 GeV):
  aporta una medida independiente y la tendencia. A 3 GeV todos coinciden dentro del 3 % (todo Bertini): punto de control de
  lo común (transporte, eficiencia, detector).
- Antes de la producción: revisar `BeamVolume*` del módulo y los cortes de calidad del haz del análisis (ajustados a 6 GeV);
  tabla de la 11.2 a 7 GeV con `tools/g4models/run_fnal.sh`.
- **Revisión del 1-dic:** `BeamVolume*` y `MuCandidateAxisRadius` valen (el eje es el mismo; las medias de calidad de 7 GeV
  difieren < 1 cm de las de 6 y el radio es de 50 cm). **Lo que no valía: `NominalBeamMom: 6.0` fijo en
  `CreateHighlandMiniTree_mc.fcl`**, que elige la PID de la instrumentación del haz en el módulo (`GetPID(beamEvent,
  fNominalBeamMom)`: no se rehace después) y los cortes de calidad del haz del análisis (`GetBeamQualityCuts`, por
  `NominalBeamMom` del evento; los de 7 GeV ya están en `pdUtils.parameters.dat`). Arreglado sin tocar el fcl ni el tarball
  (highlandAnalysis `99c79c6`): `submit.sh` toma `BEAM_MOM` del nombre de la lista (`<N>GeV`; obligatorio si no lo lleva,
  como en `retry_<wf>.txt`) y el jobscript lo añade al final de su copia del fcl (la línea "NominalBeamMom:" queda en el log
  de cada trabajo). La lista de 7 GeV no está en el tarball `0808ff92`: hace falta tarball nuevo.
- **Prueba de 7 GeV (1-dic, workflow 23619, 2 trabajos x 5 ficheros, `pdsp/mc/20261201_7GeV_test`):** 10/10 bien, 10 eventos
  por fichero, 13,6 s/evento (6 GeV d01: 12,2-12,4), `VmHWM` máx 4,47 GB, 1,83 MB/evento (6 GeV d01: 1,76): la producción
  entera (27.286 ficheros, ~273.000 eventos) serían ~500 GB. Análisis local sobre los 10 minitrees: `beam_nominal_mom = 7` en
  los 100 eventos (el `BEAM_MOM` funciona); calidad del haz con SCE 37 % (6 GeV: 38 %); haz true pi 57 %, p 14 %, e 12 %,
  mu 11 %, K 5 % (100 eventos). **`beam_mom` (momento de la instrumentación) en el MC de 7 GeV va en fracción del nominal**
  (media 0,99; a 6 GeV, 6,00 en GeV/c): ninguna macro ni corte lo usa hoy, pero para comparar con datos hay que
  multiplicarlo por 7 (lo que hace `BeamMomSmearingCorrection` para 1-3 GeV). `beam_species` = 2 siempre en MC (sin
  emulación de los Cherenkov, ya documentado): en MC la PID de la instrumentación no depende de `NominalBeamMom`.
- Tamaño (paso 1 del usuario, 30-nov): 7 GeV 27.292 ficheros; 3 GeV v1_00 10.407, v1_01 10.199, v1_02 10.260 (30.866). Con 10
  eventos por fichero (a confirmar): ~273.000 y ~309.000 eventos, ~0,5 TB de minitrees cada una (~1 TB en total; persistent
  quedaría en ~2,3 TB de 5).
- **Datos de 2018 (tesis del usuario, tabla 3.2, disparos en miles):** 3 GeV pi-like 284,1, p 107,5, e 113,2, K 15,6; 6 GeV
  pi 394,5, p 70,1, e 197,0, K 27,9; 7 GeV pi 299,0, p 58,4, e 112,9, K 28,2 (también 0,3-2 GeV). B a 7 GeV: error por pi+ ~9 %
  (6 GeV ~8 %), 6+7 combinados ~6 %; haz K a 7 GeV con la misma estadística que a 6. B a 3 GeV: señal ~0,45 x la de 6 GeV,
  ~12 %. **Pendiente:** la tabla da ~690 k disparos a 6 GeV frente a los 438.420 supuestos en la nota. **Origen del 438.420
  (rastreado el 30-nov):** una suposición de las notas del 23-26 nov, "datos ~ seis bloques como v1_00" = 6 x 73.070 (de ahí
  k = 1,196 = 438.420 / 366.460); nunca se midió. Idea del usuario: no todos los disparos de la BI sirven (vacíos, calidad del
  haz). Matiz: cada evento de MC es un disparo, así que vacíos, sin beam slice y calidad del haz ya están en el MC; para
  proyectar hay que contar los disparos de datos igual (eventos con disparo de haz en los ficheros reco) y restar solo las
  pérdidas exclusivas de datos (runs malos, HV inestable, BI ausente o incoherente). Cerrarlo contando en los minitrees de
  datos (fracción que pasa cada paso en datos y MC). Hasta entonces la nota sigue con 438.420.

- **3 GeV v1_00 (2-dic): workflow 23698** (lanzado por el usuario con el tarball del 1-dic, que ya lleva las listas de
  3 GeV; `BEAM_MOM` del nombre de la lista). Al acabar: `collect.sh 23698 mc <fecha>_3GeV`, `summarize.sh`, comprobar
  `beam_nominal_mom = 3`, análisis d01f y `measB_models` (¿coinciden los modelos con la cascada?). Plan del usuario:
  3 GeV a medida que esté en disco; después, módulo ampliado para datos (BI con todas las trazas, TOF, triggers, fibras;
  resumen de trazas de la cara frontal; truth del pileup) y datos de 6 y 7 GeV.

## Figuras datos/MC (4-dic)

Las figuras datos/MC están en `~/Documents/Work/DUNE/analysis/PDSP/claude/plots/dataMC/` (antes
`files/minitrees/figs_dataMC`, que queda como enlace simbólico: las macros siguen escribiendo en `figs_dataMC`). Sin cortes
del haz por defecto; las versiones con cortes del haz llevan el sufijo `_bq`.

## Datos (3-dic): listas de runs

- Runs de la hoja de runs del usuario (Google Sheets, columna f = momento) cruzados con los `protodune-sp_runset_<run>_reco2_v09_30_00_v0`
  procesados (lista del usuario). **6 y 7 GeV: las definiciones del usuario** (`miagarc_protodune-sp_runset_{6,7}GeV_reco2_v09_30_00_v0`,
  `make_filelist.sh` con N = 1000000). **3 GeV, sin definición:** `make_filelist.sh` por run (N = 1000000: toda la
  definición del run, no crea ninguna), se juntan las URLs y el prestage se hace con la definición de cada run. Las listas de
  runs de 6 y 7 GeV de abajo coinciden con las definiciones (comprobado el 3-dic, abajo).
  - **3 GeV:** 5777 5778 5779 5780 5783 5784 5785 5786 5788 5791 5792 5794 5796 5797 (14 runs, 568.227 triggers; 5778 "half cosmics").
  - **6 GeV:** 5758 5759 5760 5762 5765 5766 5768 5769 5770 5771 5772 5773 5774 5775 5776 (15 runs, 701.922 triggers; todos
    los de la hoja).
  - **7 GeV (definición del usuario):** 5141 5143 5145 5146 5152 5158 5174 5181 5185 5190 5194 5199 5203 5204 5815 (15 runs,
    395.921 triggers según la hoja). Deja fuera 5205-5213, con el cátodo a 130-150 kV (el MC es a 180 kV).
- **Definiciones del usuario comprobadas (3-dic, `samweb describe-definition` y recuento por run):** 6 GeV 9.725 ficheros y
  7 GeV 4.843, idénticos run a run a los `protodune-sp_runset_<run>_reco2_v09_30_00_v0` (dimensión por run_number,
  `reco-recalibrated`, `v09_30_00`; la de 6 GeV sin `data_stream physics` ni `file_type detector`, mismo recuento). Se usan
  tal cual; solo 3 GeV se hace por runs. (Los runs 5141-5203 sí tienen reco2 v09_30: la lista de runsets que pasó el usuario
  no los traía.)
- Nombre de las listas: `filelist_data_<p>GeV_runs.txt` (`submit.sh` saca el momento con `_<N>GeV_`: `..._3GeV.txt` no vale).
- **Listas de datos hechas (3-dic):** 6 GeV 9.554 de 9.725 (-1,8 %; 5759 -6,4 %, 5762 -5 %, 5765 -4 %, resto < 3 %), **en disco**;
  7 GeV 4.841 de 4.843, **en cinta** (prestage con la definición del usuario); 3 GeV 6.961 de 6.984, **en cinta** (prestage
  run a run). Los que faltan son `virtual` en SAM (en pnfs no están o son de 4 bytes; vivos en MetaCat): perdidos, no se
  persiguen (usuario). **Run 5791 (3 GeV): la reco2 tiene 22.694 eventos frente a 46.488 triggers de haz en la hoja** (los
  demás runs tienen más eventos que triggers, por los cósmicos): procesado solo en parte. Los disparos se cuentan en los minitrees.
- **Datos de 6 GeV lanzados (3-dic): workflow 23725** (`filelist_data_6GeV_runs.txt`, 9.554 ficheros, 1.911 trabajos x 5,
  FermiGrid, `BEAM_MOM=6`). Tarball nuevo `/cvmfs/fifeuser1.opensciencegrid.org/sw/dune/e47fe8b1905031ffa86abc4df7684bbe503744f2`
  (mismo código que d01; lleva las listas de datos de 3, 6 y 7 GeV y las de MC de 3 GeV v1_00-v1_02). Al acabar:
  `collect.sh 23725 data 20261203_6GeV`, `summarize.sh`, lista de minitrees y pasada del análisis.
- **Datos de 7 GeV lanzados (4-dic): workflow 23733** (`filelist_data_7GeV_runs.txt`, 4.841 ficheros al 100 % en disco,
  969 trabajos x 5, FermiGrid, `BEAM_MOM=7`, mismo tarball `e47fe8b1...` vía `source tardir.sh`; dry run comprobado). Al
  acabar: `collect.sh 23733 data 20261204_7GeV`, `summarize.sh`, pasada del análisis.
  **Recogido el 7-dic** en `pdsp/data/20261204_7GeV`: 9.682 ficheros movidos (minitree + stats), `summarize.sh`: 4.841/4.841 bien,
  0 fallos, **534.714 eventos** (110,5 por fichero), 2,36 s/evento, VmHWM máx. 2,62 GB, 0,817 MB/evento (6 GeV: 0,56; el
  módulo nuevo guarda la BI completa). Entra en la d01h (`data_7GeV.txt`).
- **Datos de 3 GeV lanzados (7-dic): workflow 23759** (`filelist_data_3GeV_runs.txt`, 6.961 ficheros, 1.393 trabajos x 5,
  `BEAM_MOM=3`, mismo tarball). Al acabar: `collect.sh 23759 data <fecha>_3GeV`, `summarize.sh`, pasada d01h.
- **Prestage de 3 GeV (3-dic, run a run, tmux `pre3gev`, logs `~/prestage3GeV/prestage_<run>.log`):** 5777 (969) y 5778 (206)
  completos; 5779 496/795 (cortado por `timeout 3h`), 5780 0/441 (colgado sin salida), 5783-5797 0 (`RecursionError` a las
  17:47: bucle de redirecciones 302 en `startProject` = **token caducado**, ~3 h; probablemente lo mismo que el
  `RecursionError` del 1-dic). El `rc 0` del bucle engañaba: `$?` tras `$(date)` es el del `date`. Relanzado el 4-dic
  (5779 5780 5783-5797, `xargs -P 4`, sin timeout, `rc=$?` antes del echo) con el token renovado cada 30 min en otra ventana
  (`while :; do justin get-token ...; sleep 1800; done`). Ficheros por run en la lista: 5777 969, 5778 206, 5779 795,
  5780 441, 5783 66, 5784 508, 5785 665, 5786 1.430, 5788 76, 5791 168, 5792 11, 5794 785, 5796 512, 5797 329 (6.961).
  Lección: prestages largos con samweb, siempre con renovación del token.
- **3 GeV MC `v1_02` (workflow 23728): acabado y recogido (4-dic)** en `pdsp/mc/20261203_3GeV_02`: 20.519 ficheros movidos, 8 sin mover (ya existían: reintentos); `summarize.sh`: 10.259/10.260 bien (1 fallo, status 20), 102.590 eventos (10,0 por fichero), 14,5 s/evento, VmHWM máx. 5,21 GB, 1,22 MB/evento. Entra en la siguiente pasada del análisis.
- **Análisis d01g de los datos de 6 GeV (3-dic): NO se pudo correr del todo.** 4 partes x 3 trozos en dunegpvm01-04
  (`/exp/dune/data/users/miagarc/xs/xs_data_6GeV_part<k>_d01g*`). Los 12 trozos se colgaron entre las 12:10 y las 12:57 CST,
  cerca del final de su lista (p. ej. entrada 105.294 de 106.910): bucle infinito de highland cuando la TChain no puede abrir
  un fichero (fallo transitorio de xrootd/dCache; los ficheros se leen bien después). Detalle y arreglo en
  `../highland/highland.todo`. Rescate: `gdb -p <pid> -batch -ex "set var anaUtils::breakLoop = true"` -> cierra el .root con
  lo procesado. Partes 0, 1 y 2 cerradas y juntadas (`xs_data_6GeV_part{0,1,2}_d01g.root`; parte 0 en local: 160.213 eventos en
  `ana`). Parte 3 rescatada también (16:30). Causa confirmada en los logs: `Pool unavailable [1010]` (pool de dCache caída): la
  TChain se salta los ficheros que no abre y el bucle se cuelga al llegar al final. **105 de 9.529 minitrees (1,1 %) sin leer**;
  el resto completo. Lista: `files/minitrees/data/lista_missing_6GeV_d01g.txt` (local; URLs xrootd). Pendiente: correrlos
  aparte (`xs_data_6GeV_missing_d01g.root`) y arreglar el bucle en highland antes de correr 7 y 3 GeV.
- **Instrumentación del haz en datos (3-dic):** en el run 5759 los dos Cherenkov tienen estado -1 en todos los eventos (presiones
  normales): `beam_species` = -1 (solo 68 de 160.213 eventos de la parte 0 con especie); en el 5770 bien. Mirar run por run.
  El usuario usó todos los runs en la tesis (solo partículas con beam slice).
  El módulo (igual en la tesis) llena `PDGs` con `fBeamlineUtils.GetPID(beamEvent, NominalBeamMom)`: con los Cherenkov
  inválidos queda vacío. El creador de minitrees de la tesis (`CreateMiniTreeCandidates.cxx:100-107`) exigía un hadrón en
  `PDGs` y si no tiraba el evento: en la tesis los runs como el 5759 no entraron. Es parte de por qué 320.100 es cota inferior.
- **Recuento por run de los datos de 6 GeV (3-dic, `test/phase2/data_runs.C`, log `files/minitrees/data/data_runs_6GeV_d01g.log`):**
  15 runs, 653.509 eventos en `ana` (de ~1,25 M procesados: los que faltan son triggers sin `IsGoodBeamlineTrigger`, ~49 %,
  guardados por el módulo sin bunch para la normalización). **Runs 5758, 5759 y 5760 (160.145 eventos): Cherenkov con estado -1
  en todos los eventos, `beam_species` = -1.** Resto: e/mu/pi 83,6 %, K 5,4 %, p 11,0 %, estable run a run. Slice ~72-74 %,
  slice+calidad ~35 %, p_BI > 0 en el 96,7 %. Con slice: 475.205; con slice y especie 357.140 (tesis: 320.100, que tiraba los
  tres runs sin Cherenkov; la diferencia que queda, ~10 %, de otros cortes del módulo de la tesis); con slice, calidad y especie
  171.175. Momento medio del haz algo distinto por run (6,54 en el 5759, 6,47 en el 5771, ~6,1-6,2 el resto): paso 2.
- **Recuentos datos/MC a 6 GeV (3-dic, `test/phase2/data_mc_counts.C`, log `files/minitrees/data/data_mc_counts_6GeV_d01g.log`;
  MC v1_00-v1_09 d01g; especie: datos BI, MC verdad):** slice datos/MC 1,096 (más slices en datos), slice+calidad 0,971;
  calidad dentro de la slice 0,885 (e/mu/pi 0,865, K 0,903, p 0,925). Patrón igual en las tres especies. p_BI > 0 en el
  96,7 % de los datos (MC 100 %). Candidatos a mu por evento (slice+calidad): datos 25,5, MC 28,7. Siguiente: variables de la
  calidad (`beam_start_sce`, `beam_cos_bi`) frente a los cortes (medias y sigmas distintas en datos y MC,
  `pdUtils.parameters.dat`, 6 GeV: datos x -28,6/4,83, y 424,6/4,88, z 0,96/1,19; MC -30,1/4,06, 423,0/3,92, 0,0/0,20).
- **Calidad del haz datos/MC a 6 GeV (3-dic, `test/phase2/dataMC_beamquality.C`, figuras `files/minitrees/figs_dataMC/bq_*`):**
  medias y sigmas de los parámetros bien centradas en nuestros datos y MC (ajuste gaussiano del núcleo: datos x -28,9/4,6,
  y 424,7/5,0, z 0,93/1,21; MC -30,1/4,1, 423,0/3,95, -0,02/0,21): la normalización a sí mismos funciona en la posición.
  Pasan (dentro de la slice, datos/MC): |nx|<3 0,987, |ny|<3 0,860, |nz|<3 1,026, **cos > 0,95 0,818**. El coseno NO está
  normalizado a sí mismo: con la posición buena, ángulo primario-BI mediana 3,4 grados en datos frente a 0,6 en MC (90 %: 8,9 y
  4,0); cos > 0,95 guarda el 88,8 % en datos y el 96,7 % en MC; > 40 grados 7,4 % frente a 1,6 %. Colas (MC truth): haz que
  acaba antes del TPC (14-20 %) o en los primeros 30 cm (29-42 %): interacción temprana con un hijo como primario.
  **Ángulo (posición buena): en datos el pico está en ~3 grados (anillo), en MC en ~0,6**: desalineamiento fijo TPC-BI en
  datos, no peor resolución. Con la dirección sin SCE (`seltrk_dir - beam_enddir`, medianas datos/MC): x -0,049/-0,047,
  y -0,146/-0,099, z -0,061/-0,037: ~2,7 grados de más en datos, sobre todo en y. Igual en pi, K y p. Corte en grados con la
  posición buena (datos/MC): < 5: 0,68/0,91; < 10: 0,87/0,95; < 18,2 (cos 0,95): 0,91/0,97. Propuesta: normalizar el ángulo a
  cada muestra (restar el desplazamiento medio, como en la posición).
  **Bulto en y a +5 sigma en datos** (oculto antes por la leyenda): 11,9 % de las slices en datos frente a 3,6 % en MC, y ~448 cm
  (24 cm sobre el haz), z ~9,5 cm, cos > 0,95 solo en el 26 %; estable por run (10-13 %, sube algo con el run). Sin explicar.
  **Dirección normalizada a cada muestra (3-dic, figuras `bq_angn_*`, `bq_nd*`):** componentes d = seltrk_dir - BI (sin SCE),
  mediana y sigma del núcleo por muestra: datos (-0,052, -0,158, -0,061) / (0,017, 0,040, 0,016); MC (-0,048, -0,099, -0,037) /
  (0,0075, 0,0127, 0,0048): en datos desplazamiento ~3 grados en y y núcleo 2-3 veces más ancho. Restar solo el desplazamiento
  no basta (mediana 2,2 frente a 0,6 grados; cos > 0,95 igual que antes: la diferencia en ese corte son colas > 18 grados,
  9 % frente a 3 %). **Normalizando también la anchura, |(d_i - m_i)/s_i| < 3 en x, y, z, con la posición buena: datos 0,819,
  MC 0,810 (cociente 1,01)**, y las distribuciones normalizadas casi iguales. Candidato a corte del ángulo de la calidad,
  normalizado como la posición (con la dirección corregida por SCE sería mejor: hoy no está en el microtree).
  Usuario: la cola en z por encima del MC es casi seguro el SCE; el bulto en y, algo de la BI o de la geometría.
  Pendiente: bulto en y; decidir el corte del ángulo.
- **Momento de la BI datos/MC a 6 GeV (3-dic, `test/phase2/dataMC_beammom.C`, log `files/minitrees/data/dataMC_beammom_6GeV_d01g.log`,
  figuras `figs_dataMC/bm_*`):** el MC está generado con el momento en [5, 7] GeV/c (caja; `beam_mom` emulado 4,9-8,3);
  en datos el 3,6 % de los eventos cae fuera de [5, 7] (< 4: 0,6 %, 4-5: 0,8 %, 7-8: 1,4 %, > 8: 0,8 %, mediana 9,5 y cola hasta
  > 20: momentos mal reconstruidos), igual con slice y con calidad. **Propuesta: cortar 5 < p_BI < 7 en datos** (fase del MC).
  Núcleo gaussiano: datos 6,032 +- 0,431, MC 5,995 +- 0,427 (todos); con slice+calidad 6,014 / 5,971: **datos +0,04 GeV/c
  (+0,6-0,7 %)**, anchura igual. Por run, núcleo 6,025-6,042 (estable; las medias de 6,5 de `data_runs.C` eran la cola > 8).
  Usuario: el desplazamiento importa si el rendimiento de K depende del momento (sistemático). MC (pi+ con slice+calidad,
  candidatos señal de B, haz acaba en z > 0) en intervalos de 0,25 GeV/c entre 5 y 7: pendiente relativa -0,034 +- 0,034 por
  GeV/c -> +0,040 GeV/c da -0,13 +- 0,14 % en B (despreciable frente al 8 % estadístico a 6 GeV; repetir con 3 y 7 GeV).
- **Categoría `beamorigin` para la calidad (3-dic, figuras `figs_dataMC/bq_*_beamorigin`, `bqo_grid.png`):** primario de la
  slice = haz que disparó (0, matched), otra cosa del haz (2, not matched: hijos de interacciones antes del TPC o pileup del
  haz), cósmico (1). MC v1_00: pasan la calidad el 78 % de los matched, el 28 % de los not matched y el 0,2 % de los cósmicos
  (pureza de la muestra con calidad ~84 % de matched). Las colas de posición y ángulo son sobre todo not matched y cósmicos;
  el bulto en y a +5 sigma de los datos está donde el MC tiene not matched y cósmicos, pero con ~3 veces más eventos.
- **Bulto en y a +5 sigma (3-dic, entendido):** la BI dice que la partícula entró en el sitio normal (y 423, igual que el
  núcleo); el 65 % de los primarios del bulto son **showers** (sin final; MC 64 %), con muchos hits (mediana 3.900) y ~180 cm.
  En los eventos mirados (5770, 98748 y 99057) el primario es un shower cuyo inicio sale ~20 cm por encima de la entrada del
  haz, mientras una hija track empieza justo en la entrada: **el inicio del shower está mal colocado.** De los primarios
  shower caen en el bulto el 32 % en datos y el 11 % en MC (tracks: 5,5 % y 1,7 %); primarios shower en total 24 % datos,
  21 % MC (MC: 49 % e+, 43 % pi+). **No se pierde nada por el corte en y:** de los eventos del bulto, solo 263 en datos
  (0,1 % de la muestra con calidad; MC 308) pasarían los cortes en x, z y ángulo; el resto lo quitan esos cortes igualmente.
- **Contaminación de la muestra con calidad (3-dic, MC truth, 6 GeV):** matched 84,3 %, not matched 15,7 %, cósmicos 0,04 %.
  De los not matched, 12,3 % son haz que **sí entra** en el TPC (z final true >= 0, repartido en z, también > 70 cm) con un
  hijo como primario (verdad del primario = el que más hits pone; mismo pdg que el haz en el 8,3 %): válidos para el
  denominador de B. **La contaminación que importa para B es el haz que acaba antes del TPC: 3,4 %** (pi+ 3,4 %, K+ 6,0 %,
  p 4,1 %, e+ 1,0 %, mu+ 0). Separación en truth (pi+): solo la dirección separa (ángulo mediana 5,0 grados frente a 0,5;
  componentes normalizadas con colas de +-10-20 sigma); posición, longitud, hits, dE/dx, codos, no. **Con |nd| < 3 en x, y, z
  (dirección normalizada, sin SCE) además de la calidad: queda el 88,5 % del haz que entra y el 21,8 % del que no:
  contaminación 3,4 -> 0,85 %.** Siguiente: medir la contaminación en datos (ajuste de plantillas de la dirección).
- **Primario del haz datos/MC a 6 GeV (3-dic, `test/phase2/dataMC_beamvars.C`, log `files/minitrees/data/dataMC_beamvars_6GeV_d01g.log`,
  figuras `figs_dataMC/bv_*`, `bv_grid1/2.png`; slice+calidad, 5 < p_BI < 7, tracks):**
  - **Rotura en los huecos entre APAs:** el primario acaba en z 215-240 (sin SCE) en el 12,6 % del MC y el 6,9 % de los datos
    (e/mu/pi; p: 8,2 / 5,1 %): **el MC rompe ~2 veces más en el primer hueco** (conocido: mismo factor 2 en la nota técnica
    de la tesis del usuario). Más allá de 240: datos 20,3 %, MC 9,6 %.
  - **Los datos penetran más**, también con los trozos empalmados (`beam_reach`): > 240 cm 35,8 % frente a 27,3 % (e/mu/pi) y
    22,7 % frente a 17,0 % (p); atraviesa todo (> 650) 14,9 % frente a 9,4 % (e/mu/pi; en MC el 72 % de esos son mu+, 11 % del
    e/mu/pi del MC). Con p también: no es solo el contenido de mu. Por separar: reconstrucción (rotura, empalme) frente a física
    (sección eficaz, mu en el haz). Afecta a dónde se producen las K y a qué cae dentro o fuera de la slice.
  - **Con la longitud en vez de z** (usuario: ¿orientación del haz?): la diferencia se mantiene; la orientación va al revés
    (dir z mediana datos 0,901, MC 0,926: misma longitud, menos z en datos). Longitud empalmada > 100 / 200 / 300 / 500 cm:
    e/mu/pi datos 0,662 / 0,423 / 0,273 / 0,166, MC 0,649 / 0,381 / 0,204 / 0,108; p datos 0,590 / 0,296 / 0,128 / 0,021,
    MC 0,583 / 0,267 / 0,097 / 0,013. Por debajo de ~200 cm casi iguales; la diferencia crece pasado el primer hueco (z 230,
    ~250 cm de longitud): apunta a reconstrucción (el empalme no recupera toda la rotura del MC) más que a la sección eficaz.
  - dE/dx truncado: medianas iguales (pi 2,38 / 2,39; p 2,15 / 2,18), cola alta algo menor en datos (84 %: 3,36 / 3,54).
  - Trozos empalmados > 0 (42 / 44 %) y codo > 10 grados (13 / 13 %): iguales. Showers: 3,2 / 3,6 %.
  - BI con más de una traza: datos 7,7 % (pi 7,9 %, p 6,6 %); **MC siempre 1 (la BI no se emula): no sirve de control
    del pileup tal cual.**
- **Eventos con beam slice en datos a 6 GeV (usuario, 3-dic, de su tesis): 320.100.** MC v1_00-v1_05: 366.460 eventos x 66,3 %
  con slice = ~243.000 -> **k = 1,32** (antes 1,196 con los 438.420 supuestos; ~1,29 quitando el 1,8 % de ficheros perdidos).
  Equivale a ~483.000 disparos "como los del MC" (69 % de los 701.922 de la hoja). Error de B a 6 GeV ~8 -> ~7,6 %.
  **Cota inferior** (usuario: el módulo de la tesis cortaba por muchas cosas del análisis). Cota superior: los 701.922 triggers
  con la fracción de slice del MC, ~465.000 -> k ~ 1,9. Error de B a 6 GeV entre ~7,6 y ~6,3 %. El número, de los minitrees del 23725.
- **Persistent (3-dic):** ~2,0 TB usados de 5 TB (proyecto d01 1.764 GB; `pdsp/mc/20261119big`, `20261120v100`, `20261124v100s`
  268 GB, módulos anteriores a d01, prescindibles). Viene ~1,7 TB (datos 3/6/7 GeV, MC 3 GeV): cabe. **Borrar en /pnfs:
  pendiente de confirmar la forma correcta en FNAL** (rm por NFS frente a `ifdh rm`/`gfal-rm` con token; no hay documentación
  de DUNE encontrada). Sin prisa (usuario: "lo dejamos estar").
- **Candidatos por evento datos/MC a 6 GeV (3-dic, `test/phase2/dataMC_ncand.C`, log `files/minitrees/data/dataMC_ncand_6GeV_d01g.log`,
  figura `figs_dataMC/nc_grid.png`; slice+calidad, 5 < p_BI < 7):** **dentro de la slice, iguales** (pi: 5,77 / 5,82; p: 6,58 /
  6,50; también nivel a nivel de la cadena de cortes, dentro del 1-4 %; forma algo distinta a pocos candidatos: el MC tiene
  más eventos de mu+ con 1-3; conocido, el usuario: el haz de datos lleva otra fracción de mu). **Fuera, el MC tiene un 14 % más** (pi 19,5 / 22,6; p 20,5 / 23,4; antes de la preselección
  66,8 / 69,5), con una distribución más ancha; estable por run en datos (19,0-20,4). **No son las roturas en los huecos:**
  candidatos de fuera con un extremo a < 10 cm de un hueco 2,39 / 2,32 (iguales); la diferencia está lejos de los huecos
  (17,1 / 20,3) y en los cortos (< 30 cm: 10,5 / 11,9): actividad de cósmicos mayor en el MC. **Tras los cortes desaparece:**
  fuera con cand_level >= 2: 2,07 / 2,10; >= 3: 0,085 / 0,082.
- **Selección manual corte a corte datos/MC a 6 GeV (3-dic, `test/phase2/dataMC_selection.C`, log
  `files/minitrees/data/dataMC_selection_6GeV_d01g.log`, figuras `figs_dataMC/sel_{in,out}_*_candmu`, `sel_{in,out}_grid.png`;
  eventos con calidad del haz, 5 < p_BI < 7, BI e/mu/pi; a ciegas: sin la ventana de p de rango).** Acuerdo muy bueno
  (usuario: "FABULOSO"). Candidatos por evento datos/MC tras cada corte, dentro de la slice: 1,010 1,015 1,006 1,016 1,030
  1,068 (faces ... michel); fuera: 0,920 0,984 1,037 1,060 1,079 1,066 1,158 (clearcosmic ... michel). Eficiencia de cada
  corte datos/MC casi igual salvo el **Michel: 0,399 / 0,384 dentro y 0,422 / 0,389 fuera** (más en datos; mirar: detección
  de Michel o más mu que paran). Huecos: el MC tiene más candidatos con un extremo a < 5 cm (rotura 2x conocida).
- **Selección corte a corte SIN cortes del haz (4-dic, `dataMC_selection.C` por defecto, MC v1_00-v1_09 d01g, logs
  `data/dataMC_selection_6GeV_d01g_pop{0,1}.log`, figuras `plots/dataMC/sel_{in,out}_*_candmu.png`, `sel_{in,out}_grid.png`;
  las de antes con `_bq`).** Candidatos por evento datos/MC, dentro: 1,004 (antes de caras) 0,996 1,019 0,998 1,008 1,028 1,043
  (tras el Michel); ~3 veces más candidatos que con calidad (30.704 en datos al final). Eficiencias por corte casi iguales;
  Michel 0,381 / 0,375 dentro y 0,339 / 0,312 fuera (más en datos, como con calidad). Fuera: 0,801 antes de clearcosmic,
  0,71-0,83 después (con calidad 0,86-1,16): **la normalización por evento fuera es peor sin calidad** (por mirar: mezcla de
  eventos sin calidad en datos, actividad de cósmicos). chi2 = -1 (sin hits buenos): dentro 3,9 % / 3,3 %, fuera 27,9 % /
  22,6 %. Formas: buenas; **caras: el pico del inicio del primario por la cara frontal está ~5 cm más adentro en datos**
  (datos en 30-35 cm, MC en 25-30) y por debajo de 25 cm hay más datos que MC (MC: cósmicos); huecos: rotura 2x del MC conocida;
  Michel: cola de 3-15 hits más alta en datos.
- **Salida del BDT SIN cortes del haz (4-dic, `dataMC_bdtscore.C` por defecto, MC v1_00-v1_05 d01g, logs
  `data/dataMC_bdtscore_6GeV_d01g_{a,b}.log`):** fracción con BDT > 0,20 en las bandas laterales: datos 0,0123 +- 0,0002, MC
  0,0118 (con calidad 0,0117 / 0,0115); primer bin 25 % más MC (77.419 / 101.593 en (a)); datos 5-8 % por encima entre -0,2 y
  0,1. Mismo patrón que con calidad (carga en ADC).
- **Entradas del BDT datos/MC SIN cortes del haz (4-dic, `test/phase2/dataMC_bdtinputs.C`, MC v1_00-v1_09 d01g, log
  `data/dataMC_bdtinputs_6GeV_d01g.log`, figuras `plots/dataMC/bdtin_{sb,cos}_<var>.png` y `_grid.png`; MC apilado por candmu,
  normalizado al área de los datos; preselección del entrenamiento).** Media datos/MC, bandas laterales de la slice
  (candidatos por evento 0,966): as_mean5 0,853, k_dedx 0,984, k_n 1,012, cnn_michel 0,978, michel_own 0,932, nmich10 1,014,
  cosbeam 0,950, dedx_stop 0,993, ar_charge10 0,856, intpeak 0,959. Cósmicos que paran (por evento 0,721): as_mean5 0,904,
  k_dedx 0,732 (media pequeña, dominada por el bin de 0: fracción con vecino distinta), k_n 0,976, cnn_michel 1,050,
  michel_own 1,101, nmich10 1,105, dedx_stop 0,967, ar_charge10 0,824, intpeak 0,875 (cosbeam: media ~0, el cociente no
  dice nada). Lectura: carga en ADC (as_mean5, ar_charge10) -10/-18 % en las dos; Michel +5-10 % en cósmicos y ~igual en
  bandas; intpeak -4 % en bandas y -12 % en cósmicos (dE/dx calibrado: por entender); dedx_stop y k_n bien.
- **Carga calibrada (4-dic, `muCandUtils::EndCalFactor`, variables nuevas `cand_qcal_{stop,start}` y `cand_ecal_*`;
  prueba local con 15 minitrees de datos (uno por run) y 15 de MC d01 v1_00, `test/phase2/dataMC_qcal.C`, log
  `data/dataMC_qcal_test.log`).** Las sumas de `Integral` (hits de otras partículas y no asociados, sin calorimetría) se
  multiplican por el factor local del extremo: mediana de dQdx·pitch/Integral en los hits propios a < 5 cm. El pitch se
  cancela (es el del propio hit): el factor es la corrección total de ese punto (ganancia, tiempo de vida, X, YZ), sin
  dependencia con el ángulo (MC 1,049-1,059 en todo |cos|; datos 1,200-1,224); crece hacia el cátodo (datos 1,07 -> 1,22,
  MC 1,02 -> 1,06: tiempo de vida 13-16 ms frente a 35 ms) y confirma que el dQdx está calibrado. Factor: MC 1,05, datos
  1,19-1,24 (datos/MC 1,14-1,17 = el déficit de carga). Con el factor (MC con poca estadística): as_mean5 0,86 -> 1,00
  (bandas) y 0,89 -> 1,01 (cósmicos); ar_charge10 0,81 -> 0,92 (cósmicos), bandas sin estadística. Versión en energía
  (dEdx·pitch/Integral) descartada (atípicos). **Con 115 minitrees de MC (1.150 eventos) y los cósmicos con parada en x < 0:
  ar_charge10 0,870 -> 0,983 y as_mean5 0,892 -> 1,009 en cósmicos; 0,900 -> 1,051 y 0,813 -> 0,945 en bandas (658
  candidatos de datos). Carga entendida** (usuario, 4-dic). Reentrenar el BDT con la carga calibrada tras la siguiente pasada.
- **intpeak en cósmicos (4-dic): no es escala.** trmean_body de los cósmicos 1,027 datos/MC; mediana de intpeak 3,36 / 3,46;
  la diferencia de la media es la cola (> 15 MeV/cm: MC 5,7 %, datos 3,6 %), concentrada en MC en paradas a x = 0-120 cm.
  **La muestra de "mu cósmicos que paran" del MC está contaminada con partículas del haz** (origen 4: pi, e, p; pileup del haz
  fuera de tiempo, desplazado en x): 25,6 % del total, 16 % con parada en x < 0, 40 % en x > 0; en la cola de intpeak a
  x = 0-120, 73 %. **Con la parada en x < 0: intpeak 1,022, cnn_michel 0,992, michel_own 1,038, dedx_stop 1,044;
  ar_nmichel10 sigue 1,119** (Michel más en datos: lo que queda por entender). Consecuencias: (1) la muestra de control de
  cósmicos debe quitar el pileup del haz (x < 0 de momento; mejor un criterio de tiempo/T0); (2) el exceso de candidatos fuera
  de la slice en MC (14-25 %) puede ser en parte pileup del haz sobreestimado en el MC: mirarlo (afecta al fondo de B,
  KOrigin 6).
- **Salida del BDT datos/MC a 6 GeV (3-dic, `test/phase2/dataMC_controls.C` con MC `xs_v100to105d01f.root` y datos
  `files/minitrees/data/xs_data_6GeV_d01g.root` (las 4 partes juntadas), log `data/dataMC_controls_6GeV_d01g.log`, figuras
  `figs_dataMC/dataMC_controls_6GeV.pdf`, `ctrl_bdt.png`; a ciegas: solo cósmicos que paran y bandas laterales 150-190 y
  260-400 MeV/c):** forma de la salida del BDT muy parecida en las dos muestras (medias -0,133 / -0,123 en cósmicos,
  -0,225 / -0,209 en bandas). Entradas: dE/dx calibrado igual (dedx_stop -0,6 / -3,3 %), Michel algo más en datos (+5-10 % en
  cósmicos), **variables de carga ~10-18 % más bajas en datos** (ar_charge10 -17,6 / -14,5 %, as_mean5 -9,6 / -14,7 %,
  intpeak -12,5 / -3,9 %). **No son las correcciones** (usuario, 4-dic: en datos solo se aplican recombinación y SCE [8-dic: FALSO en secondaryKaonProductionXS, `ApplyRecombinationCorrection = 0`; solo SCE]
  geométrica): `ar_charge*` y `as_charge*` (de as_mean5) suman `AnaHitPD::Integral`, el área bruta del hit en ADC sin
  calibrar (`muCandidateUtils.hxx`, `Around`), y la ganancia y el tiempo de vida difieren entre datos y MC. `intpeak` sí usa
  dE/dx calibrado: su -12 % en cósmicos queda por entender.
  Cósmicos claros que paran por evento 2,22 datos / 3,08 MC. Pendiente: fracción sobre el umbral (0,20) en las dos muestras,
  y calibrar o normalizar las variables de carga (siguiente pasada: correcciones de calibración y SCE activadas).
- **Figura 19 izquierda de la nota (salida del BDT) datos/MC a ciegas (4-dic, `test/phase2/dataMC_bdtscore.C`, log
  `data/dataMC_bdtscore_6GeV_d01g.log`, figuras `figs_dataMC/dataMC_bdtscore_{a,b}.png`, `_ab.png`).** Ver la figura entera no
  muestra el momento pero sí desvirga B (150-400 MeV/c contiene la ventana y la cola alta del BDT es casi toda señal), de ahí
  dos versiones: (a) 150-400 MeV/c con los datos solo con BDT < 0,10 (ni se cuentan por encima); (b) BDT entero en las bandas
  laterales 150-190 y 260-400. MC normalizado a los datos en la región visible (x 1,148 / 1,144). Acuerdo bueno en todo el
  núcleo; **fracción con BDT > 0,20 en las bandas: datos 0,0117 +- 0,0003, MC 0,0115**. El primer bin (BDT < -0,48, con el
  desbordamiento) tiene ~25 % más MC que datos (43.112 frente a 34.016 en (a)); los datos van ~5-9 % por encima entre -0,2 y 0.
  Probablemente por las variables de carga en ADC (pendiente de confirmar con la carga corregida).
- **Para el 5-dic (usuario, 4-dic): rehacer las comparaciones datos/MC de la selección SIN cortes del haz.** El análisis va
  "primero todos los mu de K posibles, luego por origen cada medida": la sección de la selección se presenta sin calidad del
  haz (ni ventana de p_BI ni especie); el haz y los cortes que lo recortan entran en las secciones de A, B y C. Rehacer
  `dataMC_selection.C` (hoy con calidad, 5 < p_BI < 7 y e/mu/pi) y `dataMC_bdtscore.C` (hoy además con slice) con el corte
  de eventos vacío como opción por defecto; mantener las versiones con haz para A/B/C. A ciegas igual (sin la ventana; cola del
  BDT oculta en 150-400).
- **8-dic: pasada d01h acabada y en local.** 18 salidas en FNAL, todas con `hadd` bien; logs sin segfault, sin `TNetXNG`/pool
  ni `WARNING: cannot load` (se leyeron todos los minitrees). Cada log de trozo lleva ~3 `Error in` por minitree (ROOT busca el
  árbol `header` (POT), que los minitrees no tienen, y prueba a abrir la lista como ROOT): ruido, no afecta; en la d01g no
  salían porque el log solo guardaba stdout. Copiadas a `files/minitrees/{mc,data}` (tamaños idénticos a FNAL) y juntadas:
  `mc/xs_v100to105d01h.root` (ana 366.460 = todos), `mc/xs_v106to109d01h.root` (339.000), `data/xs_data_6GeV_d01h.root`
  (660.705; d01g 653.509), `mc/xs_3GeV_v100to102_d01h.root` (307.950), `mc/xs_7GeV_d01h.root` (272.840),
  `data/xs_data_7GeV_d01h.root` (392.228).
- **8-dic: datos de 3 GeV (23759) recogidos** en `pdsp/data/20261207_3GeV` (13.922 ficheros; `summarize.sh` 6.961/6.961 bien,
  **928.947 eventos**, 133,5 por fichero, 2,0 s/evento, VmHWM máx. 2,48 GB, 0,475 MB/evento). Lista `data_3GeV.txt` partida en
  `data_3GeV_p0{0,1,2}.txt`; **pasada d01h lanzada a las 02:12 CST** en gpvm01/02/03 (3 trozos cada una; las 9 cadenas suman
  928.947 entradas). Salidas `xs_data_3GeV_p0{0,1,2}_d01h.root`; juntar en `data/xs_data_3GeV_d01h.root`.
- **8-dic: copia a persistent (3 GeV MC, datos 6/7 GeV, `runset_v0`) parada:** `htgettoken` dentro del Apptainer SL7 da
  `SSLError: certificate verify failed`. El certificado de `htvaultprod.fnal.gov` se renovó el 4-dic con la cadena DigiCert
  G5, cuya raíz no está en las CA de la grid (`/cvmfs/oasis.../certificates`, `/etc/grid-security/certificates`: `openssl
  s_client` da error 19) pero sí en el bundle del sistema del AL9 (verifica bien). Pendiente: probar el bundle del SL7
  (`-CAfile /etc/pki/tls/certs/ca-bundle.crt`) y, si sirve, pasar `--cafile` a htgettoken en `to_persistent.sh`; si no, token
  desde fuera del contenedor. README del proyecto: `highlandAnalysis/justin/persistent_README_d01.txt` (`2ff0ac0`; falta el
  hash del tarball del 1-dic y el nombre del dataset de datos de 3 GeV).
- **8-dic, 03:35 CST: copia a persistent relanzada y funcionando** (tmux `persist` en gpvm09, `~/to_persistent_20261208.log`).
  Arreglo del SSLError: fuera del contenedor `cp /etc/pki/tls/certs/ca-bundle.crt ~/ca-bundle-al9.crt` (el bundle del SL7
  tampoco tiene la raíz G5: error 19); `to_persistent.sh` (`a3f9601`) pasa `--cafile=~/ca-bundle-al9.crt --capath=/nonexistent`
  a htgettoken (renovación y `HTGETTOKENOPTS`; `PERSIST_CAFILE=` para no usarlo). Primer token a mano con esas opciones
  (kerberos, sin navegador). Setup con `PD_TOKEN=none`. Ritmo inicial ~50 ficheros/min (el 20-nov, ~110).

## 1 GeV: muestras de control del BDT (10-dic, decisión del usuario: módulo completo en datos y MC)

- Hoja de runs del usuario (Google Sheets `1O4o9_q8F-...`, export CSV): 49 runs de 1 GeV (1.089.389 triggers). **Con el
  criterio de 7 GeV (cátodo a 180 kV, como el MC): 26 runs, 710.492 triggers:** 5219 5225 5235 5240 5244 5308 5311 5315
  5338 5387 5423 5424 5426 5455 5456 5457 5458 5460 5809 5810 5814 5816 5817 5842 5843 5844. Fuera: 5216 (130 kV),
  5249-5304 (140-160 kV), 5313 (175 kV), 5341 (160 kV). 5219-5244 "electron contamination"; 5809-5841 trigger con todas las
  partículas (e incluidos), desde 5842 solo hadrones. Definiciones por run `protodune-sp_runset_<run>_reco2_v09_30_00_v0`.
- MC: `PDSPProd4a_MC_1GeV_reco1_sce_datadriven_v1_00`-`v1_09` (5.054, 7.790, 7.504, 8.200, 6.139, 5.725, 7.098, 7.160,
  8.412, 6.677 ficheros; 69.759 en total; ficheros `..._p1GeV_35ms_sce_datadriven_...`). Plan: v1_00-v1_04 primero.
- Listas `filelist_data_1GeV_runs.txt` y `filelist_mc_1GeV_v1_0X.txt` (`submit.sh` saca BEAM_MOM=1 del nombre).
- **Lanzado el 10-dic** (tarball `/cvmfs/fifeuser4.opensciencegrid.org/sw/dune/368a779a412114718e18a789025ff2d893f6194e`,
  `FCL_TAG=1GeV`, 10 ficheros por trabajo): **23911 = MC v1_01** (772 trabajos), **23912 = v1_02** (742), **23913 = v1_03**
  (813). Recoger con `collect.sh <wf> mc 20261210_1GeV_v10X`. Esperan al prestage: v1_00 (97 % en disco: con 10 ficheros
  por trabajo un 3 % en cinta toca ~26 % de los trabajos), v1_04 (10 %), datos (20 %).
- **Recogidos (11-dic):** 23911 -> `pdsp/mc/20261211_1GeV_01` (7.710/7.790), 23912 -> `_02` (7.414/7.504), 23913 -> `_03`
  (8.129/8.200). Prestage acabado (12-dic, 100 % en disco). **Lanzados el 14-dic** (mismo tarball y opciones):
  **24053 = MC v1_00** (503 trabajos), **24054 = v1_04** (608), **24055 = datos** (1.002; 10.013 ficheros). Al acabar:
  `collect.sh`, `summarize.sh` de los seis y copia a persistent.
- En el análisis: la traza primaria del haz ya puede ser candidato (`Compute`), pero los mu del haz de 1 GeV (~4 m) caen
  fuera de `kPMax` (600 MeV/c de rango de mu) y su inicio está en la cara frontal: hace falta un modo de 1 GeV.
