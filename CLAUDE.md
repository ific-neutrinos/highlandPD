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
- `notes/camino_prd.md`: hoja de ruta hasta mandar A, B y C a PRD (27-nov): qué falta, por dependencias, camino crítico y alcance del primer artículo.

## Estado actual (28-nov-2026, al cerrar; detalle en las notas)

- **Rama de trabajo:** `phase2/minitrees` en highlandPD y `../highlandAnalysis`. Push solo cuando lo pida el usuario (lo hace él). **Sin subir:** highlandPD desde `4d17ea7` (34 commits: pesos de modelos y tabla, k-fold, fondo del ajuste, recetas). highlandAnalysis, al día con el remoto. Nunca más de 3-4 procesos de ROOT por dunegpvm; no recompilar con ejecutables corriendo (la compilación de `/exp` la comparten todas las máquinas).
- **FNAL, autenticación (corregido el 28-nov):** el xrootd de dunesw no usa tokens: lee con el proxy de `justin get-token` (`/tmp/x509up_u<uid>`, por máquina). `Auth failed` = proxy caducado: `justin get-token`, **no** `htgettoken`. Receta en `notes/recetas.md`.
- **Tags:** `dunesw_v09_56_00d01` (highland `50e0989`, highlandPD `5d7f3f9`, highlandAnalysis `5cf5a24`), tarball `0808ff92`. Cambios del módulo para `d02`: `notes/modulo_minitrees.md`.
- **Producción `d01` (MC 6 GeV), completa:** `v1_00`-`v1_05` (366.460 eventos, MC) y `v1_06`-`v1_09` (339.000, pseudo-datos), recogidos y validados; listas xrootd hechas. Copia a persistent: receta 5.
- **Pasada d01c hecha (28-nov):** `xs_v1XXd01c.root` de los 10 bloques, en local y juntados en `xs_v100to105d01c.root` (mismo orden de eventos que `opt_flat3`) y `xs_v106to109d01c.root`. Parejas `pair_v1XXd01.root` en local salvo `v1_04`, **relanzado en FNAL al cerrar** (fallaba por el proxy): traerlo y hacer C (`measC_fm`, `measC_compare`, `measC_mock` con v1_06-v1_09 de pseudo-datos).
- **Siguiente pasada (d01d), cuando acabe `pair_v104`:** push de highlandPD (hasta `2803028` o posterior), pull y `cmake build && cmake --build build -j4 && cmake -P build/cmake_install.cmake` en FNAL; `secondaryKaonProductionXS` sobre los 10 bloques -> `xs_v1XXd01d.root`, mismo reparto que la d01c (A v103; B v106; C v100 v102 v107; D v101 v105; E v104 v108; F v109), con el bucle de `justin get-token` en las máquinas con varios bloques. Lleva `TrueKChain` (C), extremo lejano de la forced mother (A) y pesos de modelo. Comprobar en el log `KaonProductionModels: ... nominal QGSP_BERT`.
- **En local** (`~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees/mc`): `xs_*d01`, `d01b`, `d01c`, `pair_v10Xd01.root`, `opt_flat3_v100to105d01.root`, BDT `opt_bdt_final/` (mitad par) y su gemelo `opt_bdt_final_h1/` (mitad impar).
- **Selección: BDT** (decisión del usuario). Dentro, 10 variables (`as_mean5,k_dedx,k_n,cnn_michel,michel_own,nmich10,cosbeam,dedx_stop,ar_charge10,intpeak`), umbral 0,19. **k-fold (28-nov):** gemelo entrenado con la mitad impar (`opt_bdt2.C` `trainHalf=1`), umbral 0,20 (misma eficiencia de señal); cada evento con el BDT que no lo vio (par -> gemelo): todo el MC útil. Fuera, punto dulce 13 variables (`cosmiccrit` aparcado).
- **Medida B, medida simulada completa (28-nov, `measB_mock` con `pdFile`, `weights2`, `bkgMode`):** MC = v1_00-v1_05 (k-fold), PD = v1_06-v1_09. Fracción de pi con `beam_reach` (mu reconocidos 72 %, antes 32 %; zMu 550). Errores incluidos: ajuste, estadística del MC en r (binomial) y de las plantillas (300 réplicas Poisson). **Fondo del ajuste propuesto: plantilla del MC x N(1 + a u) (`bkgMode` 2)**: exp(pol2) libre absorbía señal (-14 % en PD) y la plantilla alisada sesga el haz K. Con el modo 2: pi+ 0,0693 +- 9,8 % frente a 0,0721 (-0,4 sigma), K+ 0,296 +- 14,4 % frente a 0,290 (+0,1 sigma), pulls limpios. A datos y con todo el MC: pi+ ~8 % estadístico. Falta: sistemático de forma del fondo (bandas laterales en datos), y los demás sistemáticos de B (c, detector, modelo en r).
- **Pesos de modelos (28-nov, `notes/pesos_modelos.md`):** `pdSystematics/src/KaonProductionModels` + tabla `pdSystematics/data/kaonProductionModels.root` (Geant4 10.6.p01 de `tools/g4models/run_fnal.sh` en la nota técnica, nominal QGSP_BERT; cierre con el MC 1-3 %); `kmodel_w[10]` (ana) y `truemu_kmodel_w[10]` (truth); orden: 0 BERT, 1 FTFP_BERT (= nominal), 2 FTFP, 3 INCL, 4-7 los mismos de 11.2. Solo producción; transporte aparte. B por pi+ a 6 GeV frente al nominal: Bertini e INCL +14 %, FTF 10.6 -19 %, FTFP_BERT 11.2 -22 %, FTF 11.2 -32 %; haz K+ ~insensible (transporte). Con ~10 % de error total: Bertini frente a FTF 11.2 ~4 sigma, Bertini frente al nominal ~1,4 sigma; 3 y 7 GeV ayudarán (transición BERT -> FTF). Sin hacer: `EventWeight` con toys, transporte.
- **Simulación (Prod4a):** Geant4 10.6.p01, QGSP_BERT (= FTFP_BERT a nuestras energías: BERT < 6, FTFP 3-25). FTF 10.6 da ~1,5 veces más K+ que FTF 11.2; Bertini casi igual entre versiones.
- **Decisiones de B (30-nov, `notes/pesos_modelos.md`):** FTF solo > ~3 GeV + estadística en la tabla del modelo (d01e); solo modelos que se usan (estudiar cuáles); transporte pendiente; fondo modelo 2; protones tras ver 7 GeV.
- **Siguiente (propuesto al cerrar):** (1) C con las parejas cuando llegue `pair_v104`; (2) d01d en FNAL; (3) con la d01d: curvas de modelos en `measB_result` y sistemático de modelo (rehacer r, c, formas con los pesos); (4) resto de sistemáticos de B; (5) pasar a la nota el k-fold, el fondo con plantilla y los errores nuevos (capítulo 5 aún con exp(pol2) y solo el BDT final).
- **Resultado:** K+ parados por partícula del haz frente al momento (pi+, K+), datos frente a MC nominal y modelos (pesos), a 3, 6 y 7 GeV (decisión del usuario). Prototipo a 6 GeV: `measB_result.C`.
- **Definiciones decididas (27-nov, `camino_prd.md` punto 2):** B = K+ que paran en el volumen activo por pi+ (K+) que entra en el TPC (mu de B con la K en el volumen activo / BR 0,6356; se mide con calidad del haz y se corrige con c del MC); A = multiplicidad de K+ por interacción inelástica de pi+ en el FV, definición estricta; C = dispersión hadrónica con un K+ en el estado final (elástica + quasi-elástica) a lo largo de toda la K, **theta > 5-10 grados (fijado por la resolución; revisado el 30-nov)**, 20 y 30 variantes, y aparte sin actividad visible; verdad por proceso de Geant4 (`truekc_nhe*`, hadElastic: las elásticas de K+ en Ar son de pocos grados); dispersión múltiple y Coulomb como fondo modelado en el ajuste (calibrado con los mu).
- **Decisiones del usuario (26-nov):** B solo en la beam slice por ahora; el p se queda; selección = BDT; señal de A con el haz en el FV; opción a sí (marcada); `cosmiccrit` aparcado.
- **Señal:** signal muon = mu+ de K+ -> mu+ nu de una K+ en reposo. Capas: C cualquiera, B KOrigin 0-3, A 0-1. Pileup del haz (KOrigin 6) fuera de tiempo.
- **Nota técnica:** `~/Documents/Work/DUNE/analysis/PDSP/claude/technote` (git propio, en inglés; última `0d2ed47`). Intro con QGSP_BERT 10.6 y el cierre del nominal. Datos de 6 GeV = 438.420 disparos (1,196 x seis bloques). Números siempre de los logs. Figuras apiladas con la señal abajo. Pendiente: figura de modelos de la intro con la rejilla de 10.6 (`kaonprod106.txt` ya en `tools/g4models`).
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
