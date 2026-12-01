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

## Estado actual (1-dic-2026; detalle en las notas)

- **Rama de trabajo:** `phase2/minitrees` en highlandPD y `../highlandAnalysis`. Push solo cuando lo pida el usuario (lo hace él). highlandPD subido hasta `df2ed7c` (30-nov); highlandAnalysis al día. Nunca más de 3-4 procesos de ROOT por dunegpvm; no recompilar con ejecutables corriendo (la compilación de `/exp` la comparten todas las máquinas).
- **FNAL:** solo lectura para mí (ver "Forma de trabajar"). Autenticación: el xrootd de dunesw lee con el proxy de `justin get-token` (`/tmp/x509up_u<uid>`, por máquina); `Auth failed` = proxy caducado (`justin get-token`, no `htgettoken`). Para contar procesos por ssh: `grep -c "[s]econdaryKaon..."` (si no, se cuenta el propio comando).
- **Pool de dCache (30-nov):** cayó por la mañana (`Pool unavailable [1010]`, `IGNORED` en los logs) y volvió a mediodía. d01d y d01e perdieron ~2-3 % de minitrees; se repetirán en la próxima pasada (decisión del usuario, 1-dic). La copia a persistent se completó al reintentar.
- **Tags:** `dunesw_v09_56_00d01` (highland `50e0989`, highlandPD `5d7f3f9`, highlandAnalysis `5cf5a24`), tarball `0808ff92`. Producción `d01` (MC 6 GeV) completa: `v1_00`-`v1_05` (366.460 eventos, MC) y `v1_06`-`v1_09` (339.000, pseudo-datos). **Persistent:** v1_00-v1_09 copiados (1-dic).
- **Pasadas del análisis (`secondaryKaonProductionXS`, reparto: 01 v100 v102 v107; 02 v103; 03 v106; 04 v101 v105; 05 v104 v108; 06 v109):** d01c (10 bloques, en local, juntados `xs_v100to105d01c.root` y `xs_v106to109d01c.root`; referencia del k-fold). **d01d** (`aec268f`: pesos de modelos, `TrueKChain`, extremo lejano): 10 bloques en local, -2,8 % de eventos (pool); juntados `xs_v100to105d01d.root` y `xs_pd_v106v108v109d01d.root`. **d01e** (`df2ed7c`, acabada; ver 1-dic): FTF puro solo > 3 GeV y estadística en la tabla del modelo; verdad por proceso de C (`truekc_nhe*`, `nqe5/10`, `ncs5`, `heang/heke/qeang/qeke[5]`); unión del extremo lejano (`cand_fmc_prev*`, `farn5/10`, `farhits10`); ángulos locales con hits (`cand_hseg_*`, `cand_fmc_hseg_*`); +15 % de CPU.
- **1-dic:** d01e acabada (10 bloques, `df2ed7c`, 2,0 % de minitrees saltados por el pool; no se repiten por ahora) y en local, juntada en `xs_v100to105d01e.root` y `xs_v106to109d01e.root`. B: pi+ 0,0703 +- 9,9 % frente a 0,0721; modelos BERT 10.6 +13,7 %, FTFP_BERT 11.2 -20,1 % (FTF 10.6 ya sin artefacto); figura `figs/measB_result_d01e.png`. C (`measC_join.C`): 42 % de las uniones > 20 grados son quasi-elásticas (verdad `truekc_npieces > 1`); `farvtx` separa, `prevchi2k`/`prevdedx` no; `cand_hseg_*` no separa (cola por segmento). Copia a persistent completa (v1_00-v1_09). **7 GeV: workflow 23619** (lanzado por el usuario el 1-dic con `BEAM_MOM`, highlandAnalysis `99c79c6`: el fcl fijaba `NominalBeamMom` 6.0); comprobar en un minitree `beam_nominal_mom = 7` y eventos por fichero. Tablas de modelos con 7 GeV en la 11.2 (`1196db5`). 3 GeV: prestage falló (`RecursionError` de samweb), el usuario lo relanza. Disparos de datos a 6 GeV: pendiente.
- **k-fold:** gemelo del BDT (`opt_bdt_final_h1`, umbral 0,20) para las entradas pares; **con d01d/d01e, siempre `kfoldRef = "xs_v100to105d01c.root"`** (`kfold_keys.h`, por clave de evento).
- **Selección: BDT** (decisión del usuario). Dentro, 10 variables (`as_mean5,k_dedx,k_n,cnn_michel,michel_own,nmich10,cosbeam,dedx_stop,ar_charge10,intpeak`), umbral 0,19. Fuera, punto dulce 13 variables (`cosmiccrit` aparcado).
- **Medida B (haz pi+; nominal: k-fold por clave, fondo modelo 2):** d01d 10 bloques (`measB_mock_d01d_10bloques.log`): 0,0701 +- 9,8 % frente a 0,0721 (-0,3 sigma); en datos con todo el MC ~8 % estadístico. **Modelos decididos (30-nov): solo los que se usan:** QGSP_BERT 10.6 (nominal, Prod4a), FTFP_BERT 11.2 (LArSoft desde feb-2026, -20,0 %), Bertini (~listas <= 10.5 y QGSP_INCLXX a 6 GeV, +13,7 %): ~3,4 sigma entre los dos extremos sin sistemáticos; INCL y FTF puros fuera (`measB_result.C` con `models = "0,5"`). En pi+ Ar -> K+ el transporte de las K no depende de esos modelos (98,7 % nacen < 3 GeV: Bertini en todas): sistemático común, tamaño pendiente. **Haz K+ (pendiente):** todas las K del haz que paran han hecho K+ -> K+ (mide la K+ delantera, FTF a ~5,5 GeV); hacen falta tablas de K+ como proyectil. Protones tras ver 7 GeV; 3 y 7 GeV sin fecha (lo que más reforzaría B). Detalle: `notes/pesos_modelos.md`.
- **Medida C:** definición revisada (abajo). Con la cadena true (d01d): el 42 % de las uniones de la K con otro trozo son quasi-elásticas (señal) y el 58 % vértice de producción; c = 0,62-0,73 en la medida con la unión (antes 0,12 con la verdad de trayectoria). Planteamiento del usuario: toda K vale para la elástica; si hay unión > 20 grados se clasifica (fiesta hadrónica o quasi-elástico) con las variables nuevas y solo cuenta como quasi-elástico en el segundo caso. Elástica (pocos grados): ajuste de los ángulos locales con hits con la dispersión múltiple modelada (calibrada con los mu); con 1.000 ficheros la cola de la resolución (1,7-4,5 %) domina: hace falta codo con posición libre, 3D y limpieza de hits. Denominador por intervalos de energía (thin slice); la energía del quasi-elástico es la de la K que llega.
- **Siguiente:** (1) 7 GeV: revisar el 23619 (`beam_nominal_mom`, eventos por fichero) y producir; (2) C: método de los hits (codo con posición libre, 3D, limpieza, ángulos por par con rango residual: otra pasada) y clasificación de uniones con `farvtx`; (3) sistemático de modelo y sistemáticos de B; (4) disparos de datos a 6 GeV.
- **En local** (`~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees/mc`): `xs_*d01`, `d01b`, `d01c`, `d01d`, `d01e`, `pair_v1XXd01.root` (10), `segang_v100_1k.root`, `opt_flat3_v100to105d01.root`, BDT `opt_bdt_final/` y `opt_bdt_final_h1/`.
- **Simulación (Prod4a):** Geant4 10.6.p01, QGSP_BERT (= FTFP_BERT a nuestras energías: BERT < 6, FTFP 3-25). Los puntos de la trayectoria true de las K llevan el proceso de Geant4 (`Process`: hadElastic, CoulombScat, ...).
- **Resultado:** K+ parados por partícula del haz frente al momento (pi+, K+), datos frente a MC nominal y modelos (pesos), a 3, 6 y 7 GeV (decisión del usuario). Prototipo a 6 GeV: `measB_result.C`.
- **Definiciones decididas (27-nov, `camino_prd.md` punto 2):** B = K+ que paran en el volumen activo por pi+ (K+) que entra en el TPC (mu de B con la K en el volumen activo / BR 0,6356; se mide con calidad del haz y se corrige con c del MC); A = multiplicidad de K+ por interacción inelástica de pi+ en el FV, definición estricta; C = dispersión hadrónica con un K+ en el estado final (elástica + quasi-elástica) a lo largo de toda la K, **theta > 20 grados, 10 y 30 variantes, sin separar elástica de quasi-elástica en el primer artículo (decisión del usuario, 1-dic: dominada por el quasi-elástico; la elástica de ángulo pequeño, fuera)**, y aparte sin actividad visible; verdad por proceso de Geant4 (`truekc_nhe*`, hadElastic: las elásticas de K+ en Ar son de pocos grados); dispersión múltiple y Coulomb como fondo modelado en el ajuste (calibrado con los mu).
- **Decisiones del usuario (26-nov):** B solo en la beam slice por ahora; el p se queda; selección = BDT; señal de A con el haz en el FV; opción a sí (marcada); `cosmiccrit` aparcado.
- **Señal:** signal muon = mu+ de K+ -> mu+ nu de una K+ en reposo. Capas: C cualquiera, B KOrigin 0-3, A 0-1. Pileup del haz (KOrigin 6) fuera de tiempo.
- **Nota técnica:** `~/Documents/Work/DUNE/analysis/PDSP/claude/technote` (git propio, en inglés; última `deddfd1`, 30-nov: B con pseudo-datos independientes, k-fold, fondo con plantilla, modelos que se usan y transporte; C rehecho, definición revisada y uniones quasi-elásticas). Intro con QGSP_BERT 10.6 y el cierre del nominal. Datos de 6 GeV = 438.420 disparos (1,196 x seis bloques). Números siempre de los logs. Figuras apiladas con la señal abajo. Pendiente: figura de modelos de la intro con la rejilla de 10.6 (`kaonprod106.txt` ya en `tools/g4models`).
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
