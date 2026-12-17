# highlandPD: contexto para trabajar en este repo

Paquete ProtoDUNE de HighLAND; depende de `../highland` (ver su `CLAUDE.md`). Remoto `github.com/ific-neutrinos/highlandPD`,
integración en `develop`, rama de trabajo `phase2/minitrees` (también en `../highlandAnalysis`). El usuario escribe en español.

Corto a propósito (se carga en cada turno). El detalle va en `notes/`, que se leen **solo cuando hacen falta** (no enlazarlas
con `@`). Handoffs y estado del día: arriba de `notes/diario.md`, nunca aquí; aquí solo cambia "Estado".

## Estado (17-dic-2026)

- **Plan:** `notes/mapa_proyecto.md` (fases 0-4 con criterios de cierre). Fase 0 cerrándose (0.3, push: el usuario). En la fase 1 (cerrar B):
  1.1 hecha; 1.2 a medias (faltan sigma(pi+Ar) con el final en z, pileup y cósmicos); **1.3 abierta: sistemático de eficiencia
  del BDT; el 17 / 4 / 6 % de la nota técnica está RECHAZADO por el usuario, a reevaluar** (propuesta en `notes/diario.md`,
  handoff para el 17-dic); 1.4-1.6 sin empezar. C y A aparcadas.
- **B desblindada** (15-dic) y congelada: cambios solo como arreglos, con los dos resultados en `notes/congelacion_B.md` §9.
  **Nominal = `test/phase2/measB_nominal.cfg`** (lo lee `measB_run.C`; comando en la cabecera; datos d01k, MC d01l/d01lw,
  BDT `opt_bdt_l_cal` 0,23 / gemelo `_h1` 0,20, fondo alisado `bkgMode 4`, pesos del haz `beamW 2`). Datos/MC (pi):
  0,977 / 0,927 / 0,907 a 3 / 6 / 7 GeV.
- **Nota técnica:** `~/Documents/Work/DUNE/analysis/PDSP/claude/technote` (git propio, en inglés, sin remoto).
- **Ficheros de trabajo:** `~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees` (`mc/`, `data/`); macros en `test/phase2/`.
- Física y análisis: `notes/analisis_produccion.md` (diario del análisis; lo último, al final).

## Notas (leer bajo demanda)

- `mapa_proyecto.md`: plan por fases, valoración, decisiones pendientes. Leer antes de decidir qué hacer.
- `diario.md`: handoffs y estado día a día (antes en este fichero).
- `analisis_produccion.md`: análisis de K+ (A, B, C): resultados, macros, definiciones de la señal.
- `congelacion_B.md`: congelación de B y cambios tras desblindar.
- `camino_prd.md`: hoja de ruta a PRD y definiciones de A, B y C.
- `pesos_modelos.md`: pesos por modelo hadrónico.
- `recetas.md`: lo rutinario con comandos (justIN, collect, traer ficheros, persistent, tags).
- `grid_produccion.md`: justIN, workflows, muestras, tokens, mrb en FNAL.
- `modulo_minitrees.md`: módulo `CreateHighlandMiniTree` y lectura de minitrees.
- `servicios.md`: `pd::services()`, SCE, calorimetría, PID.
- `limpieza.md`: limpieza (fases 1-2) y test de regresión. `fase4.md`: reestructuración pendiente.
- `archivo/`: documentos superados (`phase2_20261118.md`). Versiones viejas de este fichero: git y `~/Public/highland/backup/highlandPD/`.

## Forma de trabajar (acordada)

- **FNAL solo lectura para Claude:** mirar y traer a local sí; modificar, borrar, compilar, correr o lanzar, nunca: dar el
  comando al usuario, en una línea y con el entorno cargado. Pasadas en justIN, nunca en las gpvm (aviso de los admins, 14-dic);
  como mucho 3-4 procesos de ROOT por gpvm. Ficheros de justIN: el usuario hace xrdcp a `/exp/dune/data/users/miagarc/<pasada>_<wf>`,
  luego rsync y `NOFETCH=1 fetch_ana.sh` (nunca directamente de /pnfs). Listas de minitrees con URLs xrootd, sin glob.
- **Git:** no tocar `develop`; push y merge, solo el usuario. Commits pequeños y temáticos; compilar tras cada uno. Antes de
  crear una rama, `git status` y preguntar por cambios sin commitear. Todo lo borrado, recuperable (tag o rama de archivo).
- Análisis de la tesis (`secondaryKaon*`) congelado en física: cambios con el test de regresión (`notes/limpieza.md`).
- Números siempre de los logs. Un frente a la vez; lo lateral, como pendiente en las notas.

## Compilar

```bash
source ../highland/scripts/setup.sh && source scripts/setup.sh
source scripts/INSTALL.sh                                   # primera vez
cmake --build build -j8 && cmake -P build/cmake_install.cmake   # recompilar
```

`scripts/DOALL.sh` recompila highland y highlandPD desde cero. Todos los `src/*/src/*.cxx` van a `libhighlandPD.so`; los
`*.exe` dependen solo de ella. No se compilan `secondaryKaonAnalysis/src/coherentfit`, `CreateMiniTreePD.exe` ni `CoherentFit.exe`.

## Qué hay

- Núcleo: `pdEventModel`, `pdIO` (minitrees con `HighlandMiniTreeConverter` de highland), `pdUtils` (`Calorimetry`,
  `SpaceCharge`, `standardPDTree`), `pdCorrections`, `pdSystematics`, `pdBaseAnalysis`.
- Análisis: `secondaryKaonAnalysis` (`secondaryKaon`, `secondaryKaonProductionXS`, `secondaryProton`), `dEdxCalibrationAnalysis`,
  `stoppingProtonAnalysis`, `brokenTracksAnalysis`, `beamWeightsAnalysis`, `pdExampleAnalysis`.
- Nombres (convención de highland): paquetes y clases de análisis en minúscula; `<paquete>.parameters.dat` con prefijo =
  paquete; ejecutable = análisis sin `Analysis`; herramientas en mayúscula.
- Solo en local, ignorado por git: `src/secondaryKaonAnalysis/macros/tesis/` (no borrar).
- Mapa del event model: https://claude.ai/artifact/XNknDD8vLutMiUZ3534GoQ
