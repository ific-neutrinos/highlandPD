# Servicios (SCE, calorimetría, PID) y ficheros de datos

Movido de CLAUDE.md el 23-nov-2026 (sin cambios de texto).

## Servicios de calorimetría y SCE (hecho, 13-nov-2026)

Decidido con el usuario (primero el bloque de diseño, antes que los bugs sueltos):

- **`pdServiceManager`** en `pdUtils`, con acceso global `pd::services()` al estilo de `ND::params()`. Tiene que ser global porque las correcciones y los sistemáticos no tienen acceso a `ana()`. Usa métodos con tipo (`SCE()`, `Calo()`, `PID()`), creación perezosa (nunca en la inicialización estática), objetos `const` y lista de servicios en el log.
- **Auditoría:** todas las `Calorimetry` y `SpaceCharge` tienen la misma configuración base. Solo cambia estado por evento o por toy: lifetime (`LifetimeVariation`, `SCEVariation`), ModBox A/B (`RecombinationVariation`) y qué SCE usar. Basta con una instancia nominal de cada una, y ese estado viaja como contexto en cada llamada.
- **SCE en los toys sin copias del mapa.** La interpolación (spline natural `"b2e2"` en un eje y bilineal en los otros) es lineal en los valores de los nodos. Variación global: `D_toy = f·D_nominal`. Por vóxel: funciones base del spline (`B_i(x)`, calculadas una vez por eje) por los factores del toy, que ya guarda `ToyExperiment`. Hay que mantener los dos modos (por vóxel era el objetivo; nunca se midieron incertidumbres por vóxel, por eso se usa la global). El sistemático de SCE cuesta hoy ~2 GB y ~10 s (100 mapas de ~20 MB).
- **Validación:** el servicio debe dar salida idéntica bit a bit. El SCE global por factor no saldrá idéntico (hoy el mapa escalado se guarda en `TH3F` float); se acepta con tolerancia, enseñando antes al usuario el tamaño de las diferencias.
- Pasos: (1) servicio con SCE y Calorimetry nominales + contexto, migrando las clases vivas; (2) SCE global por factor; (3) SCE por vóxel; (4) unificar `SCEVariation` y `SCEGeometricVariation`.
- **Paso 2 hecho** (commit `5ae2d90`): `SCEScaling` (por ahora solo `Global`) como argumento opcional de las consultas de `SpaceCharge`, y `CaloContext::SCEScale`. Las variaciones calculan el factor con `GetToyScaling(toy)` y ya no hay mapas por toy ni límite de 100 toys. Memoria 2,44 GB -> 364 MB, inicialización ~9 s -> ~1 s. Se quitó la API que modificaba el mapa y la variación por vóxel antigua (`VarySCEMapLocally`, no usada, que necesitaba una copia del mapa por toy); el paso 3 la reimplementa sin copias.
- **Paso 1 hecho** (commit `9f8d1d9`): `pdServiceManager` con `pd::services().SCE()` y `pd::services().Calo()`. El método se llama `Calo()` y no `Calorimetry()` porque un método con el nombre de la clase la oculta dentro de `pdServiceManager`. `Calorimetry` es inmutable, recibe un `CaloContext` (`NominalContext()` + cambios) y lee sus constantes de `pdUtils.parameters.dat`. Test idéntico. Las clases que solo usan las calibraciones (`SCECorrection`, `HitPositionSCECorrection`, `HitPitchSCECorrection`, `LifetimeCorrection`, `LifetimeVariation`, `SCEVariation`, `dQdxXCalibration`) solo se han validado compilando: no hay minitree para `dEdxCalibration.exe`.
- **Pasos 3 y 4 hechos** (commits `1ae7c28`, `56dbba0`):
  - `SCEVariationBase` reúne lo común (mapa del servicio y `GetToyScaling`). Las dos derivadas mantienen efectos distintos a propósito: `SCEGeometricVariation` (kaones) solo cambia la geometría, porque la calorimetría la cubre `dEdxVariation`; `SCECalorimetricVariation` (antes `SCEVariation`, calibraciones) cambia las posiciones de los hits y el pitch de dQ/dx. No unificarlas.
  - Modo con `pdSystematics.SCE.VariationMode` en `src/pdSystematics/parameters/pdSystematics.parameters.dat`: 0 global (`data/SCE.dat`, sigma 8 %), 1 por vóxel (`data/SCE2.dat`, 21.793 cajas con sigma 5 % de prueba). El modo por vóxel usa un lector propio porque `BinnedParams` tiene `NMAXSYSTSOURCEBINS = 50`.
  - Por vóxel, `SpaceCharge` evalúa el spline con la base cardinal (`_basis`) y los factores de cada nodo, sin copias. Validado con `root -l -b -q test/sce/run_test_sce_voxel.C` frente al método antiguo (copia escalada y splines nuevos): diferencias relativas <= 4e-8.
  - Coste del modo por vóxel en `secondaryKaon.exe` (1000 eventos, 10 toys): 52 s frente a 22 s en global; memoria igual.
  - `SCE2.dat` tiene cajas independientes para los dos volúmenes (42.439); los nodos de x = 0 (cátodo) comparten caja. La implementación antigua repartía los factores por índice de bin entre volúmenes, casi seguro sin querer.
- Las variables de toys solo se rellenan en eventos con super candidato (el corte 3 borra los candidatos si no lo hay): por eso el test usa todo el MC.
- Hecho: quitadas las 6 clases muertas (`CalorimetryCalibration`, `RecombinationMCCorrection`, `dQdx{Cal,Norm,XCal,YZCal}Variation`) y sus `.dat`. Copia en el backup.

Encontrado en la auditoría, pendiente:

- `LifetimeCorrection` (solo en las calibraciones) usa siempre la lifetime de MC. Según el usuario, las calibraciones no se corren sobre datos (solo hay un rastro comentado en `dQdxXCalibration.cxx:90`), así que no se cambia.
- Campo E: `Calorimetry` usa 0,4867 kV/cm y `RecombinationDataCorrection` usa 0,553 (con sus propios ModBox). El usuario no recuerda si es a propósito. Al pasarlos a parámetros, mantener los dos valores con nombres distintos para no cambiar resultados.
- `dQdxXCalibration` lee `$HIGHLANDPDPATH/yz_corrections_mc_lifetime_mypc.root`, un fichero personal que no está en el repo.

## Servicios y ficheros de datos

- `pd::services()` (`pdUtils/src/pdServiceManager`): `SCE()`, `Calo()` y `PID()` (`PIDTables`: plantillas de dE/dx por PDG, energía cinética frente a rango por partícula y tablas NIST de muón y protón; un único servicio porque todo depende de la hipótesis de partícula). Se crean la primera vez que se piden, también dentro del bucle de eventos; el guardia restaura `gDirectory` y evita que los histogramas se cuelguen del directorio actual.
- `pd::DataFile(paquete, fichero)` y `pd::DataDir(paquete)` (`pdUtils/src/pdDataFiles`): único punto para las rutas de datos. `$<PKG>ROOT/data`, o antes `$HIGHLANDPD_DATADIR/<paquete>` si está definida (para tener los datos fuera del repo). Error claro y `exit(1)` si falta algo. No usar `getenv` para rutas de datos.
- Nombres de fichero en `pdUtils.parameters.dat`: `pdUtils.SCE.MapFile`, `pdUtils.Calorimetry.{Norm,XCal,YZCal}File`, `pdUtils.PID.{dEdxTemplatesFile,KEvsRangeFile}`.
- En highland y psyche no hay nada equivalente (solo los singletons `ND::params()` y `ND::versioning()`, y `BinnedParams`). `BinnedParams` hace `exit(0)` si no encuentra su fichero: anotar para la reestructuración de highland. El gestor de servicios y `pd::DataFile` podrían subir a highland como algo genérico.
- Masas: constantes `pdAnaUtils::k{Muon,Pion,Kaon,Proton}Mass` (PDG 2022) y `pdAnaUtils::GetParticleHypothesis(pdg, nombre, masa)`. Las funciones que dependen de la hipótesis avisan por `std::cerr` y devuelven -999 (o -1 en `ComputeCSDARange`) si el PDG no está soportado; no usar valores locales.
- Pendiente: `dQdxXCalibration` lee `$HIGHLANDPDPATH/yz_corrections_mc_lifetime_mypc.root`, que no está en el repo. Las macros de `dEdxCalibrationAnalysis` tienen rutas personales de Fermilab.


## Revisión del uso del SCE (4-dic-2026; `test/sce/sce_check.C`, `test/sce/sce_truth_impl.C`)

Pedida por el usuario antes de la siguiente pasada. Muestras: 5 minitrees de datos de 6 GeV (runs 5758-5762) y 30/115 de MC d01 v1_00.
- **Nuestro `SpaceCharge` reproduce exactamente la corrección de LArSoft** (pandoracali) en los hits del plano 2, en datos y MC:
  diferencia 0,0000 cm (mismo mapa `SCE_DataDriven_180kV_v4`, misma convención x - ox, y + oy, z + oz, TPC del hit). En
  los Prod4 de LArSoft el `E_field_correction` de la calorimetría también es la v4. Corrección media de LArSoft en los hits:
  datos (-2,1, +1,4, -2,6) cm con rms (3,0, 6,2, 8,0); MC (-1,5, +0,5, -1,7), rms (3,1, 5,9, 7,5).
- **Qué viene corregido en los minitrees:** posiciones, pitch, dQdx y dEdx de los hits de calorimetría (LArSoft). **Qué no:**
  `PositionStart/End`, direcciones, puntos de trayectoria (`tp.Position` vacío hasta que se corrige; `PositionStart` = primer
  punto sin corregir), `Length` y **el rango residual de la calorimetría** (RR máximo / Length = 1,02 datos, 1,00 MC; / longitud
  corregida 0,93).
- **En `secondaryKaonProductionXS` las correcciones están apagadas** (`xsAnalysis.ApplySCECorrection = 0`, también
  recombinación y dEdx: la selección se ajustó sin correcciones). Lo de "SCE geométrico y recombinación en datos" es el
  análisis de la tesis (`secondaryKaonAnalysis.ApplySCECorrection = 1`). Corregidas solo `beam_quality_sce`,
  `beam_start_sce`, `beam_cos_bi` y `beam_dir_sce` (copia corregida del primario). Sin corregir: extremos de los candidatos,
  caras, vértice, eje, huecos, `cosbeam`, `k_*`, forced mother y **`cand_prange` (de `Length`)**.
- **Tamaño (trazas de 40-70 cm):** corregir los puntos alarga un 10 % (datos) / 9 % (MC) de media (mediana 6,8 / 4,8 %); la
  cuerda un 8 / 7 %; los hits de LArSoft de las mismas trazas, 8,1 / 6,9 % (camino) y 7,5 / 5,9 % (cuerda): el
  estiramiento es real. Dirección inicial: 4,7 / 3,9 grados de media.
- **Con la verdad del MC (trazas que paran, pureza > 0,8):** en la beam slice la corrección acerca los extremos a los true
  (20,5 -> 13,5 cm de media) y la cuerda (reco/true, mediana 0,889 -> 0,958). Fuera de la slice apenas (61,6 -> 59,4 cm):
  cósmicos sin T0, x desplazada.
- **Problemas encontrados:** (a) `SpaceCharge::ApplyParticlePositionCorrection` (partículas sin puntos de trayectoria) usa
  TPCid = 1 en los dos extremos: no corrige nada en x > 20 cm (y en 0 < x < 20 usa el volumen de x < 0). Lo usan
  `ParticlePositionSCECorrection`, `SCEGeometricVariation` y la copia del primario de `beam_quality_sce` cuando no hay puntos.
  (b) Las trazas forzadas de los candidatos tipo shower (`AnaForcedTrackPD`) no las toca ninguna corrección. (c) Cósmicos sin
  T0: x desplazada, el TPC por posición difiere del del hit en el 16-19 % de los hits fuera de la slice (100 % igual en la
  slice): la corrección geométrica no tiene sentido sin T0.

### Decisión y cambios (4-dic-2026, tarde; sin commit de prueba completa todavía)

**Decisión del usuario:** encender ya el SCE geométrico en `secondaryKaonProductionXS` (y `secondaryKaonPairXS`) y reajustar los
cortes; la d01g queda como referencia "sin SCE". Los arreglos en código compartido valen aunque cambien la tesis: la tesis se
reproduce con el tag `dunesw_v09_56_00d01` (usuario: "no te preocupes, tenemos el tag anterior").
Cambios:
- `SpaceCharge`: `ApplyParticlePositionCorrection` con el TPC de cada extremo (y cada extremo válido por separado: hay
  primarios sin puntos ni `PositionEnd`, -999), longitud escalada con la cuerda; nuevas `CorrectedPosition`,
  `ApplyForcedTrackCorrection` (puntos, extremos, direcciones y longitud de la traza forzada), `ApplySpacePointCorrection` (en
  el sitio), y versiones de `ApplyTrjPoint{Position,Direction}Correction` para un vector de puntos.
- `ParticlePositionSCECorrection`: corrige también las trazas forzadas y los space points.
- `muCandidateUtils.hxx`: hits y puntos de trayectoria con `Position` (corregida) en vez de `Position_NoSCE`
  (`TrackPoints`, `BeamInteraction`, `VcCloud`, vértice true).
- `secondaryKaonProductionXSAnalysis.cxx`: con la corrección encendida, `beam_quality_sce` usa el primario tal cual (sin
  corregir dos veces); descripciones "con SCE". Parámetros: `xsAnalysis.ApplySCECorrection = 1`,
  `pairXSAnalysis.ApplySCECorrection = 1` (dE/dx y recombinación siguen apagadas: la calorimetría ya viene de pandoracali).
- `SCEGeometricVariation` no se ha tocado (beneficia del arreglo del TPC; con la corrección encendida podría corregir dos
  veces las partículas sin puntos: revisar antes de encender el sistemático).

**Prueba local** (15 minitrees de datos, 115 de MC d01; salidas `data/xs_sce_test_data.root`, `mc/xs_sce_test_mc.root` frente
a `xs_qcal_test_*`): el haz entra en la reconstrucción a z ~ 30 cm y la corrección lo lleva a z ~ 0 (igual que LArSoft; un caso
con inicio true 9,3 da 9,3). Por eso el corte de caras (> 10 cm) quita ahora ~27 % de candidatos de la slice en la
preselección (MC 2375 -> 1735, datos 1709 -> 1257): **todos fondo** (pi 361, p 72, e 46, mu cósmico 31; señal 0); antes el
corte no hacía nada en la cara frontal. Señal B en esa muestra: solo 13 (no sirve para el pico). Fallo encontrado y arreglado
(primarios sin `PositionEnd`: 132 de 783 no se corregían). **Prueba repetida el 7-dic** con `1a3c641` (salidas
`xs_sce2_test_*`): `beam_quality_sce` idéntica evento a evento a la de `xs_qcal_test_*` (0 diferencias en datos y MC; con
el fallo diferían 13 y 12) y `beam_quality` = `beam_quality_sce` (302 datos, 437 MC); candidatos preseleccionados iguales
que en `xs_sce_test_*` (el arreglo solo toca primarios).

**Queda (por orden):** (1) hecho (7-dic); (2) regresión de la tesis: no hace falta (usuario, 7-dic); (3) pasada d01h con highland `fix/loadspill-loop` (todas las muestras); (4)
reajustar cortes (caras, eje, vértice, ventanas de p de rango: el pico de B se moverá ~+7 % en p de rango... comprobar con
la señal true de toda la MC) y reentrenar el BDT con carga calibrada y geometría corregida.
