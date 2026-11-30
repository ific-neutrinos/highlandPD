# Pesos de modelos hadrónicos para A, B y C (propuesta, 27-nov-2026)

Idea del usuario (27-nov): en vez de simular cada modelo, repesar el MC nominal con pesos por evento (sistemáticos de
highland): cada modelo da un peso distinto según los kaones del evento, y eso se propaga a todo el análisis. Sirve para
dos cosas a la vez: (i) las predicciones de cada modelo para la figura del resultado (B, A y C frente al momento) y
(ii) el sistemático de modelo de las correcciones (eficiencia r, factor c de la calidad del haz, formas del ajuste).

## Comprobación del nominal (28-nov, `run_fnal.sh check` en FNAL)

K+ por colisión inelástica de pi+ en argón, Geant4 10.6.p01: QGSP_BERT 0,0777 (T = 5,6 GeV) y 0,0758 (5,9); FTFP_BERT
idéntico; BERT 0,0886 y 0,0921. MC Prod4a (truth de v1_00): 0,0783 +- 0,0013. **El nominal cierra al 1-3 %**: tablas
de 10.6 válidas. FTF de 10.6 ~0,075 frente a FTFP_BERT de 11.2 ~0,050 a 6 GeV: **factor ~1,5 entre versiones del mismo
modelo** (la versión de Geant4 es una variación grande). Bertini/FTF ~1,2 en 10.6 (1,6-1,8 en 11.2, la figura de la intro).
Siguiente: `run_fnal.sh grid` (5 modelos x 5 proyectiles x 8 energías) -> `kaonprod106.txt`.

## Decisión del usuario (28-nov)

Para comparar modelos se varía **solo la producción** (pesos de producción, un "toy" por modelo); el **transporte** de
K+ queda fijo en el nominal y entra como una **variación aparte de sistemático** (escalas de las secciones eficaces
elástica e inelástica de K+), común a todas las predicciones. Motivo: B es producción x transporte; mezclarlas en un
"modelo" impide saber qué se ve. Las medidas se complementan: C y B con haz de K son sensibles sobre todo al transporte
y lo acotan; B con haz de pi y A, a la producción. Primero: comprobar en la versión de Geant4 de la simulación de la
producción (Prod4a) qué modelo transporta K+ de baja energía en cada physics list.

## Versión de la simulación (28-nov, comprobado en FNAL)

Prod4a (los minitrees de todos los bloques): etapa de Geant4 con dunetpc v09_17_01, larg4 v09_03_01, **Geant4
10.6.p01** (`geant4 v4_10_6_p01c`), physics list **QGSP_BERT** (`protoDUNE_refactored_g4_stage1.fcl`). **Corregido el 28-nov con el código de 10.6.1** (`G4HadronicParameters`, `G4HadronPhysicsQGSP_BERT`): QGSP_BERT usa
BERT < 6 GeV, FTFP 3-25 GeV (transición lineal BERT -> FTF entre 3 y 6) y QGSP > 12 GeV: **a nuestras energías es igual
que FTFP_BERT**; el nominal cruza la transición (3 GeV/c casi todo BERT, 6 y 7 GeV/c casi todo FTF). La comparación de
la 11.2 (BERT 0,09 frente al MC 0,078) no medía una diferencia de versión: a 6 GeV el MC es sobre todo FTF (FTFP_BERT
11.2: ~0,05). Las tablas del nominal se hacen igualmente con la versión del MC: `tools/g4models/run_fnal.sh` (Geant4
10.6.p01 de cvmfs con el HadronicGenerator de Hadr09 de la 10.7.0, el primero que existe; sus proxies usan las
transiciones de la 10.6). Comprobación: K+ por interacción con la distribución de energía del pi al interaccionar.

## Qué se repesa

1. **Producción de K+** (lo que cambia A y B). Por cada K+ producida en una interacción hadrónica (el primer K+ de
   cada cadena: su madre es el proyectil; los pasos K+ -> K+ son transporte), peso
   w = n_M(proyectil, p_proyectil; T_K, cos theta_K) / n_N(...), cociente de la multiplicidad de K+ por interacción
   inelástica entre el modelo M y el nominal N, en bins de energía y ángulo de la K (como el repesado de producción de
   hadrones de T2K con NA61). Peso del evento: producto sobre sus K+ producidas. Las interacciones sin K+ llevan
   (1 - n_M)/(1 - n_N) ~ 1 (n << 1): despreciable.
   - Proyectiles que importan (truth de v1_00): pi+ (primera interacción y la mayoría de las secundarias), K0L, pi-,
     p, n. Momentos: de ~0,5 GeV/c (secundarias) a 7 GeV/c.
   - Tablas: con `tools/g4models` (Hadr09, generador sin transporte) ampliado a esos proyectiles, una rejilla de
     momentos y la distribución (T_K, cos theta_K); una tabla por physics list (Bertini, FTFP_BERT, INCL, QGSP...).
2. **Transporte de K+** (lo que cambia B a través de cuántas K paran, y C directamente). Como Geant4Reweight: a lo
   largo de la trayectoria true de cada K+ (las guardamos), peso de supervivencia exp(-n_Ar * integral(sigma_M -
   sigma_N) dl) por proceso (elástica, inelástica), y sigma_M/sigma_N en el punto donde interacciona. Las secciones
   eficaces K+-Ar de cada modelo salen de Geant4 (G4HadronicProcessStore) en función de T_K.
3. (Opcional) **Sección eficaz inelástica del proyectil** (pi+ -Ar): Geant4Reweight ya existe para pi y p en DUNE.
   Importa para el denominador de A más que para B.

## Cómo entra en highland (diseño del 28-nov)

**Peso por K, no por evento con unitaridad.** Lo que medimos son recuentos de K (B: K+ que paran por pi+; A: K+ por
interacción; los fondos de K, como el pi de K -> pi pi0, también). El valor esperado del recuento bajo M es la suma
sobre las K+ del nominal de w = n_M/n_N en su bin: basta con pesar las K+. Peso del evento = producto sobre sus K+
producidas (casi siempre 0 o 1). No hace falta el factor (1 - n_M)/(1 - n_N) de las interacciones sin K: el número de
partículas del haz (el denominador) no cambia con el modelo de producción, y ese factor (~1,3 %) lo movería sin motivo.
Las K+ que no dejan nada reconstruido no se guardan en el minitree, pero no cambian ningún observable reco; para las
predicciones truth se usa el árbol `truth` (las K de la señal sí están, como ancestros del mu).

**Qué K se pesan (producción).** El primer K+ de cada cadena: ParentPDG != 321, o madre K+ con ProcessEnd distinto de
inelástica (los pasos K+ -> K+ son transporte, peso 1 aquí; los cubre la variación de transporte y la medida C).
Variables del bin, todas en el minitree: proyectil = madre (PDG; momento = `MomentumEnd` de la madre, justo antes de
interaccionar; dirección = `DirectionEnd`), T_K de la K+ (`Momentum` al nacer) y cos theta_K respecto a la dirección
del proyectil. Blanco: argón siempre.

**Tablas.** De `kaonprod106.txt` (`run_fnal.sh grid`): por modelo, proyectil (pi+, pi-, p, n, K0L) y T del proyectil
(0,5 ... 7 GeV), histograma de K+ por colisión en (T_K, cos theta_K): T_K 0-100-200-300-500-800-1500-inf MeV, cos 4
bins (-1, 0, 0,5, 0,8, 1). Entre puntos de la rejilla, interpolación lineal en T del proyectil de n_M y n_N por
separado (no del cociente). w = n_M/n_N; si n_N tiene menos de ~20 K en el bin, se fusiona con el vecino (pesos
ruidosos si no). Fichero ROOT en `pdSystematics/data/kaonProductionModels.root` (un TH3 por modelo y proyectil), leído
una vez. El nominal de las tablas es QGSP_BERT de 10.6 (cierre comprobado: 0,0777/0,0758 frente a 0,0783 del MC).
Modelos: BERT, FTFP (puro), INCL, QGSP_BERT 10.6 (= 1) y, como curva informativa, los de 11.2 (`kaonprod.txt`).

**Código (una función, dos usos).**
1. `pdAnaUtils::KaonProductionWeights(event o true particle) -> vector<float>` (un peso por modelo), en `pdUtils`,
   con las tablas cargadas en un singleton (como `pd::services()`).
2. **Variables del microtree** en `secondaryKaonProductionXS` (y `secondaryKaonPairXS`): `kmodel_w[NMODELS]` en `ana`
   (por evento) y en `truth` (por signal muon, el peso de su K). Las macros (`measB_mock`, `measB_result`, ...) leen
   los microtrees directamente: con esto R_M truth y la medida "como si el MC fuera M" salen sin toys.
3. **`KaonProductionWeight : EventWeightBase`** en `pdSystematics`, para el modo highland propiamente dicho
   (DrawingTools, `weight_syst`): un parámetro = índice de modelo; configuración propia `kaonmodel_syst` con
   NToys = NMODELS y un `ModelToyMaker` (como `ZeroToyMaker`, pero Variations[0] = itoy: toy i = modelo i, peso 1).
   `eweight().AddEventWeight(kKaonProduction, ...)` en `DefineSystematics`, con `ApplyKaonProductionSystematic` en
   el `.parameters.dat`. Modo continuo después (escala por proyectil y región de T, gaussiana, con baseToyMaker).

**Propagación a la medida (sistemático de modelo).** Para cada modelo M: rehacer con los pesos las correcciones que
salen del MC (eficiencia r, c de la calidad del haz, formas del mu de K y del Kpi2 en el ajuste, fracción de pi del
grupo e/mu/pi) y medir los pseudo-datos nominales con ellas; la dispersión del resultado entre modelos (envolvente) es
el sistemático de modelo. Prueba de cierre de verdad: pseudo-datos repesados con M medidos con correcciones nominales
-> deben dar R_M truth (comprueba que la medida no depende del modelo que suponemos).

**Transporte (aparte).** `KaonTransportWeight`: escalas de sigma_el y sigma_inel de K+ (p. ej. +-20 %), peso de
supervivencia exp(-n_Ar (s-1) sigma(T) dl) a lo largo de la trayectoria true de cada K+ (las de 321 se guardan,
`TrueTrajPDGs`) por el factor s en el punto donde interacciona; sigma(T) de Geant4 10.6. Común a todos los modelos.

**Hecho (28-nov, `ed63ee6`):** `pdSystematics/src/KaonProductionModels` (tablas, peso por K+, interpolación,
agrupación con < 20 K en el nominal), `kmodel_w[10]` en `ana` y `truemu_kmodel_w[10]` en `truth` de
`secondaryKaonProductionXS` (el orden de los modelos va en la documentación de la variable y en el log), macro
`test/phase2/kaon_model_tables.C`. Sin `pdSystematics/data/kaonProductionModels.root` todo vale 1. Prueba con la tabla
de 11.2 (nominal FTFP_BERT provisional, 10.000 eventos del minitree de regresión): K+ de la 1a interacción que para,
<w> BERT 1,92, FTFP 0,90, INCL 1,72 (cuadra con los cocientes del generador, mayores a T_K baja); K del haz, 1.
Cuando llegue `kaonprod106.txt`: `root -l -b -q 'test/phase2/kaon_model_tables.C+("<g4models>/kaonprod106.txt,<g4models>/kaonprod.txt:_g4112", "QGSP_BERT", "src/pdSystematics/data/kaonProductionModels.root")'`
(el fichero ocupa ~15 kB: va al repositorio), comprobar el log y lanzar la d01d.

**Tablas hechas (28-nov):** `kaonProductionModels.root` desde `kaonprod106.txt` (200 puntos) + `kaonprod.txt:_g4112`;
nominal QGSP_BERT 10.6; modelos en este orden (índice de `kmodel_w`): 0 BERT, 1 FTFP_BERT, 2 FTFP, 3 INCL, 4 BERT_g4112,
5 FTFP_BERT_g4112, 6 FTFP_g4112, 7 INCL_g4112. En 10.6 QGSP_BERT y FTFP_BERT son idénticos (peso 1 exacto: comprobación
de identidad). Bertini casi no cambia entre versiones (pi+ 6 GeV: 0,094 en 10.6, 0,092 en 11.2); FTF sí (0,078 frente a
0,051). INCL no tiene K0L en 10.6 (peso 1 para ese proyectil). Prueba, 10.000 eventos del minitree de regresión,
<w> de la K+ que para de la 1a interacción (KOrigin 0, 85 mu) / secundarias (KOrigin 2, 128):
BERT 1,41 / 1,05; FTFP_BERT 1 / 1; FTFP 0,99 / 0,43; INCL 1,27 / 1,10; BERT_g4112 1,40 / 1,05; FTFP_BERT_g4112 0,72 / 0,94;
FTFP_g4112 0,64 / 0,78; INCL_g4112 1,31 / 1,09. El <w> del evento en `ana` se mueve 1-3 %.

**Orden de trabajo.** (1) tablas desde `kaonprod106.txt` (macro que hace el ROOT); (2) función + variable del
microtree; comprobar que BERT/QGSP_BERT da en truth de v1_00 la multiplicidad del generador (~0,09/0,078); (3) entra en
la pasada d01d junto con TrueKChain; (4) `measB_result` con las curvas repesadas; (5) EventWeight y toys si hacen falta
DrawingTools; (6) transporte.

## Cuidados

- **Versión de Geant4**: tablas con 10.6.p01 (la de Prod4a, no la de dunesw v09_56, que solo reconstruye); hecho con
  `run_fnal.sh`, cierre del nominal comprobado (28-nov).
- El repesado solo mueve lo que el nominal produce: sirve si el nominal cubre el espacio de fases de los demás modelos
  (FTFP_BERT produce K+ en todo el rango). Pesos grandes (protones, x2,7-4,6) -> menos estadística efectiva: vigilarla.
- No cambia el resto del evento (conservación de la energía, otras partículas): aceptable para el rendimiento de K.
- Validación: un bloque pequeño simulado de verdad con otra physics list (solo la etapa de Geant4, truth) a 6 GeV,
  comparado con el MC nominal repesado.
- Para C, la elástica y la quasi-elástica de K+ a baja energía difieren mucho entre modelos: el peso de transporte es
  justamente la predicción de C de cada modelo.

## Problema de los pesos de FTF a baja energía (30-nov, encontrado al preparar las curvas de B)

Prueba local (`xs_local61d01d.root`, 61 minitrees con el código de la d01d): de 21 mu de B, 6 tienen `truemu_kmodel_w`
**exactamente 0 con FTFP (FTF 10.6)** y 1 con FTF 11.2. Causa: las tablas de FTF puro casi no tienen K+ a baja energía del
proyectil: pi+ T = 1 GeV 1 K / 100.000 (nominal 1.447), p y n T = 2 GeV 1-4 (nominal 70-102), T = 3 GeV p 141 (536). Las
K+ producidas por secundarios de 1-2 GeV de la cascada reciben peso 0. Las tablas están bien: FTF no está pensado para
esas energías (ninguna physics list lo usa por debajo de ~3 GeV: QGSP_BERT = BERT ahí). Además, `Weight()` solo exige
`kMinCount` en la tabla nominal: si el modelo tiene 0 en el bin fino, da 0 en vez de pasar al nivel más grueso.
**Decisión pendiente del usuario:** (a) dejar "FTF puro" tal cual (es lo que predice el modelo fuera de su rango);
(b) definir las variaciones como físicas usables: FTF solo por encima de ~3 GeV y nominal (BERT) por debajo, con la
transición de la 10.6; (c) además, exigir estadística también en la tabla del modelo antes de usar el bin fino. (b) y
(c) cambian `KaonProductionModels` y obligan a otra pasada (los pesos se calculan en la d01d que corre ahora); las
curvas de B por pi+ con FTF 10.6 (-19 % del 28-nov) incluyen este efecto.
- `measB_mock` escribe ya las predicciones por modelo en `resFile` (columnas opcionales) y `measB_result` las dibuja (30-nov).

## Decisiones del usuario (30-nov, tarde)

1. **FTF a baja energía: (b) + (c).** Variaciones como las usaría una physics list: FTF solo por encima de ~3 GeV y el
   nominal (BERT) por debajo, con la transición de la 10.6; y exigir estadística también en la tabla del modelo antes de
   usar el bin fino. Va en la d01e (pendiente de implementar en `KaonProductionModels`).
2. **Modelos: trabajar con los que SE USAN.** Si un modelo da -31 % pero se sabe que no funciona y no se usa, no se
   incluye. Antes de decidir la lista hay que entender qué modelos (physics lists y versiones) se usan o se consideran en
   la comunidad (DUNE, ProtoDUNE, otros experimentos de LAr) a nuestras energías, y en base a eso elegir los de la figura y
   los del sistemático de las correcciones (r, c, formas).
3. **Tamaño de la variación del transporte: pendiente** (el usuario quiere entenderlo y pensarlo).
4. Fondo del ajuste de B: modelo 2 (plantilla x N(1 + a u)) nominal y sistemático de forma con las bandas laterales en
   datos: sí, a revisar con datos.
5. Haz de protones: no se publica a 6 GeV; se decide después de ver 7 GeV.
6. Cuándo producir 3 y 7 GeV: sin decidir.

## Qué modelos se usan (30-nov, búsqueda en la web; a confirmar en el código de Geant4 y LArSoft)

- **LArSoft/DUNE:** larg4 usa por defecto QGSP_BERT (charla de 2020, Yang y Wenzel). La simulación de Prod4a es Geant4 10.6.p01.
  LArSoft pasó a **Geant4 11.2.p02 en producción con v10_20_00 (11-feb-2026)**, y hay versiones de prueba con 11.4. MicroBooNE,
  NOvA y ProtoDUNE-SP usan Geant4Reweight (pi, p) para las incertidumbres hadrónicas.
- **Transiciones:** desde Geant4 10.6, cascada (BERT) -> cuerdas (FTF) entre 3 y 6 GeV para pi, K y nucleones (antes 3-12 GeV en
  FTFP_BERT; QGSP_BERT de antes: Bertini hasta 9,9 GeV). Las listas con INCL++ no cambiaron: QGSP_INCLXX usa INCL por debajo de
  ~3 GeV y Bertini entre 3 y 15 GeV. Por defecto en Geant4 desde la 10.0: FTFP_BERT.
- **Validación:** a pocos GeV Bertini describe mejor que FTF los datos de HARP/NA61 de piones; hay muy poca validación entre 3 y
  100 GeV/c y casi ninguna de K+ (lo que hace valiosa la medida).
- **Correspondencia con nuestras variaciones a 6 GeV:** BERT puro ~ QGSP_BERT de Geant4 <= 10.5 (Bertini hasta ~10 GeV; a
  confirmar si es exactamente así) y ~ QGSP_INCLXX (Bertini por encima de 3 GeV); FTFP_BERT 11.2 = la lista de LArSoft desde 2026;
  nominal = Prod4a (10.6). INCL puro y FTF puro a 6 GeV no los usa ninguna lista: fuera.
- **Propuesta (a decidir por el usuario):** tres predicciones: QGSP_BERT 10.6 (nominal, Prod4a), FTFP_BERT 11.2 (LArSoft actual) y
  Bertini (listas <= 10.5 y QGSP_INCLXX). Medida de B con los 10 bloques de la d01d (`measB_mock_d01d_10bloques.log`, k-fold por
  clave): pi+ 0,0701 +- 9,8 % frente a 0,0721 (-0,3 sigma); predicciones Bertini +13,7 %, FTFP_BERT 11.2 -20,0 %. Separación con
  ~10 % de error: Bertini frente a 11.2, ~3,4 sigma; cada uno frente al nominal, ~1,4 y ~2 sigma (solo estadística). Haz K+:
  insensible a la producción (mide transporte). Figura: `measB_result.C` con `models = "0,5"`.

## Transporte de K+ y su relación con la producción (30-nov, comprobado en el código de Geant4 10.6.p01 de cvmfs)

- Cada proceso hadrónico = sección eficaz + modelo de estado final, independientes. K+ en 10.6 (QGSP_BERT y FTFP_BERT igual):
  inelástico: sección eficaz Glauber-Gribov (`G4ComponentGGHadronNucleusXsc`, `G4BertiniKaonBuilder`); estado final Bertini
  < 3 GeV, transición a FTF en 3-6 GeV (`G4HadronicParameters`: 3 y 6 GeV), FTF arriba. Elástico: sección eficaz Glauber-Gribov
  elástica; estado final tipo Gheisha (`lhep0`, `G4HadronElasticPhysics.cc`: "kept Gheisha elastic as final-state model").
- Producción (pi/p/n + Ar -> K+) y estado final del inelástico de la K+ los hacen los MISMOS códigos (Bertini, FTF): un cambio
  real de lista o versión cambia los dos a la vez. Nuestros pesos solo cambian la producción: las curvas son "producción de M
  con el transporte de la 10.6".
- B = producción x supervivencia hasta parar en el volumen activo. A baja energía la K+ no se absorbe (extrañeza): inelástico =
  quasi-elástico (K+ sigue) o intercambio de carga (K0: se pierde). Elástica: dirección (contención, recorrido).
- **Haz K+:** su "insensibilidad" a la producción es un artefacto (las K del haz llevan peso 1; no hay tablas de K+ como
  proyectil). La interacción de la K+ de 6 GeV la hace FTF (K+ delantera o no): eso no se varía hoy.
- Repesado del transporte (propuesto): por K, w = s^n_int exp(-(s-1) n sigma L) con sigma(T) de las tablas de Geant4 a lo largo de
  la trayectoria true (tenemos trayectoria y proceso por paso); variaciones: escala de sigma_inel, de sigma_el, fracción QE/CEX,
  estado final a alta energía (haz K). Tamaño: datos de sigma(K+ núcleo) frente a Glauber-Gribov, y la propia medida C.
  Tablas sigma(T) de K+ en Ar de 10.6 y 11.2 con `tools/g4models`. Pendiente de decisión del usuario.
- **Foco del usuario (30-nov): pi+ Ar -> K+.** ¿Entran los modelos que medimos en el transporte de esas K? Prácticamente no:
  energía cinética al nacer de las K de los mu de B con KOrigin 0-2 (d01d v1_00-v1_05, 11.716): mediana 286 MeV, > 1 GeV 14 %,
  **> 3 GeV 1,3 %**. Por debajo de 3 GeV el estado final del inelástico de la K+ es Bertini en la 10.6 y en la 11.2, y sección
  eficaz (Glauber-Gribov) y elástica (Gheisha) no dependen del modelo de producción. La diferencia BERT/FTF y 10.6/11.2 que
  medimos está en la interacción del pi (y de los secundarios de 1-3 GeV): repesar solo la producción es correcto para el haz pi.
  El transporte (40 % de estas K con algún K+ -> K+) es un sistemático común a todas las predicciones (mueve el punto, no la
  separación entre modelos); tamaño pendiente. Haz K+: aparcado.
- **Haz K+ (30-nov): pendiente, por decisión del usuario.** Ninguna K del haz se para sin interaccionar: 0 % con un trozo, 27,5 %
  con 2, 45,3 % con 3, 27 % con más (1.732 mu de B con KOrigin 3, d01d v1_00-v1_05; T inicial mediana 5,5 GeV, cadena 3,4 m).
  B con haz K mide la producción de K+ delantera en K+ Ar -> K+ X (primer paso a ~5,5 GeV: ~83 % FTF en la 10.6; los
  siguientes, Bertini) y la sigma inelástica de la K+ a GeV. Los pesos actuales dan peso 1 a los pasos K+ -> K+ (no hay tablas
  de K+ como proyectil). Por hacer: tablas K+ Ar -> K+ X con `tools/g4models` y pesar cada paso K+ -> K+.
