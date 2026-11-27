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

## Cómo entra en highland

- `KaonProductionWeight` y `KaonTransportWeight` en `pdSystematics`, como `BeamCompositionWeight`: `EventWeightBase`
  que calcula el peso desde la truth del evento (ancestros completos: `SaveTrueAncestors`; trayectorias de K+:
  `TrueTrajPDGs`). Tablas en `pdSystematics/data` (`BinnedParams` o un fichero ROOT propio, una por modelo).
- Dos modos: **discreto** (un "toy" por modelo: da la predicción de cada modelo y el cambio de las correcciones) y
  **continuo** (parámetros con error: escala de multiplicidad por proyectil y región de energía, inclinación del
  espectro; toys -> covarianza). Propuesta: discreto primero (predicciones y envolvente), continuo después si hace falta
  una covarianza.
- Predicción de cada modelo: R_M = suma de w x (señal true) / suma de w x (partículas del haz), a nivel truth, sin
  reconstruir nada. Sistemático: rehacer r, c y las formas del ajuste con los pesos y mirar cómo cambia el resultado
  medido de los pseudo-datos.

## Cuidados

- **Versión de Geant4**: las tablas del nominal tienen que salir de la misma versión y physics list que la producción
  (dunesw v09_56; `tools/g4models` usa 11.2.2). Si no, el peso del nominal no es 1. Comprobación: tabla del nominal
  -> peso 1 en todos los eventos.
- El repesado solo mueve lo que el nominal produce: sirve si el nominal cubre el espacio de fases de los demás modelos
  (FTFP_BERT produce K+ en todo el rango). Pesos grandes (protones, x2,7-4,6) -> menos estadística efectiva: vigilarla.
- No cambia el resto del evento (conservación de la energía, otras partículas): aceptable para el rendimiento de K.
- Validación: un bloque pequeño simulado de verdad con otra physics list (solo la etapa de Geant4, truth) a 6 GeV,
  comparado con el MC nominal repesado.
- Para C, la elástica y la quasi-elástica de K+ a baja energía difieren mucho entre modelos: el peso de transporte es
  justamente la predicción de C de cada modelo.
