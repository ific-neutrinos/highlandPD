# Revisión "tipo PRD" de las medidas A, B y C (27-nov-2026)

Lista hecha tras la revisión de coherencia de la nota técnica (`2fe28ad`), a petición del usuario: qué pediría un
revisor de PRD para que cada medida (o el conjunto) sea publicable. Prioridad: (P1) bloquea la publicación,
(P2) necesario para un resultado sólido, (P3) mejora.

## Común a las tres

- (P1) **Datos.** Todo es MC. Falta: muestra de datos de 6 GeV (runs, disparos con buena calidad y trigger de haz;
  ahora se supone 438.420 = 6 bloques), PID del BI a 6 GeV (eficiencia y pureza de e/mu/pi, K, p con los Cherenkov) y
  comparaciones datos/MC de todo lo que entra en la medida.
- (P1) **Validar en datos las entradas del BDT** con muestras de control: Michel (`cnn_michel`, `michel_own`, `nmich10`)
  con mu cósmicos que paran; carga y dE/dx en el inicio y en la parada (`as_mean5`, `k_dedx`, `dedx_stop`,
  `ar_charge10`) con protones que paran; distribución del score del BDT en datos y MC en las bandas laterales del p de
  rango (250-400 MeV/c, dominadas por fondo).
- (P1) **Capítulo de sistemáticos** (comentado en la nota): detector (SCE, vida media de electrones, recombinación y
  calibración de dE/dx, reconstrucción de Pandora: troceado en los huecos de las APA, traza frente a cascada, asignación a
  la beam slice), haz (momento, material aguas arriba, PID del BI), modelos hadrónicos (producción y transporte de K+,
  sección eficaz pi-Ar), estadística del MC (hoy el MC es ~0,8-1,6 veces los datos: su error no es despreciable).
- (P1) **Dependencia del modelo de las correcciones**: muestras con otras physics lists (Bertini, FTFP_BERT, INCL,
  QGSP) o reweighting (Geant4Reweight cubre pi y p; para K+ habría que desarrollarlo). Mostrar que la corrección cambia
  menos que el error, o redefinir la observable en una aceptancia que lo consiga.
- (P2) **Escala del p de rango**: es el sistemático mayor del ajuste (3-6 %). Dejar libre un desplazamiento de la forma
  del mu en el ajuste (autocalibración con el propio pico) y comprobarlo con mu que paran en datos.
- (P2) **Pileup**: 40 % de los signal muons en el MC. Su tasa depende de la intensidad del haz: medirla en datos (o
  repesar el MC) y propagarla (en B dentro de la beam slice pesa poco, C no B = 2 %).
- (P2) Análisis ciego: congelar selección y método con los pseudo-datos (`v1_06`-`v1_09`) antes de mirar los datos.
- (P3) Comparación con el resultado publicado de la tesis (PRD anterior): los revisores la harán.
- (P3) Otras energías (3 y 7 GeV; hay datos de 1-7 GeV): la región de transición Bertini-FTF es justo la motivación.

## Medida B (la más cercana a publicable)

- (P1) **Definición física del denominador y del numerador.** Ahora ambos se definen con cortes reconstruidos (beam slice
  + calidad del haz): el rendimiento por partícula casi se duplica con la calidad (0,25 % -> 0,48 %). Un resultado
  publicable debe ser por pi+ que entra en el TPC (definido por el BI), con la eficiencia de la calidad del haz y de la
  beam slice corregida (y su diferencia datos/MC), o con una aceptancia definida en truth sin pasar por la reconstrucción.
- (P1) **Corrección de eficiencia grande**: 1/r ~ 14 % (el 86 % de la señal no se ve, sobre todo fuera de la beam slice).
  Su dependencia del modelo (cinemática de las K, dónde paran) y del troceado de Pandora (datos/MC) decide la precisión.
- (P2) Fracción de pi medida en el TPC: matriz del MC (pi que no interaccionan -> sección eficaz pi-Ar de ProtoDUNE,
  CNN EM datos/MC); contrastar con la composición de la línea del haz; estabilidad frente a los cortes (z, CNN).
- (P2) Sistemáticos del ajuste rehechos con los pseudo-datos independientes y combinados (hoy dominados por fluctuaciones).
- (P2) Haz de K: pureza del grupo K del BI (pi mal identificados), K que se desintegran antes del TPC; error estadístico
  ~11 %.
- (P3) Geometría: la observable es de "blanco grueso" de ProtoDUNE; documentar el volumen y la geometría para que se
  pueda comparar con cualquier modelo.

## Medida A

- (P1) **Producción secundaria en el mismo pico (37 % de los mu de K con haz e/mu/pi y BDT).** Restarla con el MC hace
  la medida circular (usa los modelos que pretende probar). Hace falta separarla con la topología: la K encontrada al
  inicio del mu y la distancia de su otro extremo a la traza del haz (no está en `d01c`: añadir el extremo lejano de la
  forced mother) o un ajuste conjunto con variables que distingan primera interacción y secundarias.
- (P1) **Definición**: estricta (superviviente como fondo, irreducible 8,8-11,8 % y dependiente del modelo
  quasi-elástico/difractivo) frente a visible. Un revisor preferirá la visible (sin parámetros arbitrarios).
- (P2) Observable: proponer la multiplicidad de K+ por interacción inelástica de pi+ en el FV (lo mismo que la figura de
  modelos de la introducción) en vez de una sección eficaz absoluta; el denominador (pi que interaccionan, con los
  supervivientes) se valida con la sección eficaz inelástica pi-Ar de ProtoDUNE.
- (P2) La eficiencia depende del espectro de las K (aceptancia 56 % por debajo de 200 MeV, 22 % por encima de 800 MeV):
  dependencia del modelo a través de la forma del espectro, a cuantificar.
- (P3) Diferencial en (T_K, theta_K): necesita la K reconstruida (traza buena en el 25 % de A) y unfolding; de momento,
  solo integrada.

## Medida C

- (P1) **Estadística**: estimación grosera ~50 dispersiones por encima de 20 grados (~14 %), integrada en T_K. Hace falta
  cada pareja: unir BDT + forced mother y las parejas de la tesis (juntas ~1.000 correctas en datos), fuera de la beam
  slice, otras energías.
- (P1) **Definición de la señal a nivel generador**: elástica (hadElastic) y/o quasi-elástica con K+ (en datos
  indistinguibles salvo fragmentos visibles); la truth actual sale de la trayectoria muestreada cada ~2 cm, contaminada
  por dispersión múltiple: usar el proceso de Geant4 en cada punto (el módulo no lo rellena) o un muestreo más fino.
- (P1) **Resolución y eficiencia del codo** en trazas cortas (cuerdas de 3 cm, SCE, dispersión múltiple de K lentas),
  en función del ángulo y de la posición; tasa de codos falsos. Control en datos: protones que paran (también dispersan
  elásticamente y se conocen).
- (P2) Pureza de las parejas (47 %): las parejas incorrectas (protones, piones) también tienen codos; modelarlas o
  subir la pureza con los requisitos de K de la forced mother (chi2 de K frente a p).
- (P2) Sesgo de selección: una dispersión grande puede partir la K y perder la pareja; la eficiencia debe medirse en
  función del ángulo (de ahí el "trozo anterior").
- (P2) Escala de T_K desde el rango de la K; comparación con datos existentes de K+-núcleo a baja energía y con los
  modelos (Bertini) en el rango de la K de p -> nu K+ (T ~ 105 MeV): es el argumento físico más fuerte de C.

## Conjunto

- Una publicación con B como resultado principal (a 6 GeV y, si se puede, 3 y 7 GeV), A integrada si se resuelve la
  separación de secundarias, y C como primera medida de la dispersión de K+ lentos en argón, tiene una historia física
  completa (modelos de Geant4 en la transición, transporte de K para p -> nu K+). Lo más realista: B primero; A y C
  cuando estén las variables de `d01c` y la separación de secundarias.
