# Qué nos falta para mandar A, B y C a PRD (hoja de ruta, 27-nov-2026)

Planteado por el usuario el 27-nov: no una revisión de la nota como si fuera el artículo, sino el trabajo que falta
hasta poder mandarlo. Sustituye a la "revisión tipo PRD" del mismo día (sus puntos están incorporados aquí). Orden: por
dependencias. Estado de partida: todo en MC; selección (BDT) cerrada; B cerrada en pseudo-datos (cuartos de la mitad
impar de v1_00-v1_05); A con estadística conocida pero sin método para la producción secundaria; C con el método
montado y sin números.

## 1. Cerrar las tres medidas en MC con pseudo-datos independientes (pasada d01c en marcha)

- B: cierre, pulls y sistemáticos del ajuste con v1_06-v1_09 de pseudo-datos y la mitad impar de v1_00-v1_05 de MC;
  fracción de pi con `beam_reach`; escala del p de rango libre en el ajuste (autocalibración con el pico).
- C: parejas con la forced mother (opciones 1 y 2 de `measC_fm.C`) y unión con las de la tesis; rendimiento del codo
  (resolución, eficiencia y codos falsos frente al ángulo y a T_K); medida simulada (`measC_mock.C`).
- A: primera medida simulada integrada y dependencia del modelo de la resta de la producción secundaria (37 % del pico).

## 2. Decisiones de definición (del usuario; condicionan todo lo demás)

**Decididas el 27-nov (las tres recomendaciones):** B por pi+/K+ que entra en el TPC (K+ parados en el volumen activo); A multiplicidad estricta; C elástica + quasi-elástica, theta >= 20 grados (**revisado el 30-nov**: umbral 5-10 grados fijado por la resolución, 20 y 30 variantes; verdad por proceso de Geant4; la dispersión múltiple como fondo modelado en el ajuste). Detalle en CLAUDE.md y en la nota.

- B: observable físico. Ahora numerador y denominador dependen de la reconstrucción (beam slice + calidad del haz; el
  rendimiento por partícula pasa de 0,25 % a 0,48 % con la calidad). Llevarlo a "por pi+ que entra en el TPC" con la
  corrección de esos cortes, o definir una aceptancia en truth.
- A: estricta o visible (opción a, irreducible 8,8-11,8 %); publicar como multiplicidad de K+ por interacción inelástica
  de pi+ en el FV (lo que muestra la figura de modelos de la intro).
- C: elástica sola o elástica + quasi-elástica con K+; umbral de ángulo (>= 20 grados por la dispersión múltiple).

## 3. Siguiente versión del módulo y del análisis (d02), antes de los datos

- Extremo lejano de la K (forced mother) y su distancia a la traza del haz: separar primera interacción de secundaria en A.
- BI con varias partículas (pileup en datos) y truth de las primarias del pileup (MC): ya en `modulo_minitrees.md`.
- Truth de C: ~~el proceso de Geant4 por punto de trayectoria no está en Prod4a~~ **corregido el 30-nov: sí está** (los
  puntos de la trayectoria de las K llevan `Process`: hadElastic, CoulombScat, kaon+Inelastic), y la d01e lo usa (verdad
  por proceso en `TrueKChain`).

## 4. Datos de 6 GeV

- Producir los minitrees de datos (prestage, workflows, validación; la prueba de noviembre fue el run 5770, 100 ficheros).
- Definir la muestra: runs, calidad, trigger de haz, número de disparos (ahora se supone 438.420 = 6 x v1_00, sin medir; la tabla 3.2 de la tesis del usuario da ~690 k disparos con BI a 6 GeV; ver `grid_produccion.md`).
- PID del BI a 6 GeV (Cherenkov): eficiencia y pureza de e/mu/pi, K, p. Cortes de calidad del haz con los parámetros
  de datos.
- Calibración de las entradas del BDT: `as_mean5` y `ar_charge10` son carga cruda (ADC x tick); asegurar la misma escala
  en datos y MC (ganancia, vida media) o sustituirlas por variables calibradas.

## 5. Validación datos/MC con muestras de control

- Mu cósmicos que paran: Michel (`cnn_michel`, `michel_own`, `nmich10`), escala y resolución del rango, chi2 de mu.
- Protones que paran: dE/dx y carga en el inicio y la parada (`k_dedx`, `dedx_stop`, `as_mean5`, `ar_charge10`); codos
  y dispersión (control de C).
- Score del BDT en las bandas laterales del p de rango (250-400 MeV/c).
- Reconstrucción de Pandora: fracción de eventos con beam slice, troceado en los huecos de las APA, traza frente a
  cascada (21-49 % de los signal muons son cascadas).
- Fracción de pi: contraste con la composición de la línea del haz.

## 6. Sistemáticos (método y presupuesto por medida)

- Detector: SCE, recombinación y calibración de dE/dx, vida media, reconstrucción de Pandora.
- Haz: momento, material aguas arriba, PID del BI, pileup (tasa en datos frente a MC).
- Modelos: producción y transporte de K+ (otras physics lists o reweighting; para K+ no existe), sección eficaz pi-Ar.
  Lo más costoso. Para B, la eficiencia total es ~14 % (el 86 % de la señal no se ve): su dependencia del modelo
  decide la precisión real.
- Ajuste (con los pseudo-datos independientes) y estadística del MC (el MC es ~0,8-1,6 veces los datos).

## 7. Predicciones de modelos para la comparación

**Decidido el 27-nov:** con pesos por evento en highland (ver `pesos_modelos.md`), no con simulaciones aparte; y el
análisis se hará también a 3 y 7 GeV.

- B, A y C en truth con varias physics lists (Bertini, FTFP_BERT, INCL, QGSP) y versiones de Geant4. Solo necesitan la
  etapa de G4, sin reconstrucción: mucho más baratas que una producción completa.
- Comprobar la versión de Geant4 de dunesw v09_56 y su transición Bertini-FTF (TODO de la intro).

## 8. Opcional, pero refuerza mucho

- 3 y 7 GeV (MC y datos): la región de transición Bertini-FTF es la motivación; el BDT puede necesitar reentrenarse.

- **C: MCS y resolución angular medidas en datos con las muestras de 1 GeV (propuesta del usuario, 10-dic; aparcada
  hasta desblindar B).** La MCS depende solo de pβ y de la longitud del segmento (Highland): medida en datos, junto con la
  resolución angular del detector y con el mismo cálculo de ángulos con hits (`cand_hseg_*`), se traslada a los K por
  intervalos de pβ. Muones (haz de 1 GeV y cósmicos con T0 que paran, para pβ bajo) = muestra limpia, solo
  electromagnética: calibran núcleo, cola de dispersión simple y cola de la resolución (lo que limitaba C: 1,7-4,5 %).
  Protones del haz que paran (cubren pβ 730 -> 0, la escala de los K) = cierre del método completo, porque tienen
  elástica hadrónica como los K: medir la elástica pAr con el mismo método y compararla con datos externos. En el
  ajuste, como plantilla (forma del MC corregida datos/MC con los muones, incertidumbre de la corrección como
  sistemático), no como resta. Escalas: elástica K+Ar a ~400 MeV/c ~ħc/(pR) ≈ 7 grados; MCS en 1,5 cm a pβ = 250 MeV
  ≈ 1 grado. Útil también a theta > 20 grados (su fondo es la cola). **Comprobado (10-dic): los minitrees de 1 GeV
  guardan la partícula del haz con todos sus hits con posición 3D en los tres planos (~1,7 hits/cm en colección): no
  hay que rehacer la producción** (los `TrjPoints` salen a -999 en el punto mirado; no hacen falta).

## 9. Cierre

- Congelar el análisis con los pseudo-datos; abrir los datos (B primero); comparar con el resultado publicado de la tesis.
- Completar la nota (datos, sistemáticos, resultados) y pasar la revisión interna de DUNE.

## Camino crítico y alcance

- 1-3 son lo inmediato y dependen de nosotros; 4-6 (datos, validación, sistemáticos) son el grueso y marcan cuándo se
  puede mandar.
- Primer artículo propuesto: B a 6 GeV (por pi+ y por K+) con comparación de modelos, y C si el codo funciona y la
  estadística llega (~50 dispersiones por encima de 20 grados, estimación grosera). A después, cuando esté resuelta la
  separación de la producción secundaria.

- **1-dic, decisión del usuario sobre C:** dispersión con un K+ en el estado final por encima de 20 grados (10 y 30 variantes), sin separar elástica de quasi-elástica en el primer artículo; la elástica de ángulo pequeño, fuera. El método de los hits deja de estar en el camino crítico de C (mejora la variante de 10 grados y la eficiencia en los codos que Pandora no parte). Detalle: `analisis_produccion.md` (1-dic).

## Decisiones del usuario (1-dic) sobre el plan a largo plazo

1. **Un único artículo** con B y C (y A si llega); solo si los resultados tienen suficiente peso por separado se
   plantearía dividirlos.
2. **No se corre sobre datos** (ni producción de minitrees de datos) hasta tener los pseudo-datos absolutamente
   cerrados (B y C).
3. **Datos a ciegas** hasta congelar el análisis con los pseudo-datos (solo muestras de control y bandas laterales
   cuando se abran).
4. Orden de trabajo: primero revisar la nota técnica entera (estado al día y, en cada sección, qué queda por hacer, qué
   no sabemos y qué hay que mejorar, para que el usuario la lea con calma); después, pesos de transporte de K+ (común a B
   y C); luego la pureza de las parejas de C.

Plan propuesto (1-dic): (1) MC ya, en paralelo: transporte de K+ por pesos (B y C), sistemático de producción en r y c,
7 GeV (23620), y en C pureza de parejas, resta explícita del fondo de uniones y denominador por intervalos de energía;
(2) pasada d01f que lo recoja (más hits mejorados y ficheros saltados por el pool); (3) datos de 6 GeV, después del
cierre; (4) congelar, abrir y decidir el alcance.

## Comentarios del usuario a la nota (1-dic, `technote/notes.tex`) y decisiones

- **C usa todos los pares K -> mu, sea cual sea su origen** (también pileup y fuera de la beam slice): la señal de C es la
  capa C entera; no hace falta calidad del haz.
- **El BDT no debería tratar C-not-B como fondo**: físicamente son mu de K; las capas se separan después (beam slice,
  calidad del haz, origen). Propuesta: reentrenar con señal = todos los signal muons y comprobar que B no cambia.
- Pileup: "debe tratarse como fondo" pasa a "por decidir": depende de si la instrumentación del haz en datos permite
  recuperarlo (si sí, volver a correr el MC con esa información).
- Definir "closure" en la nota (la medida en pseudo-datos coincide con su verdad dentro del error; los pulls comprueban
  el tamaño de los errores).
- Pendientes de forma: quitar la sección de completitud de la verdad guardada (histórica), la tabla 3 solo con los seis
  bloques, plot del momento antes de cualquier selección en 4.4/4.5, plot del par K -> mu al principio del capítulo 7,
  explicitar que los pesos de modelo usan la energía del proyectil que produce cada K (secundarias incluidas), y efecto
  del BDT sobre los mu reconstruidos como cascada.

**Decisión del usuario (1-dic, tarde): B como comparación datos/MC con el mismo procedimiento.** Cantidad comparada:
Y_reco = N_K (ajuste) / partículas del haz con calidad y clase pi reconstruida (K: con calidad), en datos y en el MC con
cada modelo (pesos del evento). Los sesgos de la selección se cancelan; quedan detector, composición del haz (4,6 % de
e/mu en la clase pi) y pileup/antes del TPC (5,7 %). El rendimiento corregido (K+ parados por pi+ que entra en el TPC)
queda como comprobación; el número con sentido fuera de la simulación completa es el de A. Pseudo-datos (d01e):
PD/MC = 1,003 +- 0,095; modelos tras la selección BERT +13,8 % (verdad +13,6), FTFP_BERT 11.2 -25,1 % (-20,0).
`measB_mock.C` con piCut = 1 (logs `measB_mock_d01e_reco_picut.log`, `_group.log`).

## Sistemáticos de B: esquema (2-dic, decisiones del usuario)

Punto de partida: B compara Y_reco = N_K / N_haz (clase pi con calidad) entre datos y MC con cada modelo de producción.
La producción de K+ (pesos de modelos) es lo que se pone a prueba; sistemático = lo que hace diferir datos y MC por otro
motivo. Cada uno con un método de medida (control en datos, datos externos o diferencia de modelos), nunca una variación
elegida a mano (crítica del usuario al +-20 % del transporte y a las variantes de `measB_syst`).
- De acuerdo (usuario): extracción de N_K (fondo, escala y resolución del mu), eficiencia de la selección, denominador
  (composición, espectro de momento, slice y calidad), mu de K que no son señal (pileup, antes del TPC), estadística del MC.
- **Transporte:** parámetro de ruido común a todos los modelos (las K nacen < 3 GeV: Bertini en todas las listas), así que
  no cambia la comparación entre modelos pero sí datos/MC (~1 % por 20 % de sigma_inel). Su tamaño no puede salir de la
  diferencia entre listas (comparten Bertini a esas energías): datos externos de K+ en núcleos (C, Si, Ca) y versiones de G4.
- **Eficiencia (usuario):** demostrar que es igual en datos y MC, cuantificar la diferencia, o hacer la medida
  independiente de la eficiencia. Opciones en estudio: mu de K del haz de K+ (pico a 236 MeV/c, PID del haz) como muestra de
  control de la eficiencia del BDT en datos frente a MC (descartado, abajo); mu cósmicos que paran para las variables del Michel; estabilidad de
  datos/MC frente al umbral del BDT; reentrenar con todos los mu de K como señal (comentario del usuario del 1-dic).
  **Descartado (usuario):** el haz de K+ como control: las K+ del haz a 6-7 GeV no se paran (las que paran vienen de un
  K+ -> K+ y pasan por la misma selección). Quedan: muestras de control por variable (mu cósmicos que paran: Michel, parada,
  escala del p de rango) y la estabilidad frente al umbral / ajuste en intervalos de la salida del BDT.
- **3 GeV como punto de control (decisión del usuario, 2-dic):** a 3 GeV todos los modelos coinciden (~3 %, Bertini);
  si datos y MC coinciden ahí, queda comprobado en datos todo lo que no es producción (eficiencia, detector, transporte,
  haz), y 6 y 7 GeV discriminan entre modelos. Forma: cociente doble (datos/MC a 6 o 7 GeV) / (datos/MC a 3 GeV), donde se
  cancela lo común a las dos energías. Hay que demostrar qué es común (espectro de las K seleccionadas, eficiencia por
  intervalo de momento de la K, beam slice, que depende del momento) o asignar la parte que no se cancela. Confirmar con
  el MC de 3 GeV que los modelos coinciden con nuestros pesos. Estadística a 3 GeV: señal ~0,5 x la de 6 GeV por pi+,
  ~284.000 disparos pi-like en 2018 (error parecido o algo mayor que a 7 GeV).
- **BDT nominal = el de todos los signal muons como señal (decisión del usuario, 2-dic):** `opt_bdt_all` (umbral 0,20) y
  gemelo `opt_bdt_all_h1` (0,21) dentro de la beam slice; `opt_bdt_allout{,_h1}` fuera. Mismo rendimiento que el de
  noviembre dentro (ROC 0,915/0,916) y definición físicamente correcta (C-not-B no es fondo; las capas se separan
  después). Sustituye a `opt_bdt_final{,_h1}` (0,19/0,20) en todas las macros de B y C a partir de ahora.

## Desblindeo (decisión del usuario, 4-dic-2026)

Blinding pragmático, para no perder el tiempo ("no estamos descubriendo el Higgs"): **se abre la ventana de p de rango de B
en datos en cuanto el BDT esté rehecho con carga corregida y validado datos/MC en las bandas laterales y en los cósmicos que
paran.** Sin lista larga ni etapas. Si no hay pico o el ajuste no funciona, se ve pronto y se actúa. Desde ese momento, cada
cambio a la selección o al ajuste se apunta en una línea (fecha, qué, por qué, efecto en el resultado), y si un cambio llega
después de ver el resultado se enseña el antes y el después. El riesgo a vigilar: la medida discrimina modelos (QGSP_BERT 10.6
frente a FTFP_BERT 11.2), no retocar hacia uno.
