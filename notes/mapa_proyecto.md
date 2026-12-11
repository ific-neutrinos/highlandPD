# Mapa conceptual del proyecto (11-dic-2026)

Qué queremos hacer, qué estamos haciendo y por qué. Cada nivel existe para servir al de arriba. Al lado, el estado.

```
OBJETIVO: artículo en PRD con las medidas A, B y C (producción y dispersión de K+ en argón, ProtoDUNE-SP)
│
├── A  multiplicidad de K+ por interacción inelástica de pi+ en el FV ........ después de B
├── B  K+ que paran en el volumen activo por pi+ (K+) que entra en el TPC .... LA PRIMERA (3, 6, 7 GeV)
└── C  dispersión hadrónica de K+ (elástica + quasi-elástica, theta > 20) ...... aparcada hasta desblindar B
    │
    │  Las tres cuentan K+ que paran. Una K+ que para se identifica por su desintegración:
    ▼
SEÑAL: mu+ de K+ -> mu+ nu en reposo (p de rango ~236 MeV/c, ventana a ciegas [210, 245])
    │
    │  Fondo grande (pi, p, cósmicos, e/gamma). Para separar la señal:
    ▼
SELECCIÓN: preselección + BDT (10 variables: inicio de la K, parada, Michel, geometría)
    │        BDT nominal d01j: opt_bdt_j_cal > 0,19 / gemelo _h1 > 0,16 (k-fold)
    │
    │  La eficiencia del BDT sale del MC. Para fiarnos de ella hay que VALIDAR EL BDT:
    ▼
VALIDACIÓN DEL BDT  (no es validar la selección de B: sin cortes del haz)  ................. EN CURSO
│   ¿Responde el BDT igual en datos y en MC? Muestras de control que el BDT ve como la señal:
│   ├── cósmicos que paran con T0 -> parada y Michel ..................... datos/MC 0,98-0,99 ✓
│   ├── protones secundarios que paran, limpios -> inicio (carga alta) .... 1,01-1,11 (errores 0,07-0,10)
│   ├── barrido del umbral ............................................... cósmicos planos; protones suben > 0,15
│   └── [futuro] mu y protones del haz de 1 GeV -> afinar el sistemático
│   Resultado: el sistemático del BDT = incertidumbre de eps(datos)/eps(MC) de la señal
│
│   Validando vimos que el dE/dx (y la carga) del MC no reproduce los datos
│   (protones: MC más alto a dE/dx alto, depende del ángulo; datos más anchos).
│   Las variables del BDT usan dE/dx y carga, así que:
▼
CORRECCIÓN DE LA CALORIMETRÍA  .............................................................. EN CURSO
│   ├── MC: dEdxMCCorrection (en carga: r_Q(Q, theta_XZ) medida con protones de 6 GeV, ancla MIP 1,00, smearing)
│   ├── datos: recombinación también en las trazas forzadas (cascadas) + carga en unidades del MC (x 0,978)
│   └── pasada d01j con todo esto; BDT reentrenado con ella
│
│   ¿Está bien hecha la corrección? (11-dic, cmp_corr_d01ij.C, candidato a candidato d01i -> d01j)
│   ├── se aplica donde debe (datos y MC, trazas y cascadas) ................ ✓
│   ├── MIP (cósmicos): datos/MC ~1,00 .................................... ✓
│   ├── cuerpo de los protones (trmean): 0,99 -> 1,02 ...................... ✓ (algo pasada)
│   ├── PICO DE BRAGG (dedx_stop, últimos 5 cm): MC aún alto (11,1 frente a 10,5) y más ancho que los datos .... ✗
│   ├── k_dedx: 1,04 -> 1,08 ............................................... ✗
│   └── ar_charge10_cal de datos x 0,984-0,990 (esperado 0,978) ............ ? por entender
│
│   Ojo: la fracción del BDT sobre el corte NO empeora con la corrección (sin corregir / macro / código:
│   iguales dentro de errores). El problema está en cómo quedan algunas variables, no (todavía) en el BDT.
▼
AHORA: entender el pico de Bragg hit a hit
    ├── volcado de protones del MC con la corrección (dump_stopping_hits.C, applyMCCorr) en FNAL
    ├── stopping_protons_angle.C: MPV y anchura por rango residual y theta_XZ, incluido rr < 5 cm
    ├── si la corrección falla ahí: arreglarla (rango de la tabla, smearing) y nueva pasada
    └── luego: 7 GeV, congelar la selección, DESBLINDAR B (decisión del usuario)
```

## Por qué en este orden

- **B primero:** es la medida más limpia (cuenta K+ que paran por partícula del haz) y la que más discrimina modelos
  (QGSP_BERT 10.6 frente a FTFP_BERT 11.2: -20 %; Bertini: +14 %). A y C reutilizan su selección.
- **Validar antes de desblindar:** una vez vistos los datos en la ventana de la señal no se puede tocar la selección
  sin sesgo. Todo lo que cambie la eficiencia (BDT, calorimetría) tiene que estar cerrado antes.
- **La corrección del dE/dx no es un fin:** solo importa en la medida en que cambia la respuesta del BDT. El objetivo es
  cubrir la diferencia datos/MC con un sistemático, no explicar su origen; pero la corrección tiene que hacer lo que dice
  (validarla), o el sistemático no sirve.

## Pendientes que NO son de este hilo

- Selección de B: déficit de las bandas a 300-400 MeV/c con el haz de pi tras el BDT (trazas 0,77 +- 0,06).
- Cascadas antes del BDT: +10-18 % en datos (igual en d01i y d01j).
- Volcado de cósmicos con T0 (ancla en carga): arreglar (`cand_savemode == 2`, sin corte de eje).
- 1 GeV: producción y modo de análisis para los mu del haz (fuera de `kPMax`).
