# Posibilidades e investigaciones de materiales para un chip cuántico

**Carbon Quantum Lab — C7-GENESIS / C7-IDEAL / C7-ANGLE / C7-RT**  
Diego A. Kurilo · Registro de continuidad · 5 de diciembre de 2026  
**MODEL / HYPOTHESES ONLY · TRL 2 · 0 dispositivos C7 fabricados o medidos**

## 1. Instrucción para continuar en un chat nuevo

Leer este archivo antes de proponer cambios. Recuperar la rama y los motores de GitHub indicados al final y verificar su estado actual. Continuar desde los resultados existentes, no empezar de cero. La prioridad es el diseño inverso de un material para un procesador cuántico de estado sólido a temperatura ambiente (300 K), y un sensor como línea separada. El objetivo es investigar la geometría ideal del defecto, su orientación y entorno nuclear antes de decidir la composición química. No publicar ilustraciones decorativas, no modificar Zenodo, DOI, históricos, errata ni accesos restringidos. No contratar servicios pagos. No afirmar resultados de cálculos que no se hayan ejecutado.

## 2. Hipótesis original y decisión de diseño

La idea de Diego es colocar primero sobre la mesa todos los números físicos necesarios para el cúbit ideal (electrónico, nuclear o fotónico), incluyendo su alejamiento o separación, ángulos, simetría, frecuencias, coherencia y propiedades operativas, y después encontrar o inventar el material que satisfaga esos requisitos. No limitar el diseño a un material existente ni imponer al diamante una geometría arbitraria.

La unidad funcional sería un defecto cristalográfico diseñado: especie y carga definidas; posición y orientación reproducibles; átomos vecinos e isótopos seleccionados; tensores hiperfinos y de espín adecuados. Una pequeña ruptura controlada de simetría puede ser una variable de búsqueda, no una ventaja demostrada. No se pretende una distribución aleatoria de defectos. La repetición periódica del motivo funcional es una posibilidad posterior, condicionada a que no introduzca acoplamientos perjudiciales.

Distinguir tres funciones: electrón para procesamiento, núcleos para memoria y fotones para comunicación/lectura. No exigir que todas se realicen en el mismo material. El procesador y el sensor tienen que optimizarse por separado; el enlace fotónico no debe presentarse como viable a 300 K sin evidencia específica.

## 3. Especificaciones iniciales: objetivos, no resultados

| Variable | Objetivo o intervalo de exploración |
|---|---|
| Temperatura del registro y sensor | 300 K, sin criogenia |
| Espín electrónico | S = 1/2 o 1, comparar ambos |
| Memorias nucleares | 2–4, preferentemente I = 1/2 |
| T1 electrónico | explorar 5–10 ms o más |
| T2 electrónico | ≥1 ms bajo protocolo de desacoplamiento especificado |
| T2 nuclear | ≥1 s como aspiración, con protocolo definido |
| Fidelidad puerta individual | ≥99,9 % como objetivo, no como resultado |
| Fidelidad puerta doble | ≥99 % como objetivo |
| Fuga | ≤0,1 % |
| Hiperfina | explorar desde 0,1 hasta 80 MHz; no asumir que más es mejor |
| Rabi electrónico | 1–5 MHz como intervalo inicial |
| Rabi nuclear | 0,05–1 MHz como intervalo inicial sujeto a campo realizable |
| Separación espectral | explorar ≥10 MHz cuando sea compatible con controles |
| Separación entre defectos electrónicos | inicialmente 4–12 nm para pares activos; estudiar 20–30 nm para aislamiento |
| Distancia defecto-núcleo | explorar 1,5–8 Å solo como dominio geométrico preliminar |
| Distancia entre núcleos | explorar 2–10 Å, sujeto a posiciones cristalográficas reales |
| Banda prohibida | amplia, preferentemente >3 eV como criterio preliminar, no requisito universal |
| Lectura | inicialización, contraste, colección y errores SPAM cuantificados |
| Estabilidad | carga, estructura, fonones, presión ambiente, fabricabilidad |

Los objetivos anteriores no deben introducirse como propiedades medidas de un material. Las métricas de coherencia Hahn, Ramsey y desacoplamiento no son intercambiables. No optimizar para fabricar artificialmente una cifra predeterminada.

## 4. Geometría C7-ANGLE

- 109,4712°: ángulo tetraédrico ideal entre enlaces sp3.
- 54,7356°: ángulo mágico para el término dipolar secular de espines paralelos en condiciones apropiadas; no es un ángulo óptimo universal del defecto.
- 70,5288°: ángulo agudo suplementario del tetraédrico.
- 45°: ángulo entre [100] y [110].
- Explorar orientación del campo magnético respecto del eje del defecto, orientación mutua de defectos, vector de separación, enlaces y posiciones nucleares como variables diferentes.

Referencia de espines puntuales con g próximo a 2: J/h [MHz] = 52,07(1 − 3 cos²θ)/r³, r en nm. Para ejes paralelos y θ=0°, |J/h|≈246,85 kHz a 7,5 nm, y tCZ≈2,03 µs si el Hamiltoniano condicional es H/h=J_f ZZ/4, con J_f en MHz. A θ mágico el término se anula; no usarlo dentro de una pareja activa que requiere ese acoplamiento. El tensor completo y la proyección sobre los estados vestidos pueden modificar estos resultados.

Familias a investigar: tetraédrica, trigonal/axial y simetría local deliberadamente perturbada. Relajar estructuras antes de imponer distorsiones, calcular su costo energético y verificar estabilidad. No confundir orientación del campo externo, ángulo de enlace y ángulo dipolar.

## 5. Materiales candidatos y rutas de síntesis

| Candidato | Función y fundamento | Incertidumbre principal |
|---|---|---|
| Diamante CVD monocristalino / NV | Referencia experimental a 300 K; 15N y 13C como memorias | Posición de defectos, carga, ruido y selección de sitios nucleares |
| Diamante HPHT ultrapuro | Sustrato alternativo | Pureza, calidad isotópica y coherencia a caracterizar |
| 4H-SiC / PL6 | Comparador de registros electrón-núcleo a temperatura ambiente; 29Si y 13C según sitio | Tensores, protocolos comparables y rendimiento de fabricación |
| GeV en diamante | Centro de grupo IV de vacancia dividida; interfaz óptica y memorias cercanas | Resultados criogénicos no extrapolables a 300 K |
| SiV y SnV en diamante | Centros de grupo IV, simetría y control de deformación | Fonones, coherencia y lectura a 300 K |
| Germanio cristalino | Red tipo diamante, espín de huecos o defectos como alternativas | Brecha estrecha y ausencia de registro equivalente demostrado aquí a 300 K |
| GeS2 y otros calcogenuros de Ge | Exploración de defectos de espín | Identidad de defecto, reproducibilidad, hiperfina y memoria |
| Aerogel de carbono convertido en nanodiamante | Precursor poroso para síntesis HPHT; investigar dopantes N, Si y Ge | Límites de grano, ruido de superficie, posición aleatoria, pureza y pérdida de coherencia |
| Aerogel de sílice SiO2 | Posible soporte mecánico/fotónico o compuesto con nanocristales | Amorfo, dispersión óptica, humedad, OH y ruido de superficie |
| AEROSIL (sílice pirogénica) | Polvo de SiO2, posible aditivo o soporte, distinto del aerogel monolítico | Agregación, contaminación y defectos superficiales |
| Nitruro de boro cúbico, AlN, GaN | Anfitriones alternativos de banda amplia | Identidad, estabilidad y control de defectos |
| Material C7-ANGLE nuevo | Unidad de defecto diseñada con coordinación y ángulos seleccionados | Composición, estabilidad, síntesis y propiedades aún desconocidas |

Diego conoce físicamente tanto AEROSIL como aerogel de sílice. No confundirlos. La sílice no se convierte directamente en diamante: no contiene una red de carbono. El aerogel de carbono sí es un precursor a investigar; antecedentes de síntesis HPHT de aerogeles de nanodiamante no prueban calidad cuántica ni posicionamiento preciso. Las condiciones extremas requieren instalaciones especializadas. La ruta CVD es la referencia preferida para controlar calidad cristalina e isótopos, sin garantizar colocación atómica exacta.

## 6. Motores y metodología de investigación

C7-GENESIS / MATERIAL-DISCOVERY: enumerar estructuras, defectos y composiciones; C7-GEOMETRY / ANGLE: geometrías y orientaciones; C7-DFT: relajación, estabilidad, energías de formación, estados de carga, niveles electrónicos, densidad de espín, tensor g, hiperfina y desdoblamiento; C7-PHONON: estabilidad vibracional y acoplamiento espín-fonón; C7-RT-SPIN12 y SPIN36: Hamiltonianos completos, seguimiento adiabático y espectros; C7-TORCH/GRAPE: control MW/RF finito con límites físicos; C7-LINDBLAD: ruido y disipación a 300 K; C7-READOUT: inicialización, lectura y SPAM; C7-SENSOR: sensibilidad vectorial; C7-FAB: tolerancias, rendimiento y manufactura; C7-VALIDATOR: reproducción independiente y pruebas.

Optimizar mediante frentes de Pareto y restricciones duras de estabilidad, carga, direccionabilidad y fabricabilidad. Normalizar cualquier función de coste que combine unidades. No asignar puntuaciones favorables a materiales cuyas propiedades sean desconocidas. Usar DFT y cálculos de fonones para evaluar materiales nuevos; PyTorch no sustituye primeros principios. Guardar estructuras CIF, parámetros, scripts, versiones de dependencias, semillas, JSON, logs y resultados negativos. No simular un tensor hiperfino inexistente como si fuese medido.

## 7. Estado de partida y advertencias de reproducibilidad

C7-H v0.10 SPIN36+DRAG: resultado negativo suministrado, fidelidad X 0,29139 sin DRAG y 0,28893 con DRAG; supervivencia coherente 0,9999983, fuga 1,74e-6, solapamiento mínimo 0,5114. La puerta X no está validada. Supervivencia no equivale a fidelidad. Pendientes: seguimiento adiabático continuo, base nuclear vestida, pulsos multifrecuencia, Lindblad dinámico y robustez con calibración fija.

C7-RT SPIN12: un NV S=1, 15N y 13C I=1/2, dimensión 12. Parámetros de referencia: D=2870 MHz, gamma_e=28,024 MHz/mT; gamma_15N=-0,004316 y gamma_13C=0,010705 MHz/mT; tensor 15N de referencia diag(3,65;3,65;3,03) MHz. Campo supuesto 2 mT axial. Tensor de 13C sin parametrizar: no demuestra una memoria direccionable. Verificar signos y convenciones frente a publicaciones. La rama contiene código, pruebas y archivos de resultados; ejecutar nuevamente desde el código exacto y comprobar los logs antes de aceptar cifras, pues la existencia de archivos no constituye evidencia independiente de ejecución.

Sensor v0.9: cuatro orientaciones NV aisladas, campo de sesgo [1,761;0,880;0,352] mT, separación mínima reportada 10,89 MHz, condición del Jacobiano 1,004 y sensibilidad vectorial modelada 2407 nT/√Hz bajo lectura paralela ideal. No es sensibilidad medida. El presupuesto fotónico v0.9 corresponde a un régimen criogénico y no valida un enlace a 300 K.

## 8. Próxima iteración concreta

1. Recuperar y comprobar los archivos existentes de GitHub y el estado de las tareas programadas; no duplicar motores.
2. Crear un registro de candidatos con procedencia de cada parámetro: PUBLISHED_MEASURED, PUBLISHED_CALCULATED, INPUT_ASSUMPTION, SIMULATED_C7 o UNKNOWN.
3. Definir las propiedades objetivo y restricciones por separado para sensor, registro electrónico-nuclear y enlace fotónico.
4. Generar geometrías cristalográficas reales de diamante NV, GeV, 4H-SiC PL6 y candidatos Ge; identificar sitios nucleares y orientación. Incorporar aerogel como ruta comparativa de material compuesto, no como sustituto automático del monocristal.
5. Seleccionar tensores hiperfinos publicados o calculados con método trazable y ejecutar SPIN12; validar mediante implementación independiente SciPy y comprobar convergencia, fugas y fidelidad frente a la puerta objetivo.
6. Evaluar estabilidad y viabilidad del material hipotético mediante primeros principios antes de sugerir fabricación.
7. Conservar históricos y publicar solamente resultados reproducibles rotulados MODEL ONLY. No usar imágenes decorativas; únicamente figuras académicas con coordenadas, ejes, unidades y leyendas.

## 9. Repositorio y archivos de continuidad

Repositorio: https://github.com/diegoalonsok-png/carbon-quantum-lab

Sitio: https://diegoalonsok-png.github.io/carbon-quantum-lab/site/index.html

Rama de investigación: research/c7-rt-spin12-300k-20261206

Proyecto materiales (verificado en el turno anterior): https://github.com/diegoalonsok-png/carbon-quantum-lab/tree/research/c7-rt-spin12-300k-20261206/site/c7-speculation/material-possibilities

Archivos: README.md, candidate_matrix.csv (10 filas de candidatos), C7-ANGLE_geometry_hypothesis.md.

Último commit confirmado del proyecto de materiales: 75df554ca057a7be5cbf08047f651f44856073ad.

Motores C7-RT: https://github.com/diegoalonsok-png/carbon-quantum-lab/tree/research/c7-rt-spin12-300k-20261206/site/c7-speculation/C7-RT

Tarea programada existente: C7-RT optimización a temperatura ambiente. Verificar estado y resultados actuales; una tarea programada no equivale a ejecución continua de Python.

No se realizó nueva verificación bibliográfica, simulación ni modificación de GitHub al preparar este documento de continuidad. Las referencias experimentales mencionadas en el diálogo deben cotejarse con las publicaciones originales antes de su uso académico. No se ha confirmado despliegue público de la nueva carpeta de materiales. Este documento es un registro de trabajo, no un artículo científico ni un nuevo DOI.

## Alpha 03.3 unified audit (2026-12-06)
Actual run in C7_unified_033, archive C7_Alpha033_unified.zip. Meta track_fixed reproduced NV split 0.517786 Hz and PL6 split 8.999757 kHz; Google larger splits not reproduced under same inputs. unified.py compares active d=4 and logical d=8 leakage-aware average fidelity in interaction picture, controlled -iX target, two steps 0.25 and 0.125 ns. See results.json and run.log. No Lindblad yet; cross-sample PL6, hypothetical second nuclei, J=0, no phase compensation. Not published to GitHub.

## Alpha 03.4 TORCH-OPT-01 (2026-12-06)
Executed six coherent cases, 8 Adam starts x180 iterations each plus BFGS, post-gate three ideal logical Z rotations. B0=20mT, T cap 25us. NV best sin2 2mT 20.560896us Favg 0.9999788183; PL6 best sin2 0.5mT 1.183678us Favg 0.9998438791. Fixed-phase half-step validation 0.9999787945 and 0.9998439086 respectively. Three sanity tests passed. Package C7_Alpha034_TORCH_OPT.zip, source C7_Alpha034/phase_opt.py, validate.py, JSON and logs. No physical implementation of logical Z, no Lindblad/noise, J=0, hypothetical second nuclei and cross-sample PL6. No waveform optimization yet, no material winner. Not uploaded to GitHub. Next: full logical channel with dissipative rates as sensitivity assumptions; validate physical local phase control.

### Alpha 03.4s — auditoría dinámica de signo A1
Ejecutado `C7_sign_audit/sign_audit.py`, seis propagaciones. NV +/− retuned Favg 0.9999788183/0.9999638026; PL6 +/− 0.9998438791/0.9998669520. Con calibración positiva fija sobre signo negativo, Favg NV 0.3317077983 y PL6 0.3332983928. Portadoras negativas 3.1192276005 y 61.6102593021 MHz; PL6 difiere de Meta (~3.904 kHz). Signo físico no determinado. Sin Lindblad, fase local ideal, J=0, segundo núcleo hipotético, PL6 cruzado, sin refinamiento nuevo. MODEL ONLY TRL2.

### Alpha 03.4s — contraauditoría Google ejecutada
Código extraído del informe Google y ejecutado en `C7_034s_google_check/google.py`. Resultados en `results.json`: PL6 negativo E=6.95: 61.61025930206256 MHz; E=0: 61.61474457154111 MHz; cambio 4.48526947855 kHz (no 3.904). Refinamiento signo negativo NV delta 3.91608e-8, PL6 3.95329e-8. J longitudinal 1 kHz: NV Favg 0.9991745650435873, PL6 0.9998337888313511. Base vestida y referencia libre recalculadas con J, no robustez ciega. El valor 1/3 corresponde a identidad vs puerta condicional, no piso aleatorio. Sin Lindblad ni eco ejecutados; sin cambios GitHub. Paquete C7_034s_google_check.zip. MODEL ONLY TRL2.

## Alpha 03.5 — canal abierto secular (ejecutado)
64 operadores lógicos, Hamiltoniano 12D, 300 K, correcciones Z fijas. Favg NV+/− 0.9571157754 / 0.9482147053; PL6+/− 0.8611992621 / 0.8530501996. Tasas fenomenológicas cruzadas/supuestas, no calibración de T1 spin-1 o T2 de puerta; Tphi usados como proxies. J=0, sin T1 nuclear. Refinamiento del bloque disipativo 32→16 pasos, no del dt unitario. Meta confirma procedencia incorrecta del antiguo validate.py (pendiente reparación); discrepancia espectral PL6 negativa resuelta por ramas 61.614163124 y 61.606355480 MHz. Paquete C7_Alpha035_LINDBLAD.zip. No publicación GitHub, MODEL ONLY TRL2.

## Alpha 03.6 — Google contra-audit / sensitivity
Executed five full 64-operator channels PL6+, same nominal RF/phase: baseline 0.8611992621200604; Tphi_e=100us 0.9505569920278586; Tphi_e infinite 0.9554562342634844; Tphi_e=100us with both nuclear dephasing disabled 0.9891093563353507; relaxation only 0.9942352598360608. These are hypothetical secular-bath ablations, not echo simulations. Next: explicit conditional echo in slow-noise model, retain Markovian bath, calibrate three-level relaxation and verify time-step convergence. MODEL ONLY TRL2 zero devices.

## Alpha 03.7 — 6 diciembre 2026
Ensayo lógico ideal ejecutado: 12 casos, cuadratura Gauss-Hermite y fórmula analítica. NV 55.5556→97.7176%, PL6 55.6014→89.9547% con eco ideal. Sin relajación, fuga, ruido nuclear ni MW finitas. No extrapolar a dispositivo. Próximo: canal 12D con pulsos explícitos y ruido correlacionado.