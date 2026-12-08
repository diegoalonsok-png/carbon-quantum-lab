# CARBON QUANTUM LAB — GENESIS R31–R36
## Expediente para evaluación independiente de Meta AI y Google Gemini
8 diciembre 2026 · **MODEL ONLY / TRL 2 · Especulación científica**

### Hipótesis y objetivo
Dos centros NV⁻ electrónicos independientes en diamante CVD monocristalino enriquecido en ¹²C, a 300 K. El ordenador clásico prepara una instrucción, ejecuta un bloque cuántico breve mediante microondas moduladas I/Q, inicia la conversión óptica del estado a carga y detecta el resultado. Un decodificador probabilístico guarda los bits, conteos y confianza en memoria clásica externa. Se reinicializa el registro antes de otra ejecución independiente. No se copia un estado cuántico desconocido ni se mantiene coherencia después de medirlo. Los dos NV sin codificar son dos cúbits físicos; un DFS del par solo protege un cúbit lógico. La geometría especular y la modulación moiré siguen siendo hipótesis no medidas.

### Evolución y evidencias del archivo
| Revisión | Resultado modelado | Alcance |
|---|---|---|
| R31 | CZ: 99,36 % Favg, 0,615 µs a 4 nm | Puerta aislada, corrección de fase ideal, dos espines S=1. |
| R32 | 81,16 % Favg mínimo en 50 puertas I/Q optimizadas; lectura 73,07 % | Secuencias de proceso y de lectura distintas; comparación con rectangular 21,20 % Favg. |
| R33 | Bloque de entrelazamiento 1,215 µs, Favg 98,80 %; lectura conjunta mínima 88,98 % | Circuito corto; no equivale a 50 puertas ni a universalidad. |
| R34 | MAP SCC proxy 89,01 % frente a umbral 80,55 %; SCC objetivo 96,78 % | Lectura óptica efectiva; 12.000 registros de conteos simulados guardados en SQLite real. |
| R35 | 0 discrepancias del decodificador al reabrir los 12.000 registros | Auditoría de integridad digital, no física. |
| R36 | 20.223 filas, 321 resúmenes, 107 modelos de lectura | Tres variantes, perturbaciones y casos comunes. |

### R36: condiciones exactas de comparación
Distancia 4 nm, separación de frecuencia 50 MHz, T1=6 ms, Tphi=100 µs según convención R32, c=0,9 supuesto, preparación independiente con p0=0,99 por NV. Nueve combinaciones de error diferencial −5/0/+5 kHz y amplitud −0,5/0/+0,5 %. Cuatro circuitos de salida determinista (bloque Bell y su inverso más preparación de salida), tres circuitos de análisis Bell en X/Y/Z en disparos separados, tres modos de retención (inmediata, libre 10 µs, eco finito 10 µs). Se contabiliza fuga como fallo, sin postselección; el decodificador desconoce el resultado esperado. Las cifras de lectura son mínimos de recuperación conjunta 00/01/10/11, no fidelidades de proceso ni prueba de entrelazamiento en un disparo.

| Variante | Parámetros ópticos hipotéticos | Lectura conjunta mínima | Tiempo parcial máximo |
|---|---|---:|---:|
| A fluorescencia baja | 0,05/0,035 fotones, 0,25 µs | 25,1053 % | 3,480 µs |
| A mejor ensayada | 2/1,4 fotones, 0,25 µs | 34,4192 % | 3,480 µs |
| B SCC referencia | error de conversión 8 %, captura 10 µs, adquisición 500 µs | 81,1181 % | 513,230 µs |
| B SCC optimista | error 0,5 %, captura 2 µs, adquisición 500 µs | 94,7180 % | 505,230 µs |
| C nuclear referencia | 2 núcleos auxiliares, 5 lecturas, error mapeo 2 %, lectura 10 %, flip 0,1 %, captura 10 µs | 89,9854 % | 113,230 µs |
| C mejor ensayada | 9 lecturas, mapeo 0,5 %, lectura 10 %, flip 0,1 %, captura 2 µs | 93,9146 % | 185,230 µs |

La opción B usa 2 espines electrónicos en el modelo; C agrega dos núcleos activos. B es la candidata de menor complejidad en el modelo, no una superioridad experimental. La lectura B de referencia es inferior a C de referencia. Tiempo parcial excluye preparación/reinicio, controlador y almacenamiento. Los tiempos incluyen la exposición antes de proyectar el espín y adquisición posterior. C no tiene Hamiltoniano nuclear explícito; canales ópticos independientes y captura paralela supuestos, no demostrados a 4 nm. La física de ionización, carga y diafonía no está simulada microscópicamente. El detector ideal tras 2 µs para B tiene mínimo 95,6596 %, por lo que mejorar solamente el detector no alcanza 99 %. Fidelidad mínima de estado Bell antes de análisis: inmediata 96,8452 %, espera libre 70,4408 %, eco 82,4535 %. La traza máxima registrada es 3,38e−11, mínimo autovalor registrado 2,54e−5 y diferencia SciPy/PyTorch de un caso 1,83e−11; no validación independiente de la física.

### Preguntas para una auditoría crítica (no solicitar aprobación automática)
1. ¿Es correcto el Hamiltoniano de dos NV S=1, la convención del tensor dipolar y las tasas Lindblad? Revisar hiperfino, aproximación secular, fuga, ruido coloreado y dependencia de frecuencia. ¿Qué datos experimentales faltan para calibrarlo a 300 K?
2. ¿Pueden coexistir a 4 nm el acoplamiento, la separación espectral de 50 MHz, los pulsos I/Q finitos y la lectura individual de ambos centros? Proponer un mecanismo cuantitativo o indicar incompatibilidad.
3. ¿Los circuitos de retorno Bell y su inverso pueden ocultar errores coherentes? Proponer secuencias independientes aleatorias, tomografía de proceso de dos cúbits y certificación Bell con medidas X/Y/Z. No usar la respuesta esperada como información del decodificador.
4. ¿Es físicamente defendible la conversión SCC con 0,5 % de error, 2 µs y medias de 16/0,05 fotones a 300 K? Separar fidelidad de espín a carga de detección de carga; incorporar ionización vecina, carga fluctuante y matriz de confusión conjunta 4×4 con histogramas experimentales.
5. ¿Qué ventaja aporta el pulso de microondas previo a leer, a igual tiempo total? Separar error coherente compensable de pérdida irreversible. ¿Cuándo es preferible la captura inmediata? RF solo si hay control nuclear pertinente.
6. ¿Es viable la variante nuclear C con mapeo y lecturas finitas, sin perder la coherencia antes de transferir el resultado? Comparar latencia, recursos y errores con B.
7. ¿Qué presupuesto de errores y tiempos realista permitiría acercarse al 99 % de lectura conjunta en una ejecución, sin postselección ni repetición del programa? Si no es defendible, proponer umbral experimental intermedio, no cambiar retrospectivamente el objetivo.
8. ¿Qué experimento mínimo demostraría una operación entre dos cúbits independientes, preparación, lectura de ambos bits, reinicio y siguiente ejecución a 300 K? Exigir intervalos de confianza y reportar tiempo total PC–PC, no solo tiempo de puerta.
9. Identificar errores de código concretos y líneas, proponer modificaciones comprobables en Python/PyTorch. Separar hechos publicados, cálculos, supuestos y estimaciones. Devolver dictamen y plan de acción priorizado, con DOI/enlaces verificables y temperatura real de cada antecedente. No inventar probabilidades de éxito ni afirmar ventaja cuántica.

### Criterio de falsación y plan
R37: reproducir R36 y auditar Hamiltoniano/pulsos con secuencias de prueba nuevas; reducir preparación y error de cálculo antes de optimizar la óptica. R38: simular SCC conjunta dependiente del tiempo, con diafonía óptica y de carga; comparar A/B/C con histogramas y parámetros medidos, no solo mejores parámetros libres. R39: protocolo de captura y reinicio con latencia total y almacenamiento clásico, incertidumbre y fallos incluidos. R40: experimento de dos NV a 300 K con medidas de proceso y lectura independientes. Meta aspiracional ≥99 % de lectura conjunta en un disparo para el bloque de prueba especificado, no criterio ya alcanzado. No escalar ni afirmar dispositivo funcional si falla la unidad mínima.

### Referencias para verificar
- Dolde et al., *Nature Physics* 9 (2013), DOI 10.1038/nphys2545.
- Dolde et al., *Nature Communications* 5 (2014), DOI 10.1038/ncomms4371.
- Shields et al., *Physical Review Letters* 114, 136402 (2015), DOI 10.1103/PhysRevLett.114.136402 (SCC a temperatura ambiente).
- Neumann et al., *Science* 329 (2010), PMID 20595582 (lectura nuclear proyectiva a temperatura ambiente).
- Zhang et al., *Nature Communications* 12, 1529 (2021), DOI 10.1038/s41467-021-21781-5: el 95,4 % citado corresponde a 8 K, no 300 K. Verificar contexto exacto antes de comparar.

### Reproducción
Descomprimir GENESIS_R36_comparativo.zip en una carpeta y ejecutar `python genesis_r36.py` con NumPy, SciPy y PyTorch. Contiene motores R32, pulsos, resultados completos, resumen, registro y manifiesto SHA-256. El paquete R31–R35 conserva los cuatro ZIP originales y el auditor R35; extraerlos en una carpeta y ejecutar `python r35/genesis_r35_audit.py --archives .` para comprobar los 12.000 registros. Los archivos de R31–R36 son simulaciones y datos generados, no mediciones. La revisión por otras IA no sustituye evaluación experimental ni revisión por pares.