# Auditoría Meta — GENESIS hBN P0–P20
8 diciembre 2026. Carbon Quantum Lab. TRL 2. Sin dispositivo fabricado ni interfaz híbrida medida.
Prioridad P21: ¿es viable transferir y corregir un estado cuántico desde hBN hacia una memoria nuclear de diamante, a 300 K?

## Archivos prioritarios
- validation/hbn_p18.py, hbn_p18_results.csv: circuito de dos cúbits (105 escenarios).
- validation/hbn_p19_memory.py, hbn_p19_memory_results.csv/.json: memoria y corrección modular (360 escenarios).
- validation/hbn_p20_transfer.py, hbn_p20_transfer_results.csv/.json: transferencia codificada (864 escenarios).
- research/hbn-moire-photonic/papers-doi-p0-p19.md: bibliografía hasta P20, precedentes independientes, no colaboraciones.
- Paquete ZIP: fuentes originales, JSON originales, CSV, logs y sumas SHA256. JSON de P19/P20 en GitHub exportados del CSV; ZIP contiene los originales.

## Reproducción
La revalidación previa P1–P18 completó 19/19 scripts (P14 paralelo, dos scripts P17). P0 es antecedente documental. Nueva ejecución independiente de P19 y P20 en PyTorch 2.10 CPU: ambos status 0, 360 y 864 filas, diferencia numérica máxima CSV 0, igualdad de JSON. No es una medición física ni una nueva corrida conjunta P0–P20.
P20: T1=T2=1 s supuestos para memoria de diamante, enlace de Favg=.99 por dirección, tres caminos físicos paralelos, latencia 1 us por dirección, codificación/decodificación 10 us cada una, comprobaciones 5 us, error de bit de síndrome .001, pcheck=.0001, 44 us totales. Sin ruido triple-Z común. Favg sin codificación/antes de traslado: ruido mixto 98.018/95.979%, 90% fase 98.025/99.119%, 99% fase 98.028/99.636%, 100% fase 98.028/99.694%. No confundir fidelidad media de canal, Bell y éxito de algoritmo. Con ruido general puede empeorar. No duplicar estado desconocido.
P19-M: T1=100 s y T2=1 s efectivos, hipótesis, no medición; a 1 s Favg codificada 96.001% vs 78.191% sin código, recuperación final ideal. A 1.1 ms la corrección puede perjudicar. T1=T2=1 s no da la misma ventaja.

## Preguntas al revisor
1. Ejecutar P19/P20 y comparar salidas. Indicar qué archivos realmente se pudieron leer y ejecutar.
2. Auditar decodificación, síndromes XOR, CPTP, Choi, negatividad y ruido correlacionado. Verificar contabilidad del tiempo, overhead de ancillas, codificación, lectura, reset, éxito condicional vs incondicional.
3. Proponer una interfaz física a 300 K: acoplamiento dipolar directo, transducción óptica u otra opción. Especificar Hamiltoniano, tensor g e hiperfino, geometría, desintonía, acoplamiento, tasas de pérdida y tiempos. No presuponer Aeff ni un SWAP rápido sin calibrar.
4. Evaluar si pueden implementarse tres caminos físicos o transferencia secuencial con memoria auxiliar. Comparar recursos, latencia, ruido de fase, X/Y/Z, erasure y leakage. Considerar protocolo heraldado y fallos.
5. Proponer corrector para ruido general y sesgado; medir cuándo el coste de las comprobaciones supera el beneficio. No usar 99% de Bell como umbral universal.
6. Diseñar P21 con simulación reproducible, prueba de transferencia de estados arbitrarios (Choi/Favg), y prueba extremo a extremo con Grover, Deutsch–Jozsa y circuitos espejo P18; misma tarea y mismo tiempo.
7. Referenciar literatura primaria experimental con DOI y laboratorio, distinguir precedentes en diamante a temperatura ambiente, QEC a baja temperatura e interfaz hBN–diamante aún hipotética. No confundir reloj de Willow con profundidad de un circuito.
8. Enumerar criterios falsables y requisitos M0–M4, parámetros medidos vs supuestos, errores que faltan, estimaciones de incertidumbre y próximos experimentos mínimos. Mantener TRL 2.
