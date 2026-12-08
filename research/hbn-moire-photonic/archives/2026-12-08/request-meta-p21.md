# Solicitud de auditoría independiente — GENESIS hBN P0–P20
Carbon Quantum Lab · 8 diciembre 2026 · TRL 2

Sitio: https://diegoalonsok-png.github.io/carbon-quantum-lab/site/genesis-hbn-moire-photonic.html#meta-audit-p21
Repositorio: https://github.com/diegoalonsok-png/carbon-quantum-lab
Commit de consolidación: 3edf99c84f3348fd9babb89d23fbcbd647c750d4

## Prioridad
Evaluar si podemos trasladar estados cuánticos arbitrarios del procesador hBN a una memoria nuclear de diamante y corregirlos durante la transferencia. Codificar antes del traslado, verificar síndromes al recibir y recuperar; no copiar un estado desconocido. No hay interfaz híbrida demostrada, ni prototipo propio.

## Archivos que deben revisarse primero
- motors/hbn_p18/: circuitos completos, 105 casos.
- motors/hbn_p19/: memoria con corrección modular, 360 casos.
- motors/hbn_p20/: traslado con y sin codificación, 864 casos.
- PAPERS_DOI_P0_P20.md: literatura primaria y limitaciones de cada precedente.
- logs/ y recheck_p19_p20.json: registros originales y nueva comprobación.
- INFORME.md y run_status.json: revalidación anterior de P1–P18, 19/19 scripts. P0 documental, no una ejecución separada.

P19-M: T1=100 s y T2=1 s hipotéticos; a 1 s, Favg 96.001% codificada vs 78.191% sin código (recuperación final ideal). A 1,1 ms la corrección puede perjudicar.
P20: 44 us totales, enlace Favg=.99 por dirección, T1=T2=1 s asumidos, tres caminos paralelos, 1 us por dirección, 10 us por codec, 5 us por comprobación, error síndrome .001 y pcheck .0001; sin ruido triple-Z común. Fidelidades promedio de canal sin/con codificación previa: ruido mixto 98.018/95.979%; 90% de fase 98.025/99.119%; 99% de fase 98.028/99.636%; solo fase 98.028/99.694%. No es fidelidad experimental ni resultado de un algoritmo completo.

## Preguntas concretas
1. Ejecutar los motores P19 y P20; declarar qué archivos se pudieron inspeccionar y ejecutar. Contrastar con CSV y JSON, no solo con el resumen.
2. Auditar Choi, CPTP, negatividad, decodificación XOR, error de síndrome y overhead físico. Revisar errores correlacionados y de todos los tipos.
3. Diseñar una interfaz física hBN–diamante a 300 K: Hamiltoniano, geometría, tensor hiperfino, desintonía, acoplamiento, pérdidas y tiempos. Comparar acoplamiento dipolar y transducción óptica. No asumir un SWAP ideal.
4. Evaluar tres caminos cuánticos paralelos frente a una transferencia secuencial con memoria auxiliar; incluir leakage, erasures y éxito heraldado/incondicional.
5. Proponer códigos para ruido general o sesgado, y determinar cuándo corregir durante el transporte compensa el coste de las operaciones auxiliares.
6. Proponer P21 reproducible en Python/PyTorch, con tomografía de proceso para entradas arbitrarias y prueba extremo a extremo de los circuitos P18, incluyendo control sin memoria, memoria local y diamante; comparar iguales tareas y tiempos.
7. Justificar cada paso con papers primarios, DOI y laboratorio. Distinguir QEC de baja temperatura de memoria protegida a 300 K y no inferir que su combinación ya se haya demostrado. Willow es una referencia temporal, no una simulación de su arquitectura.
8. Evaluar límites físicos, incertidumbre, criterios falsables M0–M4 y próximos experimentos. Mantener TRL 2. No usar 99% Bell como umbral universal de QEC.
