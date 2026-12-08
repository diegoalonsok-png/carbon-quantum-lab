# Revalidación GENESIS hBN P1–P18
8 diciembre 2026 · Python / PyTorch 2.10 CPU · TRL 2

- 19 ejecuciones exitosas de 19 scripts: P1–P18 (P17 tiene dos scripts), P14 usando la variante paralela completa. P0 no se volvió a ejecutar por separado; se incluye como antecedente documental.
- P14: 54 checkpoints, 256 trayectorias por configuración, 1/10/100/1000 ciclos, más refinamientos. P18: 105 escenarios, Choi CP/TP, objetivos ideales, seis refinamientos. Los CSV de ambos coincidieron byte a byte; sus JSON solo cambiaron tiempos de ejecución.
- 26 de 28 archivos CSV/JSON comparados son byte-idénticos; esto incluye cuatro artefactos copiados que no se regeneraron (entrada P10, recheck P14 histórico, CSV/JSON del ensayo corto paralelo). Por tanto son 22 archivos regenerados idénticos y 2 JSON regenerados con solo cambios de tiempo. Ver output_hashes.json.
- Se conservaron parámetros de cada etapa. La inclusión de P18 y P14 completo actualiza la suite, no supone recalibración universal a parámetros físicos medidos.

| P18 | Éxito con lectura supuesta 1% por bit |
|---|---:|
| Grover sin pausa | 94,7285% |
| Deutsch–Jozsa balanceado | 96,5258% |
| Deutsch–Jozsa constante | 98,0928% |
| Espejo 10 capas | 81,5655% |
| Espejo 40 capas | 39,3399% |
| Espejo 100 capas | 33,3383% |
| Grover, 44 µs pausa, memoria local | 72,0174% |
| Grover, 44 µs pausa, diamante hipotético F acceso=.995 | 91,9761% |

No es un hardware cuántico ni validación del enlace hBN–diamante. T2e 38 µs durante las puertas es hipótesis motivada por DD, no medida en puertas. Los modelos no incluyen tensor hiperfino calibrado ni reset/readout físico completo. P18 muestra que la memoria ayuda durante pausas, pero no repara el error de puertas.

## Revisión externa
Consultar PAPERS_DOI_P0_P18.md para la matriz etapa → paper → institución → DOI → límite. Revisar los 19 logs y los CSV. P19: separar el error coherente y disipativo de las puertas CZ/MW, optimizar la fase y el timing, repetir los mismos circuitos con parámetros de referencia y escenarios realistas, no cambiar la métrica. TRL 2.
