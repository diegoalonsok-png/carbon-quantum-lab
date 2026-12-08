# GENESIS R31–R40 — Plan de acción
2026-12-08 · MODEL ONLY / TRL 2.
Objetivo mínimo del autor: dos cúbits independientes, entrelazamiento, retención en el mismo diamante y lectura clásica tras 50 operaciones. Dos NV físicos sin codificar son dos cúbits; un par DFS codifica solo un lógico. Dos pares DFS serían cuatro físicos, dos lógicos, sin ancilla adicional. Mantener el diseño actual de dos NV y tratar DFS como prueba auxiliar. No escalar hasta resolver la unidad mínima.
R31: spin-1 por NV y dipolar permanente; R31-A prueba CZ estática con dos spin-1, núcleos congelados y correcciones virtuales de fase ideales. R31-B: incorporar hiperfino de 15N y pulsos de duración finita.
R32: geometría [111], tensor dipolar, distancia, direccionamiento y fuga.
R33: optimizar pulsos MW I/Q, validar en perturbaciones no vistas; RF para núcleos si se incorporan.
R34: refocalizar delta y J always-on; comparar Hahn, XY8, pulsos locales y compuestos con igual tiempo.
R35: medir/modelar correlación común y diferencial, ruido coloreado, comparación con control no especular.
R36: optimizar tiempo de puerta (1 us es referencia, no límite), fidelidad, fuga, tiempos muertos y análisis final.
R37: SCC finita, ionización vecina, fotones, estabilidad de carga y detector; distinguir lectura de espín y carga.
R38: programas aleatorios de dos cúbits, estados producto y Bell, QPT/RB, fuga sin postselección; no repetir patrón fijo.
R39: circuito PC–diamante–PC, 50 puertas, retención 0/10/100/500 us, rotación de análisis y SCC finitas; medir 00/01/10/11 y correlaciones X/Y/Z.
R40: auditoría, reproducibilidad SciPy/PyTorch, incertidumbre, protocolo experimental.
Criterios: conservación de traza, positividad y convergencia; dos cúbits independientes y puerta entrelazante; objetivo mínimo de lectura correcta conjunta >=99% a 50 puertas + 10 us, un disparo sin postselección, con intervalos de confianza. Reportar fidelidad de proceso y lectura separadamente. Si no cumple, rediseñar; no escalar. Validación experimental exige calibrar todos los parámetros en el mismo dispositivo a 300 K.