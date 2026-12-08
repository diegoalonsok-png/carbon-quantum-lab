# Solicitud de auditoría independiente — GENESIS hBN–DIMER P8–P10
Carbon Quantum Lab · 8 diciembre 2026 · TRL 2. Sin dispositivo fabricado ni validación experimental.
Página: https://diegoalonsok-png.github.io/carbon-quantum-lab/site/genesis-hbn-moire-photonic.html#hbn-p10
## Reproducción
Desde la raíz del repositorio, Python 3 y PyTorch 2.10 CPU:
python validation/hbn_p8.py
python validation/hbn_p9.py
python validation/hbn_p10_read.py
P10 utiliza validation/hbn_p10_input_density.json; P8/P9 regeneran resultados CSV/JSON. 
## Resultados que se deben cuestionar
P8: 48 escenarios, 7 con recuperación >=90%, ninguno >=99%; máximo 97.02378% de solapamiento Bell recuperado. P9: 24 configuraciones; 97.05349% sin corrección y 97.42343% con corrección de fase, cota unitaria 97.43041%. P10: desplazamiento longitudinal de frecuencia 5 MHz (no frecuencia portadora), campo de magnitud 178.412 μT, duración ideal 1.977 ns; 97.41747% Bell y 94.54974% estimación de lectura suponiendo error binario independiente del 1%. Escenario optimista P9: T2e=100 μs, T2n=1000 μs, reset=0.25 μs, pSWAP=0.0001 por qubit participante por transferencia, pinit=0.0001 por qubit, 99.29257% Bell corregido antes de lectura. No es fidelidad de proceso ni umbral de tolerancia a fallos.
## Encargo
1. Reproducir los resultados y revisar vectorización Lindblad, Hamiltoniano dipolar firmado, unidades, pulsos gaussianos, fases virtuales, eco simultáneo, estabilidad y convergencia.
2. Evaluar si la separación ESR supuesta de 160 MHz puede lograrse en dos defectos de hBN a 300 K sin comprometer coherencia; distinguir Stark óptico de Stark de espín, no confundir spot con selectividad.
3. Revisar si el intercambio efectivo A=5 MHz y SWAP son compatibles con el tensor hiperfino, desajuste Zeeman y pulsos reales. Incluir efectos cruzados, fuga y carga.
4. Verificar coherencia durante puerta, T1/T2, reset de 250 ns con memoria preservada, fotones por lectura, contraste y realismo de error 1%. Separar resultados por especie de defecto.
5. Auditar corrección de fase magnética: signo, integral de campo, ancho de banda, perturbación de vecino y núcleo. Comparar con Z virtual y pulsos compuestos; no atribuir recuperación de decoherencia irreversible a una unitaria. La calibración a un Bell conocido no es corrección universal.
6. Diseñar prueba de canal para estados arbitrarios y entrelazados con referencia; ciclos consecutivos 1/10/100/1000/10000 sin reponer el estado, con controles de espera equivalente y de reset. No confundir población Z con memoria cuántica. Incluir lectura y SPAM por separado.
7. Proponer pruebas falsables M0–M4, parámetros mínimos y criterios de parada. Distinguir componentes publicados, modelos y evidencia que falta. Puntuar rigor del protocolo y viabilidad física por separado (0–10), justificar TRL y citar fuentes primarias. Si no se puede ejecutar código o abrir fuentes, declararlo explícitamente.
Fuentes a comprobar: 10.1038/s41586-025-09258-7; 10.1038/s41563-026-02805-1; 10.1038/s41467-024-51129-8; 10.1038/s41563-023-01637-7; 10.1038/s41563-022-01303-4. El proyecto de diamante R14 permanece separado.
