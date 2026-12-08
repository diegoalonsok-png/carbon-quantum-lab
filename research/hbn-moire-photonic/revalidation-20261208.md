# Revalidación HBN-P1–P17 — 8 diciembre 2026
PyTorch 2.10.0+cpu, NumPy/Numba según el motor. Se trabajó sobre copias de los archivos originales, sin modificar los parámetros de los 17 motores que finalizaron. Se ejecutaron 18 scripts (P17 contiene dos motores). P14 excedió el límite de tiempo en el barrido completo; se completó un barrido abreviado de 42 puntos hasta 100 ciclos (12 configuraciones principales y 2 refinadas). P0 no se ejecutó como motor separado. Los 20 archivos de resultados comparables de los motores completos coincidieron byte a byte con los originales. P14 tiene diferencias por muestreo: reducir el número de ciclos modifica la posición del generador aleatorio para las siguientes trayectorias, aunque la semilla se conserve. No equivale a reproducción exacta del barrido completo. El máximo cambio en solapamiento fue 0,04814 (4,814 puntos porcentuales); los resultados protegidos se mantienen cercanos. P14 no debe describirse como validado íntegramente en esta ejecución.

## Hallazgos
- P4: recuperado Bell 84,490015%, motor histórico propio, no P8.
- P8: mejor Bell 97,02378%, 7/48 >=90%, 0/48 >=99%.
- P9: 97,05349% sin corrección, 97,42343% con fase, cota unitaria 97,43041%. Escenario combinado 99,29257% requiere T2e 100 us, T2n 1000 us, reset 0,25 us, pSWAP y pinit 0,0001, además de los parámetros optimistas originales. No es fidelidad universal ni hardware.
- P13: 89,53867% Favg de memoria de un cúbit tras 160 us, verificación refinada.
- P15: a 82 us, 85,85228% Bell estacionado vs 80,89523% repetido; a 820 us ambas negatividades cero.
- P16: a 100 rondas, 95,71727% Favg con código de fase y errores adicionales; no incluye puertas/síndromes reales ni tiempo físico.
- P17: a 44 us, un acceso completo, Favg hBN 90,5653%, diamante 99,0029% si interfaz 99,5% por dirección y 1 us de latencia. El T2 de 1 s es escenario efectivo inspirado en precedente experimental, no una interfaz medida; T1 también supuesto. A 1100 us, 98,9512% Favg diamante, no un circuito de 1000 puertas. El reloj Willow solo sirve como referencia temporal.

## Estado
TRL 2. No se ejecutaron equipos cuánticos reales, no se validó la conexión hBN–diamante, el SWAP microscópico, el reset óptico real ni un circuito universal. Las métricas Bell/Favg no se combinan como si fueran iguales. Los resultados nuevos son una reproducción local, no un despliegue web. P14 necesita una corrida completa y control de flujo aleatorio por trayectoria para asegurar comparaciones exactas al variar el horizonte. Próximo hito: circuito de 10/40/100 capas definido con puertas y tiempos reales y comparación de memoria en iguales condiciones.
