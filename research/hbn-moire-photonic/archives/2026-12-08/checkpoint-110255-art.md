# CQL-HBN-P20-20261208T140255Z

**Fecha de registro:** 8 de diciembre de 2026, 11:02:55 ART (14:02:55 UTC). Hora de referencia capturada al iniciar el cierre académico, no hora exacta de ejecución de simulaciones ni del commit.

**Estado:** P0–P20 documentados; P21 no iniciado. TRL 2. Último cierre previo aproximadamente 02:29 ART, sin timestamp de commit confirmado.

## Resultados de referencia
P18: 105 casos; P19-M: 360; P20: 864 (1329 en total). P19-M/P20 reejecutados previamente: 1224 filas, diferencia numérica máxima cero. P20, 44 µs, enlace supuesto de Favg=.99 por dirección, ruido 99% Z: fidelidad media codificada antes del enlace 99.636% frente a 98.028% sin codificación; ruido mixto, 95.979% frente a 98.018%. No es una prueba de hardware. P21 debe comprobar el enlace físico y la necesidad de tres portadores, errores correlacionados, pérdidas y tiempos de síndrome. No se han realizado nuevas simulaciones durante este archivo.

## Fuentes y resultados
| Etapa | Tema | Motor | Archivos asociados |
|---|---|---|---|
|P0|Concepto moiré|[hbn_moire_photonic_p0.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_moire_photonic_p0.py)||
|P1|Estadística y acoplamiento|[hbn_moire_photonic_p1.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_moire_photonic_p1.py)||
|P2|Dímero y Lindblad|[hbn_dimer_p2.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_dimer_p2.py)||
|P3|Eco de pulsos finitos|[hbn_dimer_p3.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_dimer_p3.py)||
|P4|Ciclo histórico de cuatro espines|[hbn_dimer_p4_torch.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_dimer_p4_torch.py)|[hbn_dimer_p4_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_dimer_p4_results.json)|
|P5|Grafo, Bell y desfasaje|[hbn_p5_state_audit.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p5_state_audit.py)|[hbn_p5_state_audit.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p5_state_audit.csv)|
|P6|Direccionamiento espectral|[hbn_p6_address.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p6_address.py)|[hbn_p6_sweep.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p6_sweep.csv) · [hbn_p6_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p6_results.json)|
|P7|Memoria y Choi|[hbn_p7_memory.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p7_memory.py)|[hbn_p7_memory_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p7_memory_results.json)|
|P8|Ciclo integrado|[hbn_p8.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p8.py)|[hbn_p8_sweep.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p8_sweep.csv) · [hbn_p8_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p8_results.json)|
|P9|Corrección de fase|[hbn_p9.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p9.py)|[hbn_p9_sweep.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p9_sweep.csv) · [hbn_p9_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p9_results.json)|
|P10|Pulso magnético longitudinal|[hbn_p10_read.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p10_read.py)|[hbn_p10_input_density.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p10_input_density.json) · [hbn_p10_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p10_results.json)|
|P11|Transferencias repetidas|[hbn_p11_repeat.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p11_repeat.py)|[hbn_p11_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p11_results.csv) · [hbn_p11_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p11_results.json)|
|P12|Desacoplamiento y DFS|[hbn_p12.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p12.py)|[hbn_p12_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p12_results.csv)|
|P13|Modulación RF finita|[hbn_p13_modulation.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p13_modulation.py)|[hbn_p13_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p13_results.csv) · [hbn_p13_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p13_results.json)|
|P14|OU continuo y paralelización|[hbn_p14.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p14.py)|[hbn_p14_parallel.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p14_parallel.py) · [hbn_p14_full_sweep.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p14_full_sweep.py) · [hbn_p14_full_parallel.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p14_full_parallel.csv)|
|P15|Memoria persistente|[hbn_p15_parked.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p15_parked.py)|[hbn_p15_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p15_results.csv)|
|P16|Síndrome modular|[hbn_p16.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p16.py)|[hbn_p16_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p16_results.csv)|
|P17|Memoria y reloj de Willow|[hbn_p17.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p17.py)|[hbn_p17_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p17_results.csv) · [hbn_p17_willow.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p17_willow.py) · [hbn_p17_willow.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p17_willow.csv)|
|P18|Circuitos temporizados|[hbn_p18.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p18.py)|[hbn_p18_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p18_results.csv)|
|P19-M|Cadencia de corrección nuclear|[hbn_p19_memory.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p19_memory.py)|[hbn_p19_memory_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p19_memory_results.csv) · [hbn_p19_memory_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p19_memory_results.json)|
|P20|Transferencia codificada|[hbn_p20_transfer.py](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p20_transfer.py)|[hbn_p20_transfer_results.csv](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p20_transfer_results.csv) · [hbn_p20_transfer_results.json](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p20_transfer_results.json)|

## Documentación
- [Bibliografía experimental y DOI P0–P20](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/papers-doi-p0-p19.md)
- [Informe P0–P17](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/benchmark_summary_P0_P17.md)
- [Revalidación P1–P17](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/revalidation-20261208.md)
- [Revalidación P0–P18](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/archives/2026-12-08/revalidation-p0-p18-report.md)
- [Auditoría externa recibida](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/archives/2026-12-08/review-p1-p13-meta.txt)
- [Propuesta externa P14 y resumen](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/archives/2026-12-08/proposal-p14-and-executive-summary.txt)
- [Fuentes, registros y JSON seleccionados P19–P20](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/archives/2026-12-08/meta-p19-p20-source-logs.txt)
- [Reejecución P19–P20](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/validation/hbn_p19_p20_recheck.json)
- [Solicitud Meta P21](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/audit-request-P21-meta.md)
- [Solicitud original para Meta](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/research/hbn-moire-photonic/archives/2026-12-08/request-meta-p21.md)

## Figuras y respaldo
- [Gráficas reconstruidas a partir de CSV](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/site/assets/hbn/archive-p14-p20.svg)
- [Arquitectura conceptual P20](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/main/site/assets/hbn/architecture-p20.svg)
- Los PNG originales y paquetes ZIP se conservan en copia descargable separada; no se declara su carga binaria en GitHub.

Estilo editorial académico independiente, sin afiliación ni aval de universidades. GENESIS DIAMOND R14 permanece independiente.
