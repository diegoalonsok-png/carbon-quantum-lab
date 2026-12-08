# GENESIS-100 R52 — Validación matemática de 50 módulos
Carbon Quantum Lab · 8 diciembre 2026 · MODEL ONLY / TRL 2

## Ensayo
Se ejecutó genesis_r52.py con NumPy 2.3.5 y SciPy 1.17.0. 50 subtareas sintéticas de tres familias (CNOT afín, oráculo de fase, Grover de cuatro elementos) producen 50/50 respuestas ideales correctas. CPU: suma ponderada Σ(i+1)y_i=1769, igual a referencia clásica; concatenación exacta de 100 bits 0x9c4830c39d6d36e29a6937c79. El oráculo de Grover se construye con una solución conocida: prueba de integración, no ventaja cuántica. Simulación secuencial de registros independientes, no hardware paralelo. Las tasas de acierto son proxies hipotéticos, no mediciones de esos circuitos. No se divide un registro coherente.

## Garantía condicional
Para M=50, p_i>1/2, disparos independientes por tarea y n_i impar, q_i=Pr[Binomial(n_i,p_i)>n_i/2]. Exigir q_i≥1−0.001/50=0.99998 garantiza Pr(todas correctas)≥1−Σ(1−q_i)≥0.999 por desigualdad de unión; si además las tareas son independientes, la probabilidad es ∏q_i. Un lote prefijado evita inflar confianza por parada adaptativa. Falta de mayoría estricta cuenta como fallo/indeterminado. No garantiza fidelidad de estado cuántico ni corrige errores sistemáticos.

## Resultados ejecutados
p=0.60: n=413, P_global=0.9990049995530269.
p=0.7047496841978739: n=93, P_global=0.9991429847579433.
p=0.75: n=59, P_global=0.9991236285558404.
p=0.831510494220156 (R46 favorable): n=29, P_global=0.9991137241767822, cota unión=0.9991133390639275, 1450 disparos. Tiempo ideal paralelo 15.538983 ms frente a 776.94915 ms secuencial usando latencia ilustrativa 0.535827 ms.
p=0.90: n=17, P_global=0.9994269391763941.
p=0.95: n=11, P_global=0.9997099739713606.
p=0.42871987453158833 (R44 directo): no garantía por mayoría estricta.
Monte Carlo de 200000 trabajos (indicadores binomiales, no hardware): 199821 correctos, 0.999105, IC exacto 95% [0.9989639249023414,0.9992312679640167]. El límite inferior muestral no supera 0.999; el cálculo analítico sí bajo supuestos.
Heterogeneidad p_i lineales de 0.70 a 0.90: 17–97 ciclos por módulo, 2212 disparos, P_global=0.9992045012159249, cota unión=0.9992041912228596. Tiempo paralelo ideal 51.975219 ms.

## Prueba negativa
Modelo beta-binomial con probabilidad latente por tarea, correlación intratarea ρ y tareas independientes, n=29, p=0.831510494220156.
ρ=0: P_global=0.9991137241767822
ρ=0.001: 0.9987698701307851
ρ=0.005: 0.9963487377689714
ρ=0.01: 0.9899491471816033
ρ=0.02: 0.9605135931913199
ρ=0.05: 0.7294715046249092
ρ=0.1: 0.2903541667698557
Un fallo común que invalida el trabajo con probabilidad 0.002 reduce P_global a 0.9971154967284287. La correlación no es una medición; sensibilidad ilustrativa. Repetir no elimina necesariamente errores de calibración persistentes.

## Dictamen
Viabilidad matemática condicional para subtareas con salida clásica determinista. No se prueba un procesador coherente de 100 cúbits ni ventaja frente a CPU. Falta implementar y medir lectura física, reset, correlación, interfaz clásica y apagado. Antes de aceptar un resultado, comprobar cotas de error por programa y persistencia; si no se satisface el presupuesto, registrar INDETERMINADO. El código genera JSON completo y CSV al ejecutarse. El CSV archivado reproduce el contenido textual de la tabla ejecutada, normalizado a LF.
