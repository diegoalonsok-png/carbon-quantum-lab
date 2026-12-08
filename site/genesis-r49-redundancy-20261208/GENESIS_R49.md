# GENESIS R49 — Redundancia de ejecuciones, persistencia y apagado
8 diciembre 2026 · Carbon Quantum Lab · MODEL ONLY / TRL 2

## Arquitectura
Unidades independientes de dos cúbits electrónicos NV− en paralelo, con CPU integradora clásica, según R48. No se añade QPU final ni se presupone un mecanismo de lectura láser. La interfaz física de medición permanece pendiente. La CPU vuelve a ejecutar el circuito desde una preparación nueva, almacena las observaciones y calcula un criterio de aceptación. La redundancia no restaura coherencia ni copia estados desconocidos.

## Regla de aceptación y apagado
Objetivo 99,9% de fiabilidad del resultado clásico determinista. Encender, calibrar, preparar, calcular, medir, registrar, reinicializar y repetir. Al satisfacer un criterio de aceptación previamente validado, detener nuevos disparos, completar escritura de resultado y metadatos en almacenamiento persistente, comprobar integridad y confirmación de escritura, y ordenar apagado seguro de las unidades y, cuando corresponda, de la CPU. Si se alcanza el presupuesto máximo sin aceptación, guardar estado INDETERMINADO y apagar de forma segura. No confundir porcentaje de coincidencia con probabilidad de acierto. No apagar el sistema antes de confirmar la persistencia. El criterio secuencial requiere calibración que controle el error global bajo parada adaptativa; no basta repetir una prueba de confianza fija hasta que pase.

## Cálculo exacto para un lote prefijado
Si cada disparo entrega la respuesta correcta de dos bits con probabilidad p independiente de los otros disparos, y el resultado ideal es determinista, para n impar la probabilidad de mayoría estricta correcta es P=Σ_{k=(n+1)/2}^n binom(n,k)p^k(1-p)^(n-k). Cuatro etiquetas posibles: aceptar únicamente una mayoría estricta; empates y falta de mayoría cuentan como fallo o indeterminado. No se supone independencia de los dos bits internos. No es una certificación de confianza condicionada a un dato observado sin calibración del canal.
Cálculo verificado con scipy.stats.binom.sf(n//2,n,p):
p=0.60: n=235, P=0.9990343290011394
p=0.70474968: n=53, P=0.999137701815457
p=0.75: n=33, P=0.9990490400043829
p=0.83151049: n=17, P=0.9992793722774994
p=0.90: n=9, P=0.99910908
p=0.95: n=7, P=0.999806421875
Los dos valores específicos R46 son escenarios hipotéticos de lectura nuclear, no mediciones. Con p=0.4287 de R44 directo no existe garantía por mayoría binaria. Errores sistemáticos o correlacionados pueden impedir alcanzar el objetivo. Un fallo común de probabilidad superior a 0.001 que siempre produce el dato incorrecto no se corrige por repetición.

## Validación pendiente
Medir matriz de confusión por entrada, fidelidad de reset, deriva y correlación entre ciclos y módulos. Usar cota inferior conservadora de p, lotes prefijados o método secuencial calibrado; reservar validación independiente y registrar intentos fallidos. Para circuitos probabilísticos, estimar la distribución de resultados, no imponer mayoría como si existiera una respuesta única. La persistencia y el apagado son requisitos de ingeniería clásica; no se ha ejecutado el protocolo en hardware cuántico real. R49 no certifica fidelidad cuántica del 99,9%.
