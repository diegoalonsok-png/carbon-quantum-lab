# GENESIS — Máquina cuántica de ciclo único

8 diciembre 2026 · Carbon Quantum Lab · MODEL ONLY / TRL 2

## 1. Principio de funcionamiento

GENESIS es una propuesta de coprocesador de estado sólido a 300 K. Cada ejecución prepara dos cúbits electrónicos independientes, aplica una evolución cuántica controlada, captura ópticamente una medición, decodifica dos bits y guarda el resultado en una PC convencional. Después se reinicializa el registro. No conserva amplitudes cuánticas en el SSD. Una ejecución puede contener varias puertas elementales; un ciclo no equivale necesariamente a una puerta.

## 2. Cristal y espines

Diamante CVD monocristalino enriquecido en ¹²C; dos centros nitrógeno-vacante NV⁻ con ¹⁵N, orientación [111] como hipótesis inicial. Cada NV tiene espín electrónico efectivo S=1, con mₛ=0, ±1. Se codifica |0⟩=|mₛ=0⟩ y |1⟩=|mₛ=−1⟩; el tercer nivel es fuga potencial. Separación de campo cero D≈2,87 GHz, desplazada por campo magnético, strain e hiperfino. Separación de diseño 4 nm, barrido propuesto 4–25 nm; 4 nm no es geometría validada. El acoplamiento dipolar es permanente y depende de orientación y distancia; a 4 nm la escala dipolar 52/r³ ≈0,81 MHz antes del factor angular y de proyección. La separación espectral de 50 MHz, T₁=6 ms, Tφ=100 µs y polarización nuclear 99,5 % son parámetros simulados, no especificaciones garantizadas.

## 3. Control cuántico

Generador de microondas I/Q, campo de sesgo, amplificador y antena; controlador FPGA/AWG sincronizado con los láseres. Preparación óptica y caracterización de carga e hiperfino antes del cálculo. Rotaciones independientes X/Y y Z virtual calibrada, más una puerta de entrelazamiento CZ o CNOT. Pulsos optimizados en amplitud, fase y duración, teniendo en cuenta fuga, acoplamiento permanente y diafonía. La compensación debe integrarse en el último pulso cuando sea posible. La radiofrecuencia se reserva para controlar núcleos cuando proceda, no para restaurar un estado electrónico destruido.

## 4. Ciclo único

A. La PC envía el programa y prepara el registro; B. inicia el ciclo de cálculo con el estado inicial; C. ejecuta un bloque cuántico corto; D. aplica la rotación de análisis en la base requerida y, si aporta beneficio neto, refocalización calibrada; E. captura inmediatamente el resultado con luz mediante conversión espín a carga (SCC); F. detecta fotones, clasifica el resultado 00,01,10,11 y guarda cuentas y confianza en RAM/SSD; G. reinicializa carga y espines, verifica y empieza un ciclo independiente. El intervalo cuántico termina en la medición; la latencia PC–PC comprende preparación, cálculo, captura, adquisición, decodificación, escritura y reinicio. No se presupone que cada paso pueda completarse en 1 µs.

## 5. Lectura y memoria

La lectura óptica usa bombeo de preparación, ionización dependiente del espín y detección de carga; 532/638/594 nm son longitudes de onda ilustrativas de protocolos publicados, sujetas a calibración. El láser no extrae una función de onda completa. La detección de ambos NV requiere distinguirlos de forma espectral, temporal u otro método validado; a 4 nm no se resuelven con óptica convencional. Calibrar una matriz conjunta M(y|x) para x,y∈{00,01,10,11}, con resultados inválidos contabilizados como fallos. Un corrector MAP estima argmax P(y|x)P(x) con priors independientes de la respuesta esperada; no recupera coherencia perdida. Guardar en PC identificador, programa, base, fotones, bits, confianza, tiempos, calibración y errores; RAM para procesamiento, SSD para persistencia. La memoria externa es clásica.

## 6. Capacidad de dos cúbits

El espacio computacional tiene dimensión 2²=4. Un estado puro normalizado tiene cuatro amplitudes complejas; la medida en una base produce solo dos bits, no cuatro resultados simultáneos ni las amplitudes. Permite puertas universales de uno y dos cúbits si se validan, entrelazamiento Bell, demostraciones de Deutsch–Jozsa de tamaño mínimo, Grover sobre cuatro candidatos con un oráculo adecuado y simulaciones de sistemas de dos espines. Es una plataforma de investigación, no una ventaja computacional general: una PC simula fácilmente cuatro amplitudes o una matriz densidad 4×4. Los ciclos independientes permiten estimar distribuciones y observables; no pueden encadenar estados cuánticos a través del SSD. Sin información cuántica persistente no se obtiene una máquina de más cúbits por repetición.

## 7. Evidencia numérica y límites

R38: coherencia 2|ρ₀₀,₁₁|=97,63 % y fidelidad Bell mínima 98,31 % inmediatamente antes de leer, con preparación electrónica 99,9 % y nuclear 99,5 % hipotéticas. R39: 864 configuraciones; lectura CNOT conjunta mínima 65,72 % SCC de referencia, 94,51 % SCC optimista y 98,36 % ideal, captura modelada 1,5 µs. 30.000 registros simulados en SQLite; reinicio independiente supuesto. R40: 60 escenarios; a 2 µs, fidelidad Bell 17,75 % libre, 94,68 % con fase calibrada y 95,98 % con microondas + fase; lectura de paridad optimista 92,18 % con pulsos frente a 94,23 % inmediata. Son métricas diferentes, no se multiplican. La lectura es el cuello de botella; el 99 % conjunto no está demostrado.

## 8. Protocolo de aceptación

Medir en el mismo par real J, frecuencias, T₁, T₂*, T₂ eco, hiperfino, fuga, preparación y matriz de lectura conjunta. Ensayar distancias, pulsos finitos y ruido coloreado. Verificar las cuatro entradas CNOT y tomografía de proceso/estados Bell en bases X,Y,Z; evitar circuitos inversos como único test. Primer hito: ≥75 % de recuperación conjunta sin postselección y testigo de entrelazamiento independiente (estimado mediante múltiples disparos); objetivo de investigación ≥99 %. Registrar latencia PC–PC e intervalos de confianza, errores de captura, fallos de reset y repeticiones consecutivas. La preparación de pares cercanos y la lectura óptica conjunta aún no están resueltas. MODEL ONLY / TRL 2.

## 9. Antecedentes científicos

Dolde et al., Nature Communications 5, 3371 (2014), control óptimo y entrelazamiento de NV a temperatura ambiente; Shields et al., Physical Review Letters 114, 136402 (2015), conversión espín a carga a temperatura ambiente; IBM Quantum Learning, circuitos de dos cúbits. No constituyen validación del sistema GENESIS.
