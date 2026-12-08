# GENESIS R41–R48 — Memoria nuclear y procesamiento modular

Carbon Quantum Lab · 8 diciembre 2026 · MODEL ONLY / TRL 2

## Resumen académico / Abstract

GENESIS Single-Cycle propone un coprocesador a 300 K con dos espines electrónicos NV− en diamante CVD monocristalino 12C, dos núcleos intrínsecos 15N opcionales para memoria temporal, captura óptica, almacenamiento clásico y reinicio. R47–R48 conectan unidades independientes mediante un controlador clásico, con integración final clásica o una QPU adicional. MODEL ONLY / TRL 2. No se declara dispositivo experimental ni ventaja cuántica.

## Fundamento físico

Cada NV tiene espín electrónico S=1; dos niveles forman el cúbit y el tercero es fuga. Cada 15N posee I=1/2. Dimensión física 36, registro electrónico de dimensión 4. Hamiltoniano en MHz con U=exp(−i2πHt), t en µs: ZFS D≈2870 MHz, Zeeman, hiperfino axial 3,03 MHz y transversal 3,65 MHz, tensor dipolar J0[S1·S2−3(S1·n)(S2·n)], J0=52,04/r³ MHz. Ejes [111] y [1,−1,−1] forman 109,47°; [111] y [11,−1] forman 70,53°. Si ΔE=E00−E01−E10+E11, tCZ=1/(2|ΔE|); para H=jZZ Z1Z2, tCZ=1/(8|jZZ|). Candidatos 10–12 nm, parámetros no medidos.

## Evolución de motores R41–R45

R41-A: eco ideal, ruido OU 15 kHz, τ=50 µs, c=0,7; Bell refinado 99,51/98,86/94,51% a 10/12/15 nm axial; 94,36% a 12 nm y 35°; 69,58% a 15 nm y 35°. R41-B: pulsos finitos y ejes distintos, 32 configuraciones, mejor 52,90%, refinado 54,66%, separación espectral 351,37 MHz, bloque 15,83 µs. R42: 864 configuraciones ópticas ilustrativas, mejor media 47,2%, mejor mínimo 37,26%. R43: GRAPE de preparación Bell, media sin ruido 97,71%, mínimo 97,09%; a 15 kHz media nominal 90,86%, mínimo bajo estrés 88,84%; a 30 kHz mínimo 73,59%. No certifica proceso universal. R44: optimización de CNOT completa, Favg 91,31/82,11/66,20% con 0/15/30 kHz; Bell 91,27/82,44/66,99%; lectura SCC mínima 45,19/42,87/38,62%. Otro barrido sin ruido alcanzó 47,42%. Desfasamiento final Z reduce Bell nominal a 45,93% sin cambiar poblaciones. R45: 396 casos ópticos aislados, mejores mínimos 49,22/49,63/49,47% con ionización residual de shelving 0/0,5/2 µs⁻¹. Resultados simulados, no mediciones; las tasas no son calibradas.

## Auditoría crítica

R41-A no valida controles finitos; R43 no valida puerta universal; R44 optimiza una CNOT, no una librería elemental completa. Ruido OU lorentziano, no 1/f exacto. Equilibrio térmico electrónico a 300 K casi uniforme; polarización requiere bombeo. 50 MHz en 10 nm exigiría aproximadamente 1,78×10⁵ T/m si γe=28 MHz/mT. No se declara imposible una geometría o lectura a partir de tasas ilustrativas. La adquisición de 500 µs no requiere coherencia electrónica si la carga ya capturada permanece estable. No multiplicar fidelidades Bell y probabilidades de clasificación. No atribuir probabilidades experimentales a estimaciones subjetivas.

## R46 — memoria nuclear transitoria

SWAP ideal |ψ⟩e|00⟩n → |00⟩e|ψ⟩n: transfiere el estado, no lo copia. Para desfasamiento independiente exponencial, C(t)/C(0)=exp[−t(1/T2n1+1/T2n2)]. Probar 1, 5, 10 µs y ventanas mayores; verificar SWAP, ruido, fase y perturbación óptica. Si el cálculo ya terminó, puede bastar mapear el observable final a los núcleos y repetir su lectura. No reconstruye un estado desconocido por disparo. En el ensayo R46 reportado, 108 configuraciones de canal de lectura nuclear hipotético y 17 superan 75%; SCC directa mínima 42,87%, nuclear adversa 50,80%, intermedia 70,47%, favorable 83,15%, lectura física ideal 84,64%. Los escenarios son condicionales; no se ejecutó un SWAP físico ni se midió back-action, estabilidad de carga o reset. Conservar diferencias entre fidelidad de estado, proceso y lectura.

## Ciclo de operación

Encendido PC, FPGA/AWG, microondas, láseres y detector; calibración ODMR, pulsos, ruido y lectura; preparación NV− y electrones; cálculo de dos cúbits; rotación de análisis; captura SCC directa o mapeo nuclear y lectura repetida; detección de fotones; MAP y registro digital en RAM/SSD; reinicio verificado. El tiempo cuántico termina en la medición. La latencia clásica incluye adquisición y reset. Un presupuesto ilustrativo R45 es 666 µs por disparo (~1500 disparos/s), sin garantía experimental.

## R47–R48 — paralelización e integración

N unidades GENESIS realizan circuitos independientes, cada una con dos cúbits electrónicos y memoria nuclear opcional. La CPU distribuye tareas, registra circuitos, bases, cuentas, confianza, calibración, errores y resultados. Opción A: reducción clásica de los 2N bits por tanda y de las distribuciones estadísticas. Opción B: controlador selecciona o resume datos clásicos y prepara una QPU final de dos cúbits en |ab⟩ o mediante codificación de parámetros; esta ejecuta un nuevo circuito y se mide. Puede reutilizarse secuencialmente para combinar múltiples entradas, conservando acumuladores clásicos. La QPU final no recupera amplitudes o entrelazamiento destruidos por mediciones previas, ni representa arbitrariamente 2N bits en un único disparo. Para integración cuántica coherente se necesitaría transferencia de estados antes de medir o enlaces cuánticos, fuera del alcance actual. Si la reducción es puramente booleana, la CPU suele ser más eficiente. Para N unidades independientes la tasa ideal es N/t_ciclo, no una aceleración exponencial; una QPU final en serie puede convertirse en cuello de botella. Con 10 módulos y 666 µs por ciclo: ~15000 disparos/s ideal y ~30000 bits brutos/s, no 20 cúbits globalmente entrelazados.

## Pruebas de aceptación

No escalar hasta demostrar un módulo: caracterizar ODMR, J, T1, T2*, eco, hiperfino, carga y diafonía; verificar puertas de entrada arbitraria, lectura conjunta y reset. Hito: recuperación mínima CNOT ≥75% sin postselección y testigo Bell F>0,5 con intervalos de confianza, bases X/Y/Z calibradas y controles negativos. Después probar dos unidades simultáneas y comparar tasa, exactitud, interferencia y latencia con una sola. Si no supera el hito, rediseñar antes de ampliar. El 99% conjunto es objetivo aspiracional, no predicción. No se afirma ventaja computacional de dos cúbits frente a CPU.

## Referencias científicas

Dolde et al., Nature Physics 2013, doi:10.1038/nphys2545; Dolde et al., Nature Communications 2014, doi:10.1038/ncomms4371; Neumann et al., Science 2010, doi:10.1126/science.1183929; Shields et al., PRL 2015, doi:10.1103/PhysRevLett.114.136402; Joliffe et al., 2025, doi:10.1088/2058-9565/adf2d6. Antecedentes no equivalen a demostración GENESIS. Los ZIP originales y auditorías íntegras aún requieren transferencia al repositorio; esta edición preserva la síntesis académica y los valores reportados.
