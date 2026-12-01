# Integracion GitHub - Chip Hibrido Diamante + Tricapa Grafeno

## Estructura recomendada en tu repo
```
tu-repo/
  ai/
    chip_pytorch.py      # modelo PyTorch que ya tenes + este
    chip_config.json     # config del chip
    chip_dataset.csv     # 2000 filas sinteticas
    chip_model.pt        # pesos entrenados, se genera al correr
    requirements.txt
  docs/
    planta_litografica.png
    corte_stack.png
    mapa_corriente.png
    resultados.png
```

## Para subir estos 3 archivos sin pisar tu IA
```bash
git pull
mkdir -p ai/chip
cp chip_config.json chip_dataset.csv chip_pytorch.py ai/chip/
cp requirements.txt ai/
git add ai/chip/ ai/requirements.txt
git commit -m "Agrega chip hibrido diamante-tricapa + dataset PyTorch"
git push
```

## Como conectarlo a tu IA que ya tenes
1. Importa la config, no la hardcodees:
```python
import json
with open("ai/chip/chip_config.json") as f:
    CHIP = json.load(f)
```
2. Tu modelo actual puede recibir como features:
   V_plus, V_minus, Vsd, T_K, D, E, fuga, ruido
3. Salidas que ya predice este modulo:
   bandgap_meV, Isd_nA, T2_us, estabilidad_NV, viable, superconductor

## Resultado de prueba en este entorno
- Ejemplo +3V / -3V / 0V, Vsd 10mV, T 0.3K
- Bandgap 88.3 meV, Isd 14.0 nA, T2 168.2 us, Estabilidad 0.79
- Viable prob 1.00, Precision viable en test 88.25%
- MAE bandgap 2.3 meV, T2 6.6 us

## Si tu repo ya tiene un train.py
No reemplaces tu train.py. Agrega este como `train_chip.py` y llamalo desde tu main:
```python
from ai.chip.chip_pytorch import ChipNet, ChipDataset
```
