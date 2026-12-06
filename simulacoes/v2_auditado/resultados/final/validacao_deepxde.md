# Validação DeepXDE Nativo vs PyTorch Puro (Item 1.1)

- **DeepXDE instalado:** `v1.15.1` (`DDE_BACKEND=pytorch`, PyTorch `v2.15.0+cpu`).

| Backend | Erro RMS Tj (°C) | Tempo treino (s) | Tempo inferência (ms) |
|---|---:|---:|---:|
| PyTorch puro | 0.1596 | 5.721 | 0.862 |
| **DeepXDE nativo (`dde.nn.FNN`)** | **3.1541** | **1.265** | **0.445** |

- **Diferença RMS entre backends:** `3.1015 °C`.
- **Figura:** `resultados/final/comparativo_pinn_torch_vs_deepxde.png`.
