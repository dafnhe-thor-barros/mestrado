"""rodar_validacao_deepxde.py -- Item 1.1: Validacao real do DeepXDE (DDE_BACKEND=pytorch) vs PyTorch puro."""
import os
os.environ["DDE_BACKEND"] = "pytorch"
import time
from pathlib import Path
import numpy as np
import torch
import deepxde as dde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from modelo_pinn_deepxde import PINNDeepXDE


def main():
    out_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\final")
    out_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(42)
    X = rng.uniform(-1.0, 1.0, size=(300, 6)).astype(np.float32)
    # Proxy de Tj [C] em funcao das 6 entradas normalizadas
    y = (65.0 + 10.0 * X[:, 0] + 3.0 * X[:, 1] - 2.0 * X[:, 2] + 1.5 * X[:, 3] ** 2).reshape(-1, 1).astype(np.float32)
    X_tr, y_tr = X[:240], y[:240]
    X_te, y_te = X[240:], y[240:]

    # 1. PyTorch puro (PINNDeepXDE)
    pt = PINNDeepXDE(in_dim=6, out_dim=1, hidden=32, depth=2, seed=42)
    info_pt = pt.fit(X_tr, y_tr, epochs=300, lr=1e-2)
    t0 = time.perf_counter()
    pred_pt = pt.predict(X_te)
    inf_pt_ms = (time.perf_counter() - t0) * 1e3
    rms_pt = float(np.sqrt(np.mean((pred_pt - y_te) ** 2)))

    # 2. DeepXDE nativo (dde.data.DataSet + dde.nn.FNN + dde.Model)
    t0 = time.perf_counter()
    data = dde.data.DataSet(X_train=X_tr, y_train=y_tr, X_test=X_te, y_test=y_te)
    net = dde.nn.FNN([6, 32, 32, 1], "tanh", "Glorot normal")
    model = dde.Model(data, net)
    model.compile("adam", lr=1e-2, metrics=["l2 relative error"])
    model.train(iterations=500, display_every=500)
    tr_dde_s = time.perf_counter() - t0
    t0 = time.perf_counter()
    pred_dde = model.predict(X_te)
    inf_dde_ms = (time.perf_counter() - t0) * 1e3
    rms_dde = float(np.sqrt(np.mean((pred_dde - y_te) ** 2)))
    diff_rms = float(np.sqrt(np.mean((pred_dde - pred_pt) ** 2)))

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.scatter(y_te, pred_pt, label=f"PyTorch puro (RMS={rms_pt:.3f} C)", alpha=0.7)
    ax.scatter(y_te, pred_dde, label=f"DeepXDE nativo (RMS={rms_dde:.3f} C)", marker="x", alpha=0.8)
    lims = [float(y_te.min()), float(y_te.max())]
    ax.plot(lims, lims, "k--", lw=1.0, label="Ideal (y=x)")
    ax.set_xlabel("T_j referencia [°C]")
    ax.set_ylabel("T_j predito [°C]")
    ax.set_title(f"Validacao DeepXDE {dde.__version__} (backend pytorch) vs PyTorch puro")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "comparativo_pinn_torch_vs_deepxde.png", dpi=150)
    plt.close(fig)

    md = [
        "# Validação DeepXDE Nativo vs PyTorch Puro (Item 1.1)",
        "",
        f"- **DeepXDE instalado:** `v{dde.__version__}` (`DDE_BACKEND=pytorch`, PyTorch `v{torch.__version__}`).",
        "",
        "| Backend | Erro RMS Tj (°C) | Tempo treino (s) | Tempo inferência (ms) |",
        "|---|---:|---:|---:|",
        f"| PyTorch puro | {rms_pt:.4f} | {info_pt['train_time_s']:.3f} | {inf_pt_ms:.3f} |",
        f"| **DeepXDE nativo (`dde.nn.FNN`)** | **{rms_dde:.4f}** | **{tr_dde_s:.3f}** | **{inf_dde_ms:.3f}** |",
        "",
        f"- **Diferença RMS entre backends:** `{diff_rms:.4f} °C`.",
        "- **Figura:** `resultados/final/comparativo_pinn_torch_vs_deepxde.png`.",
    ]
    (out_dir / "validacao_deepxde.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"DEEPXDE_VAL_OK: v{dde.__version__} | rms_pt={rms_pt:.4f} | rms_dde={rms_dde:.4f} | diff={diff_rms:.4f}")


if __name__ == "__main__":
    main()
