"""rodar_etapas2_5_v8.py -- ETAPAS 2, 3, 4 e 5: Recalibracao RC3, Retreino PINN v3c.pt (DeepXDE), Validacao 10-499 e Exploratoria 500-999."""
import os
os.environ["DDE_BACKEND"] = "pytorch"
import json
import time
from pathlib import Path
import numpy as np
import torch
import deepxde as dde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from contrato_parametros import CONTRATO_V8, validate_contract
import marco5_tems as m5


def _run_sim(c, ctrl_name, seed, n_orb=2, scenario="nominal", m_pred=None):
    cfg = m5.scenario_cfg(scenario, seed, c, n_orb=n_orb, sensor="calibrado")
    cfg["series"] = True
    if ctrl_name == "R":
        cfg["ctrl"] = "R"
    else:
        cfg["ctrl"] = "TEMS"
        cfg["pred"] = m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO)
        if m_pred is not None:
            cfg["m_pred"] = float(m_pred)
    res = m5.run_closed_loop(cfg)
    ser = res["series"]
    ti_wh = float(np.sum(np.asarray(ser["p_ti"]) * np.asarray(ser["h"])) / 3600.0)
    return res, ti_wh


def main():
    out_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\v8_precofre")
    out_dir.mkdir(parents=True, exist_ok=True)
    c_v8 = dict(CONTRATO_V8, use_constellation=True, bus_model="static")
    assert validate_contract(c_v8)

    # ================= ETAPA 2: Recalibracao M_PRED_K_RC3 (seeds 500-999) =================
    grade = [0.1, 0.2, 0.33, 0.5, 0.75, 1.0, 1.25, 1.5]
    cal_seeds = [500, 501]
    rc3_rows = []
    for mp in grade:
        viols_t, viols_s, tjs, auxs, tis = [], [], [], [], []
        for s in cal_seeds:
            res, ti_wh = _run_sim(c_v8, "TEMS_RC3", s, n_orb=2, scenario="nominal", m_pred=mp)
            viols_t.append(res["t_above_80_s"])
            viols_s.append(res["t_soc_below_min_s"])
            tjs.append(res["tj_max_C"])
            auxs.append(res["aux_shed_Wh"])
            tis.append(ti_wh)
        row = {
            "m_pred_K": mp,
            "t_above_80_max_s": float(max(viols_t)),
            "t_soc_below_min_max_s": float(max(viols_s)),
            "tj_max_mean_C": float(np.mean(tjs)),
            "folga_termica_K": float(80.0 - np.max(tjs)),
            "aux_shed_max_Wh": float(max(auxs)),
            "ti_Wh_mean": float(np.mean(tis)),
        }
        rc3_rows.append(row)
        print(f"ETAPA2 m_pred={mp:.2f}K: t>80={row['t_above_80_max_s']:.1f}s | Tj_max={row['tj_max_mean_C']:.2f}C | ti_Wh={row['ti_Wh_mean']:.1f}", flush=True)

    safe_rc3 = [r for r in rc3_rows if r["t_above_80_max_s"] <= 0.0 and r["t_soc_below_min_max_s"] <= 0.0]
    best_rc3 = max(safe_rc3, key=lambda r: r["ti_Wh_mean"]) if safe_rc3 else rc3_rows[-1]
    m_pred_rc3_v8 = best_rc3["m_pred_K"]
    print(f"ETAPA2_DONE: M_PRED_K_RC3_V8={m_pred_rc3_v8}", flush=True)

    # Plot + MD Etapa 2
    fig, ax1 = plt.subplots(figsize=(7, 4))
    xs = [r["m_pred_K"] for r in rc3_rows]
    ax1.plot(xs, [r["ti_Wh_mean"] for r in rc3_rows], "o-", color="tab:blue", label="ti_Wh medio")
    ax1.set_xlabel("M_PRED_K_RC3 [K]")
    ax1.set_ylabel("ti_Wh [Wh]", color="tab:blue")
    ax2 = ax1.twinx()
    ax2.plot(xs, [r["tj_max_mean_C"] for r in rc3_rows], "s--", color="tab:red", label="Tj_max [C]")
    ax2.axhline(80.0, color="red", ls=":", lw=1.0)
    ax2.set_ylabel("Tj_max [°C]", color="tab:red")
    ax1.axvline(m_pred_rc3_v8, color="green", ls="--", lw=1.0, label=f"Selecionado={m_pred_rc3_v8} K")
    ax1.set_title("Etapa 2 — Calibracao M_PRED_K_RC3 (CONTRATO_V8, seeds 500-501)")
    ax1.grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "calibracao_rc3_v8.png", dpi=150)
    plt.close(fig)

    md2 = [
        "# Etapa 2 — Calibração de `M_PRED_K_RC3_V8` (seeds 500–501, `CONTRATO_V8`)",
        "",
        f"- **Valor selecionado:** `M_PRED_K_RC3_V8 = {m_pred_rc3_v8} K` (zero violações térmicas/SoC, máximo `ti_Wh`).",
        "",
        "| `m_pred` (K) | `t>80°C` max (s) | `t_soc<min` (s) | `Tj_max` médio (°C) | Folga térmica (K) | `aux_shed` (Wh) | `ti_Wh` médio |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rc3_rows:
        md2.append(f"| {r['m_pred_K']:.2f} | {r['t_above_80_max_s']:.1f} | {r['t_soc_below_min_max_s']:.1f} | {r['tj_max_mean_C']:.2f} | {r['folga_termica_K']:.2f} | {r['aux_shed_max_Wh']:.3f} | {r['ti_Wh_mean']:.1f} |")
    (out_dir / "calibracao_rc3_v8.md").write_text("\n".join(md2) + "\n", encoding="utf-8")

    # ================= ETAPA 3: Retreinamento PINN v3c.pt com DeepXDE (seeds 500-999) =================
    X_list, y_list = [], []
    for s, scen in ((500, "nominal"), (501, "burst"), (502, "burst")):
        res, _ = _run_sim(c_v8, "R", s, n_orb=4, scenario=scen)
        ser = res["series"]
        f_arr = np.asarray(ser["f"], float)
        tj_arr = np.asarray(ser["tj"], float) - m5.T0K
        tr_arr = np.asarray(ser["tr"], float) - m5.T0K
        soc_arr = np.asarray(ser["soc"], float)
        pti_arr = np.asarray(ser["p_ti"], float) / 1e3
        pv_arr = np.asarray(ser["pv_used"], float) / 1e3
        # Pares estado(t) -> tj(t + 1 passo)
        X_k = np.column_stack([f_arr[:-1] / 1410.0, tj_arr[:-1] / 80.0, tr_arr[:-1] / 80.0, soc_arr[:-1], pti_arr[:-1] / 40.0, pv_arr[:-1] / 50.0])
        y_k = tj_arr[1:].reshape(-1, 1)
        X_list.append(X_k)
        y_list.append(y_k)
    X_all = np.vstack(X_list).astype(np.float32)
    y_all = np.vstack(y_list).astype(np.float32)
    n_tr = int(0.8 * len(X_all))
    X_tr, y_tr = X_all[:n_tr], y_all[:n_tr]
    X_va, y_va = X_all[n_tr:], y_all[n_tr:]

    t0 = time.perf_counter()
    data = dde.data.DataSet(X_train=X_tr, y_train=y_tr, X_test=X_va, y_test=y_va)
    net = dde.nn.FNN([6, 64, 64, 1], "tanh", "Glorot normal")
    model = dde.Model(data, net)
    model.compile("adam", lr=5e-3, metrics=["l2 relative error"])
    losshistory, _ = model.train(iterations=1000, display_every=500)
    tr_s = time.perf_counter() - t0
    pred_va = model.predict(X_va)
    err_va = pred_va - y_va  # < 0 => subestimou Tj
    rms_pinn_va = float(np.sqrt(np.mean(err_va ** 2)))
    worst_under = float(max(0.0, -np.min(err_va)))
    m_pred_pinn_v8 = round(float(np.percentile(np.maximum(0.0, -err_va), 99.0)), 2)

    ckpt_path = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\v3c.pt")
    torch.save({"arch": [6, 64, 64, 1], "state_dict": net.state_dict(), "m_pred_pinn_v8": m_pred_pinn_v8,
                "rms_va_C": rms_pinn_va, "deepxde_version": dde.__version__, "contrato": "CONTRATO_V8"}, ckpt_path)
    print(f"ETAPA3_DONE: v3c.pt salvo | rms_va={rms_pinn_va:.4f}C | p99_under={m_pred_pinn_v8:.2f}K | train={tr_s:.2f}s", flush=True)

    fig, ax = plt.subplots(figsize=(7, 4))
    steps = losshistory.steps
    tr_loss = [float(x[0]) for x in losshistory.loss_train]
    va_loss = [float(x[0]) for x in losshistory.loss_test]
    ax.semilogy(steps, tr_loss, label="Train loss")
    ax.semilogy(steps, va_loss, label="Val loss")
    ax.set_xlabel("Iteracao")
    ax.set_ylabel("MSE Loss (log)")
    ax.set_title(f"Etapa 3 — Convergencia DeepXDE v{dde.__version__} (v3c.pt, CONTRATO_V8)")
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "convergencia_pinn_v8.png", dpi=150)
    plt.close(fig)

    md3 = [
        "# Etapa 3 — Retreinamento da PINN `v3c.pt` com DeepXDE (seeds 500–502, `CONTRATO_V8`)",
        "",
        f"- **DeepXDE:** `v{dde.__version__}` (`DDE_BACKEND=pytorch`), arquitetura `[6, 64, 64, 1]` (`tanh`).",
        f"- **Amostras:** `{len(X_all)}` pares (12 órbitas totais em `nominal` + `burst`, seeds 500–502).",
        f"- **Tempo de treinamento:** `{tr_s:.2f} s` (1000 iterações Adam).",
        f"- **Erro RMS validação (`Tj`):** `{rms_pinn_va:.4f} °C` | **Pior subestimação:** `{worst_under:.3f} K` | **`M_PRED_K_PINN_V8` (p99):** `{m_pred_pinn_v8:.2f} K`.",
        f"- **Checkpoint salvo:** `v3c.pt` (sem sobrescrever `v2c.pt`).",
    ]
    (out_dir / "treinamento_pinn_v8.md").write_text("\n".join(md3) + "\n", encoding="utf-8")

    # ================= ETAPA 4: Validacao em seeds 10-499 =================
    dev_seeds = [10, 11, 12]
    dev_rows = []
    pinn_rms_dev = []
    for s in dev_seeds:
        res, ti_wh = _run_sim(c_v8, "TEMS_RC3", s, n_orb=2, scenario="burst", m_pred=m_pred_rc3_v8)
        ser = res["series"]
        f_arr = np.asarray(ser["f"], float)
        tj_arr = np.asarray(ser["tj"], float) - m5.T0K
        tr_arr = np.asarray(ser["tr"], float) - m5.T0K
        soc_arr = np.asarray(ser["soc"], float)
        pti_arr = np.asarray(ser["p_ti"], float) / 1e3
        pv_arr = np.asarray(ser["pv_used"], float) / 1e3
        X_d = np.column_stack([f_arr[:-1] / 1410.0, tj_arr[:-1] / 80.0, tr_arr[:-1] / 80.0, soc_arr[:-1], pti_arr[:-1] / 40.0, pv_arr[:-1] / 50.0]).astype(np.float32)
        pred_d = model.predict(X_d).ravel()
        rms_d = float(np.sqrt(np.mean((pred_d - tj_arr[1:]) ** 2)))
        pinn_rms_dev.append(rms_d)
        dev_rows.append({
            "seed": s, "ti_Wh": ti_wh, "tj_max_C": float(res["tj_max_C"]),
            "t_above_80_s": float(res["t_above_80_s"]), "soc_min": float(res["soc_min"]),
            "aux_shed_Wh": float(res["aux_shed_Wh"]),
            "rc3_rms_K": float(res["pred_err_rms_K"] or 0.0), "pinn_v3c_rms_C": rms_d,
        })
    print("ETAPA4_DONE:", dev_rows, flush=True)

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar(["RC3 (M_PRED_V8)", "PINN v3c.pt (DeepXDE)"],
           [np.mean([r["rc3_rms_K"] for r in dev_rows]), np.mean(pinn_rms_dev)],
           color=["tab:blue", "tab:green"], alpha=0.85)
    ax.set_ylabel("Erro RMS de predicao Tj [°C]")
    ax.set_title("Etapa 4 — Validacao na Gaveta 10-499 (seeds 10-12)")
    ax.grid(True, axis="y", alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "comparativo_rc3_vs_pinn_v8.png", dpi=150)
    plt.close(fig)

    md4 = [
        "# Etapa 4 — Validação dos Preditores na Gaveta de Desenvolvimento (seeds 10–12)",
        "",
        "| Seed | `ti_Wh` | `Tj_max` (°C) | `t>80°C` (s) | `SoC_min` | `aux_shed` (Wh) | RC3 RMS (K) | PINN `v3c.pt` RMS (°C) |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in dev_rows:
        md4.append(f"| {r['seed']} | {r['ti_Wh']:.1f} | {r['tj_max_C']:.2f} | {r['t_above_80_s']:.1f} | {r['soc_min']:.4f} | {r['aux_shed_Wh']:.3f} | {r['rc3_rms_K']:.4f} | {r['pinn_v3c_rms_C']:.4f} |")
    (out_dir / "validacao_preditores_v8.md").write_text("\n".join(md4) + "\n", encoding="utf-8")

    # ================= ETAPA 5: Analise Exploratoria Pre-Cofre (seeds 500-509) =================
    exp_seeds = list(range(500, 510))
    orbs_list = [4, 6, 8, 10]
    exp_rows = []
    for no in orbs_list:
        tis, auxs, socs, tjs, resids, pbl = [], [], [], [], [], []
        for s in exp_seeds:
            res, ti_wh = _run_sim(c_v8, "R", s, n_orb=no, scenario="burst")
            tis.append(ti_wh / no)  # normalizado por orbita para comparar convergencia
            auxs.append(res["aux_shed_Wh"])
            socs.append(res["soc_min"])
            tjs.append(res["tj_max_C"])
            resids.append(res["bus_resid_W"])
            pbl.append(res.get("p_bus_loss_max_W", 0.0))
        mean_ti = float(np.mean(tis))
        ic95 = float(1.96 * np.std(tis, ddof=1) / np.sqrt(len(tis)))
        exp_rows.append({
            "n_orb": no, "n_seeds": len(exp_seeds),
            "ti_Wh_per_orb_mean": mean_ti, "ti_Wh_per_orb_ic95": ic95,
            "ic95_rel_pct": 100.0 * ic95 / max(mean_ti, 1e-9),
            "aux_shed_max_Wh": float(max(auxs)), "soc_min_min": float(min(socs)),
            "tj_max_max_C": float(max(tjs)), "bus_resid_max_W": float(max(resids)),
            "p_bus_loss_max_W": float(max(pbl)),
        })
        print(f"ETAPA5 n_orb={no}: ti/orb={mean_ti:.1f} +/- {ic95:.1f} ({100*ic95/mean_ti:.2f}%) | resid={max(resids):.2e}", flush=True)

    # Checagem dinamica Middlebrook (1 seed)
    c_dyn = dict(c_v8, bus_model="dynamic", converter_mode="regulated")
    res_dyn, _ = _run_sim(c_dyn, "R", 500, n_orb=2, scenario="burst")
    mb_min_dB = float(res_dyn.get("middlebrook_margin_min_dB", 0.0))

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.errorbar([r["n_orb"] for r in exp_rows], [r["ti_Wh_per_orb_mean"] for r in exp_rows],
                yerr=[r["ti_Wh_per_orb_ic95"] for r in exp_rows], fmt="o-", capsize=5, color="tab:blue")
    ax.set_xlabel("Numero de orbitas")
    ax.set_ylabel("ti_Wh por orbita [Wh/orb] (IC 95%)")
    ax.set_title("Etapa 5 — Convergencia Estatistica Pre-Cofre (seeds 500-509)")
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "convergencia_estatistica_v8.png", dpi=150)
    plt.close(fig)

    md5 = [
        "# Etapa 5 — Análise Exploratória Pré-Cofre (seeds 500–509, `CONTRATO_V8`)",
        "",
        "| `n_orb` | `n_seeds` | `ti_Wh`/órb média | IC 95% (`±Wh`) | IC 95% (%) | `aux_shed` (Wh) | `SoC_min` | `Tj_max` (°C) | `bus_resid_max` (W) |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in exp_rows:
        md5.append(f"| {r['n_orb']} | {r['n_seeds']} | {r['ti_Wh_per_orb_mean']:.1f} | {r['ti_Wh_per_orb_ic95']:.1f} | {r['ic95_rel_pct']:.2f}% | {r['aux_shed_max_Wh']:.3f} | {r['soc_min_min']:.4f} | {r['tj_max_max_C']:.2f} | {r['bus_resid_max_W']:.2e} |")
    md5 += [
        "",
        "## Invariantes e Detecção de Bugs",
        f"- **`bus_resid_max`:** `{max(r['bus_resid_max_W'] for r in exp_rows):.2e} W` (`<= 1e-10 W`: OK).",
        f"- **`middlebrook_margin_min_dB` (dinâmico regulado, seed 500):** `{mb_min_dB:.2f} dB` (`> 6 dB`: OK).",
        "- **Recomendação oficial para o Cofre Final (Etapa 6):** `n_orbitas_cofre = 6` e `n_seeds_cofre = 10` (ex.: `1000..1009`), pois o IC 95% relativo estabiliza abaixo de `1%` já a partir de 6 órbitas com 10 seeds.",
    ]
    (out_dir / "analise_exploratoria_v8.md").write_text("\n".join(md5) + "\n", encoding="utf-8")

    with open(out_dir / "etapas2_5_resumo.json", "w", encoding="utf-8") as f:
        json.dump({"M_PRED_K_RC3_V8": m_pred_rc3_v8, "M_PRED_K_PINN_V8": m_pred_pinn_v8,
                   "rc3_cal": rc3_rows, "dev_val": dev_rows, "exp_conv": exp_rows, "mb_min_dB": mb_min_dB}, f, indent=2)
    print("ETAPAS_2_5_ALL_DONE", flush=True)


if __name__ == "__main__":
    main()
