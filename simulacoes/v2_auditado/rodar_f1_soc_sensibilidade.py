"""rodar_f1_soc_sensibilidade.py -- Sensibilidade exploratoria F1 (t_ecl=2400 s) com SoC_min=0.20 (runtime deepcopy)."""
import copy
import json
from pathlib import Path
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from contrato_parametros import CONTRATO_V3
import marco5_tems as m5
import cenarios_fmeca as cf


def run_f1(ctrl_name, seed=2000):
    c = copy.deepcopy(CONTRATO_V3)
    c["soc_min"] = 0.20  # exploratorio em runtime; NAO altera CONTRATO_V3
    cen = cf.CENARIOS_FMECA["F1"]
    p_nom = m5._merge(m5.plant_par(c))
    cfg = {
        "contrato": c,
        "seed": seed,
        "n_orb": cen["n_orb"],
        "fault_events": cen["events"],
        "series": True,
    }
    if ctrl_name == "R":
        cfg["ctrl"] = "R"
    else:
        cfg["ctrl"] = "TEMS"
        cfg["pred"] = m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO)
    res = m5.run_closed_loop(cfg)
    ser = res["series"]
    h = np.asarray(ser["h"])
    ti_wh = float(np.sum(np.asarray(ser["p_ti"]) * h) / 3600.0)
    pv_wh = float(np.sum(np.asarray(ser["pv_used"]) * h) / 3600.0)
    t = np.asarray(ser["t"])
    soc = np.asarray(ser["soc"])
    tj_c = np.asarray(ser["tj"]) - m5.T0K
    t_fim = max(e["t_ini"] + e.get("dur", 0.0) for e in cen["events"])
    post = t >= t_fim
    viol = (tj_c > 80.0) | (soc < 0.20 - 1e-3)
    pv_idx = np.where(post & viol)[0]
    t_rec = max(0.0, (float(t[pv_idx[-1]]) - t_fim) / p_nom["t_orb"]) if len(pv_idx) else 0.0
    row = {
        "controller": ctrl_name,
        "seed": seed,
        "soc_min_cfg": 0.20,
        "soc_min_real": round(float(res["soc_min"]), 4),
        "aux_shed_Wh": round(float(res["aux_shed_Wh"]), 4),
        "tj_max_C": round(float(res["tj_max_C"]), 3),
        "t_above_80_s": round(float(res["t_above_80_s"]), 2),
        "V_cell_min": round(float(res["V_cell_min"]), 4) if "V_cell_min" in res else None,
        "V_cell_max": round(float(res["V_cell_max"]), 4) if "V_cell_max" in res else None,
        "p_bus_loss_max_W": round(float(res.get("p_bus_loss_max_W", 0.0)), 2),
        "tempo_recuperacao_orbitas": round(float(t_rec), 3),
        "energia_computacional_Wh": round(ti_wh, 2),
        "energia_renovavel_Wh": round(pv_wh, 2),
    }
    return row, res


def main():
    out_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\v3")
    fig_dir = out_dir / "figuras_fmeca_v3"
    fig_dir.mkdir(parents=True, exist_ok=True)

    row_r, res_r = run_f1("R")
    row_t, res_t = run_f1("TEMS_RC3")
    rows = [row_r, row_t]

    # Plot
    sr, st = res_r["series"], res_t["series"]
    tr, tt = np.asarray(sr["t"]) / 3600.0, np.asarray(st["t"]) / 3600.0
    fig, axes = plt.subplots(4, 1, figsize=(10, 9), sharex=True)
    fig.suptitle("F1 (Eclipse 2400 s) — Sensibilidade Exploratoria SoC_min = 20%: R vs TEMS_RC3 v3", fontsize=11, fontweight="bold")

    axes[0].plot(tr, sr["soc"], label="SoC (R)", color="tab:orange", lw=1.2)
    axes[0].plot(tt, st["soc"], label="SoC (TEMS_RC3 v3)", color="tab:blue", lw=1.2)
    axes[0].axhline(0.70, color="gray", ls="--", lw=0.9, label="SoC_min nominal (0.70)")
    axes[0].axhline(0.20, color="red", ls=":", lw=1.0, label="SoC_min exploratorio (0.20)")
    im_r = int(np.argmin(sr["soc"]))
    im_t = int(np.argmin(st["soc"]))
    axes[0].scatter([tr[im_r]], [sr["soc"][im_r]], color="tab:orange", zorder=5)
    axes[0].scatter([tt[im_t]], [st["soc"][im_t]], color="tab:blue", zorder=5)
    axes[0].set_ylabel("SoC [-]")
    axes[0].legend(loc="lower right", fontsize=8, ncol=2)
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(tr, np.asarray(sr["pv_used"]) / 1e3, label="PV usado (R)", color="tab:orange", lw=1.1)
    axes[1].plot(tt, np.asarray(st["pv_used"]) / 1e3, label="PV usado (TEMS)", color="tab:green", ls="--", lw=1.1)
    axes[1].set_ylabel("PV [kW]")
    axes[1].legend(loc="upper right", fontsize=8)
    axes[1].grid(True, alpha=0.3)

    axes[2].plot(tr, np.asarray(sr["p_ti"]) / 1e3, label="P_TI (R)", color="tab:orange", lw=1.2)
    axes[2].plot(tt, np.asarray(st["p_ti"]) / 1e3, label="P_TI (TEMS_RC3 v3)", color="tab:blue", lw=1.2)
    axes[2].set_ylabel("P_TI [kW]")
    axes[2].legend(loc="upper right", fontsize=8)
    axes[2].grid(True, alpha=0.3)

    axes[3].plot(tr, np.asarray(sr["tj"]) - m5.T0K, label="Tj (R)", color="tab:orange", lw=1.2)
    axes[3].plot(tt, np.asarray(st["tj"]) - m5.T0K, label="Tj (TEMS_RC3 v3)", color="tab:blue", lw=1.2)
    axes[3].axhline(80.0, color="red", ls=":", lw=1.0, label="Limite 80 C")
    axes[3].set_ylabel("T_j [°C]")
    axes[3].set_xlabel("Tempo [h]")
    axes[3].legend(loc="lower right", fontsize=8)
    axes[3].grid(True, alpha=0.3)

    for ax in axes:
        ax.axvspan(0.0, 12000.0 / 3600.0, color="red", alpha=0.08)

    plt.tight_layout()
    fig_path = fig_dir / "F01_SoCmin20_R_vs_TEMS.png"
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)

    # JSON
    json_path = out_dir / "f1_soc_sensibilidade_20pct.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump({"nota": "Exploratorio: SoC_min=0.20 viola janela VES16 [0.70, 0.95]", "resultados": rows, "figura": str(fig_path)}, f, indent=2)

    # Markdown
    md = [
        "# Sensibilidade Exploratória F1 (`t_ecl = 2400 s`) com `SoC_min = 20%`",
        "",
        "> **Nota crítica:** rodada puramente exploratória (`soc_min = 0.20` em cópia de runtime; `CONTRATO_V3` permanece com `0.70`).",
        "",
        "| Controlador | `SoC_min` real | `aux_shed_Wh` | `Tj_max` (°C) | `t>80°C` (s) | `V_cell_min` (V) | `V_cell_max` (V) | `P_bus_loss_max` (W) | Recup (orb) | `ti_Wh` | `pv_Wh` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        md.append(f"| {r['controller']} | {r['soc_min_real']:.4f} | {r['aux_shed_Wh']:.3f} | {r['tj_max_C']:.2f} | {r['t_above_80_s']:.1f} | {r['V_cell_min']:.3f} | {r['V_cell_max']:.3f} | {r['p_bus_loss_max_W']:.1f} | {r['tempo_recuperacao_orbitas']:.2f} | {r['energia_computacional_Wh']:.1f} | {r['energia_renovavel_Wh']:.1f} |")
    md_path = out_dir / "f1_soc_sensibilidade_20pct.md"
    md_path.write_text("\n".join(md) + "\n", encoding="utf-8")

    for r in rows:
        print(r)
    print("DONE:", md_path, json_path, fig_path)


if __name__ == "__main__":
    main()
