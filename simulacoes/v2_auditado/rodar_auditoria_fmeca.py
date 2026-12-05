"""rodar_auditoria_fmeca.py -- Auditoria FMECA F1-F12 (R vs TEMS_RC3) com tabela, JSON e graficos."""
import json
import math
import os
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from contrato_parametros import FMECA_BASE, PROJETO_1P0
import marco5_tems as m5
import cenarios_fmeca as cf


def _slug(s):
    s = re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
    return s[:28]


def _tempo_recuperacao_orbitas(res, events, T_orb):
    if not events:
        return 0.0
    t_fim = max(e["t_ini"] + e.get("dur", 0.0) for e in events if e.get("ativo", True))
    ser = res.get("series")
    if not ser:
        return 0.0
    t = np.asarray(ser["t"])
    tj_c = np.asarray(ser["tj"]) - m5.T0K
    soc = np.asarray(ser["soc"])
    post = t >= t_fim
    if not np.any(post):
        return 0.0
    viol = (tj_c > 80.0) | (soc < 0.70 - 1e-3)
    post_viol = np.where(post & viol)[0]
    if len(post_viol) == 0:
        return 0.0
    t_last = float(t[post_viol[-1]])
    return max(0.0, (t_last - t_fim) / T_orb)


def _run_one(cen_id, ctrl_name, seed=2000):
    cen = cf.CENARIOS_FMECA[cen_id]
    c = dict(FMECA_BASE)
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
    elif ctrl_name == "TEMS_RC3":
        cfg["ctrl"] = "TEMS"
        cfg["pred"] = m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO)
    else:
        raise ValueError(ctrl_name)
    res = m5.run_closed_loop(cfg)
    aval = cf.avaliar_criterio(cen, res)
    t_rec = _tempo_recuperacao_orbitas(res, cen["events"], p_nom["t_orb"])
    motivos = [k for k, d in aval["detalhes"].items() if not d["ok"]]
    if t_rec > 2.0:
        motivos.append("recuperacao>2orb(%.2f)" % t_rec)
    aprovado = len(motivos) == 0
    row = {
        "scenario_id": cen_id,
        "desc": cen["desc"],
        "controller": ctrl_name,
        "seed": seed,
        "resultado": "OK" if aprovado else "FALHA",
        "motivo_falha": motivos,
        "aux_shed_Wh": round(float(res["aux_shed_Wh"]), 4),
        "tj_max_C": round(float(res["tj_max_C"]), 3),
        "t_above_80_s": round(float(res["t_above_80_s"]), 2),
        "soc_min": round(float(res["soc_min"]), 4),
        "t_soc_below_min_s": round(float(res["t_soc_below_min_s"]), 2),
        "V_cell_min": round(float(res["V_cell_min"]), 4) if "V_cell_min" in res else None,
        "V_cell_max": round(float(res["V_cell_max"]), 4) if "V_cell_max" in res else None,
        "p_bus_loss_max_W": round(float(res.get("p_bus_loss_max_W", 0.0)), 2),
        "tempo_recuperacao_orbitas": round(float(t_rec), 3),
        "fault_events": cen["events"],
    }
    return row, res


def _plot_scenario(cen_id, cen, res_r, res_t, out_dir):
    sr, st = res_r["series"], res_t["series"]
    tr = np.asarray(sr["t"]) / 3600.0
    tt = np.asarray(st["t"]) / 3600.0

    fig, axes = plt.subplots(4, 1, figsize=(10, 9), sharex=True)
    fig.suptitle(f"{cen_id}: {cen['desc']} — R vs TEMS_RC3", fontsize=12, fontweight="bold")

    # 1. Potencia TI e PV
    axes[0].plot(tr, np.asarray(sr["p_ti"]) / 1e3, label="P_TI (R)", color="tab:orange", lw=1.2)
    axes[0].plot(tt, np.asarray(st["p_ti"]) / 1e3, label="P_TI (TEMS_RC3)", color="tab:blue", lw=1.2)
    axes[0].plot(tt, np.asarray(st["pv_used"]) / 1e3, label="PV usado (TEMS)", color="tab:green", ls="--", lw=0.9, alpha=0.7)
    axes[0].set_ylabel("Potencia [kW]")
    axes[0].legend(loc="upper right", fontsize=8, ncol=3)
    axes[0].grid(True, alpha=0.3)

    # 2. SoC
    axes[1].plot(tr, sr["soc"], label="SoC (R)", color="tab:orange", lw=1.2)
    axes[1].plot(tt, st["soc"], label="SoC (TEMS_RC3)", color="tab:blue", lw=1.2)
    axes[1].axhline(0.70, color="red", ls=":", lw=1.0, label="SoC_min (0.70)")
    axes[1].set_ylabel("SoC [-]")
    axes[1].legend(loc="lower right", fontsize=8, ncol=3)
    axes[1].grid(True, alpha=0.3)

    # 3. Tj
    axes[2].plot(tr, np.asarray(sr["tj"]) - m5.T0K, label="Tj (R)", color="tab:orange", lw=1.2)
    axes[2].plot(tt, np.asarray(st["tj"]) - m5.T0K, label="Tj (TEMS_RC3)", color="tab:blue", lw=1.2)
    axes[2].axhline(80.0, color="red", ls=":", lw=1.0, label="Limite 80 C")
    axes[2].set_ylabel("T_j [°C]")
    axes[2].legend(loc="lower right", fontsize=8, ncol=3)
    axes[2].grid(True, alpha=0.3)

    # 4. Aux shed acumulado
    aux_r = np.cumsum(np.asarray(sr["aux_shed"]) * np.asarray(sr["h"])) / 3600.0
    aux_t = np.cumsum(np.asarray(st["aux_shed"]) * np.asarray(st["h"])) / 3600.0
    axes[3].plot(tr, aux_r, label="Aux shed acum. (R)", color="tab:orange", lw=1.2)
    axes[3].plot(tt, aux_t, label="Aux shed acum. (TEMS_RC3)", color="tab:blue", lw=1.2)
    axes[3].set_ylabel("Aux shed [Wh]")
    axes[3].set_xlabel("Tempo [h]")
    axes[3].legend(loc="upper left", fontsize=8)
    axes[3].grid(True, alpha=0.3)

    # Sombrear periodos de falha em vermelho
    for ev in cen["events"]:
        if ev.get("ativo", True):
            t0 = ev["t_ini"] / 3600.0
            t1 = (ev["t_ini"] + ev.get("dur", 0.0)) / 3600.0
            for ax in axes:
                ax.axvspan(t0, t1, color="red", alpha=0.12)
                ax.axvline(t0, color="red", ls="--", lw=0.7, alpha=0.6)
                ax.axvline(t1, color="red", ls="--", lw=0.7, alpha=0.6)

    plt.tight_layout()
    num = int(cen_id[1:])
    fname = f"F{num:02d}_{_slug(cen['desc'])}_R_vs_TEMS.png"
    fpath = out_dir / fname
    fig.savefig(fpath, dpi=150)
    plt.close(fig)
    return fname


def main():
    base = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados")
    fig_dir = base / "figuras_fmeca"
    fig_dir.mkdir(parents=True, exist_ok=True)

    # 1. Neutralidade
    c_ref = dict(PROJETO_1P0)
    c_fm0 = dict(FMECA_BASE, r_bus_mohm=0.0, fault_events=[])
    rn0 = m5.run_closed_loop({"contrato": c_ref, "ctrl": "R", "seed": 2000, "t_end": 300.0})
    rn1 = m5.run_closed_loop({"contrato": c_fm0, "ctrl": "R", "seed": 2000, "t_end": 300.0, "fault_events": []})
    neutral_ok = (abs(rn0["tj_max_C"] - rn1["tj_max_C"]) < 1e-9) and (abs(rn0["soc_min"] - rn1["soc_min"]) < 1e-9)

    rows = []
    figs = []
    for cen_id in [f"F{i}" for i in range(1, 13)]:
        cen = cf.CENARIOS_FMECA[cen_id]
        row_r, res_r = _run_one(cen_id, "R", seed=2000)
        row_t, res_t = _run_one(cen_id, "TEMS_RC3", seed=2000)
        rows.extend([row_r, row_t])
        figs.append(_plot_scenario(cen_id, cen, res_r, res_t, fig_dir))
        print(f"{cen_id}: R={row_r['resultado']} (Tj={row_r['tj_max_C']}, SoC={row_r['soc_min']}, aux={row_r['aux_shed_Wh']}) | "
              f"TEMS_RC3={row_t['resultado']} (Tj={row_t['tj_max_C']}, SoC={row_t['soc_min']}, aux={row_t['aux_shed_Wh']})", flush=True)

    # Salvar JSON
    json_path = base / "fmeca_f1_f12_R_vs_TEMS.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump({"neutralidade_ok": neutral_ok, "resultados": rows, "figuras": figs}, f, indent=2)

    # Salvar Markdown
    md_lines = [
        "# Auditoria FMECA F1–F12 — R vs TEMS_RC3 (seed 2000)",
        "",
        f"- **Neutralidade (`fault_events=[]`):** {'OK' if neutral_ok else 'FALHA'}",
        "",
        "| ID | Descricao | Ctrl | Tj_max (C) | t>80C (s) | SoC_min | Aux_shed (Wh) | V_cell_min (V) | V_cell_max (V) | P_bus_loss_max (W) | Recup (orb) | Status | Motivos |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for r in rows:
        vmin = f"{r['V_cell_min']:.3f}" if r["V_cell_min"] is not None else "-"
        vmax = f"{r['V_cell_max']:.3f}" if r["V_cell_max"] is not None else "-"
        mot = ", ".join(r["motivo_falha"]) if r["motivo_falha"] else "-"
        md_lines.append(
            f"| {r['scenario_id']} | {r['desc']} | {r['controller']} | {r['tj_max_C']:.2f} | {r['t_above_80_s']:.1f} | "
            f"{r['soc_min']:.4f} | {r['aux_shed_Wh']:.3f} | {vmin} | {vmax} | {r['p_bus_loss_max_W']:.1f} | "
            f"{r['tempo_recuperacao_orbitas']:.2f} | {r['resultado']} | {mot} |"
        )
    md_path = base / "fmeca_f1_f12_R_vs_TEMS.md"
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(md_lines) + "\n")

    print(f"DONE: neutralidade={neutral_ok} | json={json_path} | md={md_path} | figs={len(figs)}")


if __name__ == "__main__":
    main()
