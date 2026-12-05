"""rodar_fechamento_f2_f3.py -- FASE 2 (Cofre v8) + FASE 3 (FMECA v7/v8 com barramento dinamico e OISL)."""
import json
from pathlib import Path
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from contrato_parametros import CONTRATO_V3, CONTRATO_V7, CONTRATO_V8
import marco5_tems as m5
import cenarios_fmeca as cf


def run_cofre(c, ctrl_name, seeds=(1000, 1001, 1002), n_orb=3):
    rows = []
    for s in seeds:
        cfg = m5.scenario_cfg("burst", s, c, n_orb=n_orb, sensor="calibrado")
        cfg["series"] = True
        if ctrl_name == "R":
            cfg["ctrl"] = "R"
        else:
            cfg["ctrl"] = "TEMS"
            cfg["pred"] = m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO)
        res = m5.run_closed_loop(cfg)
        ser = res["series"]
        ti_wh = float(np.sum(np.asarray(ser["p_ti"]) * np.asarray(ser["h"])) / 3600.0)
        rows.append({
            "seed": s,
            "ti_Wh": ti_wh,
            "aux_shed_Wh": float(res["aux_shed_Wh"]),
            "soc_min": float(res["soc_min"]),
            "tj_max_C": float(res["tj_max_C"]),
            "t_above_80_s": float(res["t_above_80_s"]),
            "V_cell_min": float(res.get("V_cell_min", 3.6)),
            "V_cell_max": float(res.get("V_cell_max", 3.6)),
            "p_bus_loss_max_W": float(res.get("p_bus_loss_max_W", 0.0)),
            "alpha_local_mean": float(res.get("alpha_local_mean", 1.0)),
        })
    return {
        "ti_Wh_mean": float(np.mean([r["ti_Wh"] for r in rows])),
        "ti_Wh_std": float(np.std([r["ti_Wh"] for r in rows], ddof=1)) if len(rows) > 1 else 0.0,
        "aux_shed_Wh_total": float(np.sum([r["aux_shed_Wh"] for r in rows])),
        "soc_min": float(np.min([r["soc_min"] for r in rows])),
        "tj_max_C": float(np.max([r["tj_max_C"] for r in rows])),
        "t_above_80_s": float(np.max([r["t_above_80_s"] for r in rows])),
        "V_cell_min": float(np.min([r["V_cell_min"] for r in rows])),
        "V_cell_max": float(np.max([r["V_cell_max"] for r in rows])),
        "p_bus_loss_max_W": float(np.max([r["p_bus_loss_max_W"] for r in rows])),
        "alpha_local_mean": float(np.mean([r["alpha_local_mean"] for r in rows])),
    }


def main():
    out_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\final")
    fm_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\fmeca_v7v8")
    out_dir.mkdir(parents=True, exist_ok=True)
    fm_dir.mkdir(parents=True, exist_ok=True)

    # FASE 2: Cofre v8 (seeds 1000-1002, 3 orbitas)
    cofre = {
        "R": run_cofre(dict(CONTRATO_V3), "R"),
        "TEMS_RC3_v3": run_cofre(dict(CONTRATO_V3), "TEMS_RC3"),
        "TEMS_RC3_OISL_v8": run_cofre(dict(CONTRATO_V8, use_constellation=True), "TEMS_RC3"),
    }
    with open(out_dir / "cofre_v8_R_vs_TEMS_vs_TEMS_OISL.json", "w", encoding="utf-8") as f:
        json.dump(cofre, f, indent=2)

    md_c = [
        "# Campanha Cofre v8 (seeds 1000–1002, `burst`, 3 órbitas)",
        "",
        "| Controlador | `ti_Wh` (média ± dp) | `aux_shed` (Wh) | `SoC_min` | `Tj_max` (°C) | `t>80°C` (s) | `V_cell` [min, max] (V) | `P_bus_loss_max` (W) | `alpha_local` |",
        "|---|---|---|---|---:|---:|---|---:|---:|",
    ]
    for k, v in cofre.items():
        md_c.append(f"| {k} | {v['ti_Wh_mean']:.1f} ± {v['ti_Wh_std']:.1f} | {v['aux_shed_Wh_total']:.3f} | {v['soc_min']:.4f} | {v['tj_max_C']:.2f} | {v['t_above_80_s']:.1f} | [{v['V_cell_min']:.3f}, {v['V_cell_max']:.3f}] | {v['p_bus_loss_max_W']:.1f} | {v['alpha_local_mean']:.3f} |")
    (out_dir / "cofre_v8_R_vs_TEMS_vs_TEMS_OISL.md").write_text("\n".join(md_c) + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(7, 4))
    ks = list(cofre.keys())
    ax.bar(ks, [cofre[k]["ti_Wh_mean"] for k in ks], yerr=[cofre[k]["ti_Wh_std"] for k in ks], capsize=5, color=["tab:orange", "tab:blue", "tab:green"], alpha=0.85)
    ax.set_ylabel("ti_Wh [Wh]")
    ax.set_title("Cofre v8 (seeds 1000-1002): R vs TEMS v3 vs TEMS+OISL")
    ax.grid(True, axis="y", alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "comparativo_cofre_v8.png", dpi=150)
    plt.close(fig)
    print("COFRE_V8_OK", flush=True)

    # FASE 3: FMECA F1-F12 com barramento estatico/dinamico (regulado/mppt) e com/sem OISL (1 orbita, seed 2000)
    configs = [
        ("static_noOISL", dict(CONTRATO_V8, bus_model="static", use_constellation=False)),
        ("dyn_reg_noOISL", dict(CONTRATO_V8, bus_model="dynamic", converter_mode="regulated", use_constellation=False)),
        ("dyn_mppt_noOISL", dict(CONTRATO_V8, bus_model="dynamic", converter_mode="mppt", use_constellation=False)),
        ("dyn_reg_OISL", dict(CONTRATO_V8, bus_model="dynamic", converter_mode="regulated", use_constellation=True)),
    ]
    fm_rows = []
    for cen_id in [f"F{i}" for i in range(1, 13)]:
        cen = cf.CENARIOS_FMECA[cen_id]
        for cname, c_cfg in configs:
            res = m5.run_closed_loop({"contrato": c_cfg, "ctrl": "R", "seed": 2000, "n_orb": 1, "fault_events": cen["events"]})
            aval = cf.avaliar_criterio(cen, res)
            fm_rows.append({
                "scenario_id": cen_id, "config": cname, "resultado": "OK" if aval["aprovado"] else "FALHA",
                "tj_max_C": round(float(res["tj_max_C"]), 2), "soc_min": round(float(res["soc_min"]), 4),
                "aux_shed_Wh": round(float(res["aux_shed_Wh"]), 3),
                "v_bus_min": round(float(res.get("v_bus_min", 400.0)), 2),
                "v_bus_max": round(float(res.get("v_bus_max", 400.0)), 2),
                "mb_min_dB": round(float(res.get("middlebrook_margin_min_dB", 99.0)), 2),
            })

    with open(out_dir / "fmeca_f1_f12_v7v8.json", "w", encoding="utf-8") as f:
        json.dump(fm_rows, f, indent=2)

    md_f = [
        "# FMECA Completo v7/v8 — Barramento Estático/Dinâmico e OISL (F1–F12, seed 2000)",
        "",
        "| ID | Config | `Tj_max` (°C) | `SoC_min` | `Aux_shed` (Wh) | `V_bus` [min, max] (V) | Middlebrook mín (dB) | Status |",
        "|---|---|---:|---:|---:|---|---:|---|",
    ]
    for r in fm_rows:
        mb_s = f"{r['mb_min_dB']:.2f}" if r["mb_min_dB"] < 90.0 else "N/A"
        md_f.append(f"| {r['scenario_id']} | {r['config']} | {r['tj_max_C']:.2f} | {r['soc_min']:.4f} | {r['aux_shed_Wh']:.3f} | [{r['v_bus_min']:.1f}, {r['v_bus_max']:.1f}] | {mb_s} | {r['resultado']} |")
    (out_dir / "fmeca_f1_f12_v7v8.md").write_text("\n".join(md_f) + "\n", encoding="utf-8")

    # Figura resumo FMECA v7/v8 (taxa de OK por config)
    fig, ax = plt.subplots(figsize=(7, 4))
    cnames = [x[0] for x in configs]
    oks = [sum(1 for r in fm_rows if r["config"] == cn and r["resultado"] == "OK") for cn in cnames]
    ax.bar(cnames, oks, color=["tab:gray", "tab:blue", "tab:orange", "tab:green"], alpha=0.85)
    ax.set_ylim(0, 12.5)
    ax.set_ylabel("Cenarios OK (de 12)")
    ax.set_title("FMECA F1-F12 v7/v8: Aprovacao por Configuracao")
    ax.grid(True, axis="y", alpha=0.3)
    plt.tight_layout()
    fig.savefig(fm_dir / "fmeca_v7v8_aprovacao.png", dpi=150)
    plt.close(fig)
    print("FMECA_V7V8_OK:", dict(zip(cnames, oks)), flush=True)


if __name__ == "__main__":
    main()
