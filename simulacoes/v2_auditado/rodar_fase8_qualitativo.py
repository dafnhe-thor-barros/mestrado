"""rodar_fase8_qualitativo.py -- Fase 8: Analise integrada de ganhos qualitativos + constelacao 20+2 OISL."""
import csv
import json
from pathlib import Path
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from contrato_parametros import CONTRATO_V3, CONTRATO_V8
import marco5_tems as m5
import cenarios_fmeca as cf
from modelo_constelacao import OISLNetwork, constellation_fault_mitigation, oisl_energy_cost


def _run(c, ctrl_name, n_orb=2, seed=2000, events=None, demand_burst=False):
    cfg = {"contrato": c, "seed": seed, "n_orb": n_orb, "series": True}
    if events:
        cfg["fault_events"] = events
    if demand_burst:
        t_end = n_orb * m5.T_ORB
        cfg["demand"], cfg["event_times"] = m5.make_demand(c, seed, t_end, 4)
    if ctrl_name == "R":
        cfg["ctrl"] = "R"
    else:
        cfg["ctrl"] = "TEMS"
        cfg["pred"] = m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO)
    res = m5.run_closed_loop(cfg)
    ser = res["series"]
    h = np.asarray(ser["h"])
    ti_wh = float(np.sum(np.asarray(ser["p_ti"]) * h) / 3600.0)
    soc = np.asarray(ser["soc"])
    # Throughput-Ah equivalente (ciclos equivalentes por orbita)
    d_soc_dis = float(np.sum(np.maximum(0.0, soc[:-1] - soc[1:])))
    cycles_per_orbit = d_soc_dis / max(n_orb, 1)
    orbits_per_year = 365.25 * 86400.0 / m5.T_ORB
    cycles_per_year = cycles_per_orbit * orbits_per_year
    f_mean = float(np.sum(np.asarray(ser["f"]) * h) / np.sum(h))
    # Throughput computacional: 100 modulos x 624 TOPS @ 1410 MHz => proporcional a f_mean/1410
    tops_mean = 62400.0 * (f_mean / 1410.0)
    gops_mean = tops_mean * 1e3
    # Estimativa ilustrativa de tokens/s (ex.: modelo 70B FP8 ~140 GFLOP/token)
    tokens_s = gops_mean / 140.0
    p_ti_mean = float(np.sum(np.asarray(ser["p_ti"]) * h) / np.sum(h))
    eff_gops_w = gops_mean / max(p_ti_mean, 1.0)
    return {
        "ti_Wh": round(ti_wh, 2),
        "tj_max_C": round(float(res["tj_max_C"]), 2),
        "t_above_80_s": round(float(res["t_above_80_s"]), 2),
        "soc_min": round(float(res["soc_min"]), 4),
        "aux_shed_Wh": round(float(res["aux_shed_Wh"]), 3),
        "cycles_year": round(cycles_per_year, 1),
        "latency_ms": round(float(res["decision_ms_mean"]), 3),
        "throughput_GOPS": round(gops_mean, 1),
        "tokens_per_second": round(tokens_s, 1),
        "efficiency_GOPS_per_W": round(eff_gops_w, 2),
        "alpha_local_mean": round(float(res.get("alpha_local_mean", 1.0)), 3),
    }


def _save_csv_md(out_dir, name, rows):
    keys = list(rows[0].keys())
    with open(out_dir / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    lines = ["| " + " | ".join(keys) + " |", "| " + " | ".join(["---"] * len(keys)) + " |"]
    for r in rows:
        lines.append("| " + " | ".join(str(r[k]) for k in keys) + " |")
    (out_dir / f"{name}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    out_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\final")
    out_dir.mkdir(parents=True, exist_ok=True)

    c_v3 = dict(CONTRATO_V3)
    c_v8 = dict(CONTRATO_V8, use_constellation=True)

    # 1. Nominal (2 orbitas)
    nom_r = _run(c_v3, "R", n_orb=2)
    nom_t = _run(c_v3, "TEMS_RC3", n_orb=2)
    nom_c = _run(c_v8, "TEMS_RC3", n_orb=2)

    # 2. F1 eclipse longo e F10 PV -30%
    f1_r = _run(c_v3, "R", n_orb=2, events=cf.CENARIOS_FMECA["F1"]["events"])
    f1_t = _run(c_v3, "TEMS_RC3", n_orb=2, events=cf.CENARIOS_FMECA["F1"]["events"])
    f1_c = _run(c_v8, "TEMS_RC3", n_orb=2, events=cf.CENARIOS_FMECA["F1"]["events"])

    f10_r = _run(c_v3, "R", n_orb=2, events=cf.CENARIOS_FMECA["F10"]["events"])
    f10_t = _run(c_v3, "TEMS_RC3", n_orb=2, events=cf.CENARIOS_FMECA["F10"]["events"])
    f10_c = _run(c_v8, "TEMS_RC3", n_orb=2, events=cf.CENARIOS_FMECA["F10"]["events"])

    # 3. Carga variavel (burst)
    bst_r = _run(c_v3, "R", n_orb=2, demand_burst=True)
    bst_t = _run(c_v3, "TEMS_RC3", n_orb=2, demand_burst=True)
    bst_c = _run(c_v8, "TEMS_RC3", n_orb=2, demand_burst=True)

    # 4. Falha de 1 no da constelacao 20+2
    net = OISLNetwork()
    mit = constellation_fault_mitigation(failed_node_id=3, nodes=net.nodes)
    oisl_10gb = oisl_energy_cost(10e9 * 8, distance_km=2000.0)

    # Tabela 1: Vida util
    cyc_r = nom_r["cycles_year"]
    vida_rows = [
        {"controlador": "R (reativo)", "ciclos_eq_ano": nom_r["cycles_year"], "reducao_ciclos_pct": 0.0, "soc_min": nom_r["soc_min"]},
        {"controlador": "TEMS_RC3 v3 (local)", "ciclos_eq_ano": nom_t["cycles_year"], "reducao_ciclos_pct": round(100.0 * (1.0 - nom_t["cycles_year"] / max(cyc_r, 1e-9)), 2), "soc_min": nom_t["soc_min"]},
        {"controlador": "TEMS_RC3 + OISL (v8)", "ciclos_eq_ano": nom_c["cycles_year"], "reducao_ciclos_pct": round(100.0 * (1.0 - nom_c["cycles_year"] / max(cyc_r, 1e-9)), 2), "soc_min": nom_c["soc_min"]},
    ]
    _save_csv_md(out_dir, "comparativo_vida_util", vida_rows)

    # Tabela 2: Falhas (F1 e F10 + falha de no)
    falhas_rows = [
        {"cenario": "F1_eclipse_2400s", "controlador": "R", "aux_shed_Wh": f1_r["aux_shed_Wh"], "tj_max_C": f1_r["tj_max_C"], "soc_min": f1_r["soc_min"]},
        {"cenario": "F1_eclipse_2400s", "controlador": "TEMS_v3", "aux_shed_Wh": f1_t["aux_shed_Wh"], "tj_max_C": f1_t["tj_max_C"], "soc_min": f1_t["soc_min"]},
        {"cenario": "F1_eclipse_2400s", "controlador": "TEMS+OISL", "aux_shed_Wh": f1_c["aux_shed_Wh"], "tj_max_C": f1_c["tj_max_C"], "soc_min": f1_c["soc_min"]},
        {"cenario": "F10_pv_-30pct", "controlador": "R", "aux_shed_Wh": f10_r["aux_shed_Wh"], "tj_max_C": f10_r["tj_max_C"], "soc_min": f10_r["soc_min"]},
        {"cenario": "F10_pv_-30pct", "controlador": "TEMS_v3", "aux_shed_Wh": f10_t["aux_shed_Wh"], "tj_max_C": f10_t["tj_max_C"], "soc_min": f10_t["soc_min"]},
        {"cenario": "F10_pv_-30pct", "controlador": "TEMS+OISL", "aux_shed_Wh": f10_c["aux_shed_Wh"], "tj_max_C": f10_c["tj_max_C"], "soc_min": f10_c["soc_min"]},
    ]
    _save_csv_md(out_dir, "comparativo_falhas", falhas_rows)

    # Tabela 3: Latencia e throughput
    lat_rows = [
        {"controlador": "R (reativo)", "latency_ms": nom_r["latency_ms"], "throughput_GOPS": nom_r["throughput_GOPS"], "tokens_per_second": nom_r["tokens_per_second"], "efficiency_GOPS_per_W": nom_r["efficiency_GOPS_per_W"]},
        {"controlador": "TEMS_RC3 v3", "latency_ms": nom_t["latency_ms"], "throughput_GOPS": nom_t["throughput_GOPS"], "tokens_per_second": nom_t["tokens_per_second"], "efficiency_GOPS_per_W": nom_t["efficiency_GOPS_per_W"]},
        {"controlador": "TEMS+OISL (local)", "latency_ms": nom_c["latency_ms"], "throughput_GOPS": nom_c["throughput_GOPS"], "tokens_per_second": nom_c["tokens_per_second"], "efficiency_GOPS_per_W": nom_c["efficiency_GOPS_per_W"]},
    ]
    _save_csv_md(out_dir, "comparativo_latencia_throughput", lat_rows)

    # Tabela 4: Coordenacao de cargas (burst)
    coord_rows = [
        {"controlador": "R (reativo)", "ti_Wh_burst": bst_r["ti_Wh"], "tj_max_C": bst_r["tj_max_C"], "alpha_local_mean": 1.0, "aux_shed_Wh": bst_r["aux_shed_Wh"]},
        {"controlador": "TEMS_RC3 v3", "ti_Wh_burst": bst_t["ti_Wh"], "tj_max_C": bst_t["tj_max_C"], "alpha_local_mean": 1.0, "aux_shed_Wh": bst_t["aux_shed_Wh"]},
        {"controlador": "TEMS+OISL (v8)", "ti_Wh_burst": bst_c["ti_Wh"], "tj_max_C": bst_c["tj_max_C"], "alpha_local_mean": bst_c["alpha_local_mean"], "aux_shed_Wh": bst_c["aux_shed_Wh"]},
    ]
    _save_csv_md(out_dir, "comparativo_coordenacao_cargas", coord_rows)

    # Figuras PNG
    for fname, title, labels, vals, ylabel in (
        ("fig_vida_util.png", "Ciclos Equivalentes Anuais do BESS", [r["controlador"] for r in vida_rows], [r["ciclos_eq_ano"] for r in vida_rows], "Ciclos eq./ano"),
        ("fig_falhas_f1.png", "Corte Auxiliar em F1 (Eclipse 2400 s)", ["R", "TEMS v3", "TEMS+OISL"], [f1_r["aux_shed_Wh"], f1_t["aux_shed_Wh"], f1_c["aux_shed_Wh"]], "Aux shed [Wh]"),
        ("fig_throughput.png", "Throughput Computacional (GOPS)", [r["controlador"] for r in lat_rows], [r["throughput_GOPS"] for r in lat_rows], "GOPS"),
        ("fig_coordenacao_burst.png", "Energia Util em Carga Variavel (Burst)", [r["controlador"] for r in coord_rows], [r["ti_Wh_burst"] for r in coord_rows], "ti_Wh [Wh]"),
    ):
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.bar(labels, vals, color=["tab:orange", "tab:blue", "tab:green"], alpha=0.85)
        ax.set_title(title)
        ax.set_ylabel(ylabel)
        ax.grid(True, axis="y", alpha=0.3)
        plt.tight_layout()
        fig.savefig(out_dir / fname, dpi=150)
        plt.close(fig)

    with open(out_dir / "fase8_resumo.json", "w", encoding="utf-8") as f:
        json.dump({"vida_util": vida_rows, "falhas": falhas_rows, "latencia_throughput": lat_rows,
                   "coordenacao": coord_rows, "falha_no_constelacao": mit, "oisl_10GB": oisl_10gb}, f, indent=2)
    print("VIDA_UTIL:", vida_rows)
    print("FALHAS_F1:", [f1_r["aux_shed_Wh"], f1_t["aux_shed_Wh"], f1_c["aux_shed_Wh"]])
    print("FALHAS_F10:", [f10_r["aux_shed_Wh"], f10_t["aux_shed_Wh"], f10_c["aux_shed_Wh"]])
    print("FALHA_NO:", mit)
    print("FASE8_DONE")


if __name__ == "__main__":
    main()
