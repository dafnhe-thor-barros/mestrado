"""rodar_fase65.py -- Fase 6.5: Comparacao F1 (baseline v3 vs W=2400 s vs preempcao/offload OISL)."""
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


def run_f1_case(label, w_s=600.0, offload_oisl=False, seed=2000):
    c = copy.deepcopy(CONTRATO_V3)
    c["w_s"] = float(w_s)
    cen = cf.CENARIOS_FMECA["F1"]
    p_nom = m5._merge(m5.plant_par(c))
    cfg = {
        "contrato": c,
        "ctrl": "TEMS",
        "pred": m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO),
        "seed": seed,
        "n_orb": 2,
        "fault_events": cen["events"],
        "series": True,
    }
    if offload_oisl:
        # Prototipo OISL: durante eclipse estendido, transfere carga de IA para nos vizinhos (reduz f_dem para f_min)
        p_ecl = dict(p_nom, t_ecl=2400.0)
        cfg["demand"] = lambda t: c["f_min"] if m5.env_eclipse(t, p_ecl) else c["f_max"]
    res = m5.run_closed_loop(cfg)
    ser = res["series"]
    ti_wh = float(np.sum(np.asarray(ser["p_ti"]) * np.asarray(ser["h"])) / 3600.0)
    return {
        "caso": label,
        "w_s": w_s,
        "offload_oisl": offload_oisl,
        "ti_Wh": round(ti_wh, 2),
        "tj_max_C": round(float(res["tj_max_C"]), 3),
        "soc_min": round(float(res["soc_min"]), 4),
        "aux_shed_Wh": round(float(res["aux_shed_Wh"]), 3),
    }, res


def main():
    out_dir = Path(r"D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado\resultados\fase65")
    out_dir.mkdir(parents=True, exist_ok=True)

    r_base, res_base = run_f1_case("v3_baseline (W=600s)", w_s=600.0, offload_oisl=False)
    r_w2400, res_w2400 = run_f1_case("W=2400s (sem offload)", w_s=2400.0, offload_oisl=False)
    r_oisl, res_oisl = run_f1_case("Preempcao/Offload OISL", w_s=600.0, offload_oisl=True)
    rows = [r_base, r_w2400, r_oisl]

    for r in rows:
        print(r, flush=True)

    with open(out_dir / "fase65_f1_comparativo.json", "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=2)

    # Figura comparativa
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    fig.suptitle("Fase 6.5 — F1 (Eclipse 2400 s): Baseline v3 vs W=2400 s vs Preempcao/Offload OISL", fontsize=11, fontweight="bold")
    for lbl, res, col in (("v3 baseline (W=600s)", res_base, "tab:orange"),
                          ("W=2400s (sem offload)", res_w2400, "tab:blue"),
                          ("Preempcao/Offload OISL", res_oisl, "tab:green")):
        ser = res["series"]
        t_h = np.asarray(ser["t"]) / 3600.0
        axes[0].plot(t_h, ser["soc"], label=lbl, color=col, lw=1.3)
        aux_ac = np.cumsum(np.asarray(ser["aux_shed"]) * np.asarray(ser["h"])) / 3600.0
        axes[1].plot(t_h, aux_ac, label=lbl, color=col, lw=1.3)
    axes[0].axhline(0.70, color="red", ls=":", lw=1.0, label="SoC_min (0.70)")
    axes[0].set_ylabel("SoC [-]")
    axes[0].legend(loc="lower right", fontsize=8)
    axes[0].grid(True, alpha=0.3)
    axes[1].set_ylabel("Aux shed acumulado [Wh]")
    axes[1].set_xlabel("Tempo [h]")
    axes[1].legend(loc="upper left", fontsize=8)
    axes[1].grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(out_dir / "comparativo_f1_fase65.png", dpi=150)
    plt.close(fig)
    print("FASE65_DONE", flush=True)


if __name__ == "__main__":
    main()
