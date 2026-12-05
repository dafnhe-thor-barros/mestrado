"""rodar_cofre_v8_final.py -- ETAPA 6: Cofre Final v8 (gaveta 1000-1999), paralelo, com checkpoint incremental por seed.

Uso (Home Server, 5 de 6 cores):
    python rodar_cofre_v8_final.py --seeds 1000 1049 --norb 30 --workers 5
Retomar apos queda: relancar o MESMO comando (seeds ja gravadas no .jsonl sao puladas).
Apenas consolidar:  python rodar_cofre_v8_final.py --consolidate-only
Benchmark de tempo: python rodar_cofre_v8_final.py --benchmark

Controladores (padrao): R, TEMS_RC3_v8 (CONTRATO_V8, m_pred=M_PRED_K_RC3_V8, sem OISL), TEMS_RC3_v8_OISL (idem, com constelacao).
Opcional (--ctrls ... TEMS_RC3_v3): baseline v3 com a margem antiga. TEMS_PINN NAO esta incluido: v3c.pt e um MLP de 1 passo
(sem janela/tempo) e ainda nao tem wrapper compativel com PredictorBase.window (ver relatorio).
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")   # 1 thread por worker: evita sobre-assinatura de CPU

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "resultados" / "final"
CKPT = OUT_DIR / "cofre_v8_final_ckpt.jsonl"
CTRLS_DEFAULT = ("R", "TEMS_RC3_v8", "TEMS_RC3_v8_OISL")
CTRLS_ALL = ("R", "TEMS_RC3_v3", "TEMS_RC3_v8", "TEMS_RC3_v8_OISL")


def _run_one(ctrl, seed, n_orb):
    import marco5_tems as m5
    from contrato_parametros import CONTRATO_V3, CONTRATO_V8, M_PRED_K_RC3_V8
    if ctrl in ("R", "TEMS_RC3_v3"):
        c = dict(CONTRATO_V3)
    elif ctrl == "TEMS_RC3_v8":
        c = dict(CONTRATO_V8, use_constellation=False, bus_model="static")
    elif ctrl == "TEMS_RC3_v8_OISL":
        c = dict(CONTRATO_V8, use_constellation=True, bus_model="static")
    else:
        raise ValueError(ctrl)
    cfg = m5.scenario_cfg("burst", seed, c, n_orb=n_orb, sensor="calibrado")
    cfg["series"] = True
    if ctrl == "R":
        cfg["ctrl"] = "R"
    else:
        cfg["ctrl"] = "TEMS"
        cfg["pred"] = m5.RC3(m5.plant_par(c), m5.A_PL_PROJETO)
        if ctrl != "TEMS_RC3_v3":
            cfg["m_pred"] = float(M_PRED_K_RC3_V8)
    t0 = time.perf_counter()
    res = m5.run_closed_loop(cfg)
    wall = time.perf_counter() - t0
    ser = res["series"]
    h = np.asarray(ser["h"], float)
    soc = np.asarray(ser["soc"], float)
    ti_wh = float(np.sum(np.asarray(ser["p_ti"]) * h) / 3600.0)
    pv_wh = float(np.sum(np.asarray(ser["pv_used"]) * h) / 3600.0)
    cyc_orb = float(np.sum(np.maximum(0.0, soc[:-1] - soc[1:]))) / n_orb
    return {
        "ctrl": ctrl, "seed": seed, "n_orb": n_orb,
        "ti_Wh": ti_wh, "ti_Wh_per_orb": ti_wh / n_orb, "pv_Wh": pv_wh,
        "aux_shed_Wh": float(res["aux_shed_Wh"]), "soc_min": float(res["soc_min"]),
        "tj_max_C": float(res["tj_max_C"]), "t_above_80_s": float(res["t_above_80_s"]),
        "t_soc_below_min_s": float(res["t_soc_below_min_s"]),
        "V_cell_min": float(res.get("V_cell_min", float("nan"))), "V_cell_max": float(res.get("V_cell_max", float("nan"))),
        "p_bus_loss_max_W": float(res.get("p_bus_loss_max_W", 0.0)),
        "alpha_local_mean": float(res.get("alpha_local_mean", 1.0)),
        "cycles_eq_per_year": cyc_orb * 365.25 * 86400.0 / m5.T_ORB,
        "bus_resid_W": float(res["bus_resid_W"]), "n_infeasible": int(res.get("n_infeasible", 0)),
        "decision_ms_mean": float(res.get("decision_ms_mean", 0.0)), "wall_s": wall,
    }


def _run_seed(seed, n_orb, ctrls):
    """Roda TODOS os controladores para a mesma seed (pareamento exato) num unico worker."""
    return [_run_one(c, seed, n_orb) for c in ctrls]


def _done_seeds(n_orb, ctrls):
    done = {}
    if CKPT.exists():
        for line in CKPT.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue   # linha truncada por queda: seed sera refeita
            if r.get("n_orb") == n_orb and set(ctrls) <= {x["ctrl"] for x in r["rows"]}:
                done[r["seed"]] = r
    return done


def consolidate(n_orb, ctrls):
    from scipy import stats
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    done = _done_seeds(n_orb, ctrls)
    seeds = sorted(done)
    if not seeds:
        print("Nenhuma seed concluida no checkpoint.")
        return
    tab = {c: {s: next(x for x in done[s]["rows"] if x["ctrl"] == c) for s in seeds} for c in ctrls}
    keys = ["ti_Wh_per_orb", "aux_shed_Wh", "soc_min", "tj_max_C", "t_above_80_s", "t_soc_below_min_s",
            "V_cell_min", "V_cell_max", "p_bus_loss_max_W", "alpha_local_mean", "cycles_eq_per_year", "bus_resid_W"]
    n = len(seeds)
    tq = float(stats.t.ppf(0.975, n - 1)) if n > 1 else float("nan")
    summary = {}
    for c in ctrls:
        summary[c] = {}
        for k in keys:
            v = np.array([tab[c][s][k] for s in seeds], float)
            sd = float(np.nanstd(v, ddof=1)) if n > 1 else 0.0
            summary[c][k] = {"mean": float(np.nanmean(v)), "std": sd, "ic95": tq * sd / math.sqrt(n) if n > 1 else float("nan"),
                             "min": float(np.nanmin(v)), "max": float(np.nanmax(v))}
    paired = {}
    for c in ctrls:
        if c == "R":
            continue
        paired[c] = {}
        for k in ("ti_Wh_per_orb", "aux_shed_Wh", "cycles_eq_per_year", "soc_min", "tj_max_C"):
            d = np.array([tab[c][s][k] - tab["R"][s][k] for s in seeds], float)
            sd = float(np.std(d, ddof=1)) if n > 1 else 0.0
            ic = tq * sd / math.sqrt(n) if n > 1 else float("nan")
            tt = float(stats.ttest_1samp(d, 0.0).pvalue) if (n > 1 and sd > 0) else float("nan")
            base = float(np.mean([tab["R"][s][k] for s in seeds]))
            paired[c][k] = {"delta_mean": float(d.mean()), "ic95": ic, "p_value": tt,
                            "delta_pct_vs_R": 100.0 * float(d.mean()) / base if base else float("nan")}
    out = {"n_seeds": n, "seeds": [seeds[0], seeds[-1]], "n_orb": n_orb, "ctrls": list(ctrls), "summary": summary, "paired_vs_R": paired}
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "cofre_v8_final_R_vs_TEMS_vs_TEMS_OISL.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    md = ["# Cofre Final v8 — R vs TEMS_RC3 (+OISL)", "",
          f"- **Seeds concluídas:** {n} ({seeds[0]}..{seeds[-1]}) | **Órbitas por execução:** {n_orb} | cenário `burst`, sensor `calibrado`.", "",
          "| Controlador | `ti_Wh`/órb (média ± dp) | IC95% | `aux_shed` (Wh) máx | `SoC_min` mín | `Tj_max` máx (°C) | `t>80°C` máx (s) | ciclos/ano | `alpha_local` |",
          "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for c in ctrls:
        s = summary[c]
        md.append(f"| {c} | {s['ti_Wh_per_orb']['mean']:.1f} ± {s['ti_Wh_per_orb']['std']:.1f} | ±{s['ti_Wh_per_orb']['ic95']:.1f} | {s['aux_shed_Wh']['max']:.3f} | "
                  f"{s['soc_min']['min']:.4f} | {s['tj_max_C']['max']:.2f} | {s['t_above_80_s']['max']:.1f} | {s['cycles_eq_per_year']['mean']:.1f} | {s['alpha_local_mean']['mean']:.3f} |")
    md += ["", "## Diferenças pareadas vs `R` (mesma seed)", "",
           "| Controlador | Métrica | Δ médio | IC95% | Δ % vs R | p-valor |", "|---|---|---:|---:|---:|---:|"]
    for c, d in paired.items():
        for k, v in d.items():
            md.append(f"| {c} | {k} | {v['delta_mean']:.4g} | ±{v['ic95']:.3g} | {v['delta_pct_vs_R']:.2f}% | {v['p_value']:.3g} |")
    (OUT_DIR / "cofre_v8_final_R_vs_TEMS_vs_TEMS_OISL.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    cols = ["tab:orange", "tab:blue", "tab:green", "tab:purple"]
    for ax, k, ttl in zip(axes, ("ti_Wh_per_orb", "aux_shed_Wh", "cycles_eq_per_year"), ("ti_Wh por órbita", "aux_shed_Wh", "Ciclos eq./ano")):
        ax.bar(ctrls, [summary[c][k]["mean"] for c in ctrls], yerr=[0 if math.isnan(summary[c][k]["ic95"]) else summary[c][k]["ic95"] for c in ctrls],
               capsize=5, color=cols[:len(ctrls)], alpha=0.85)
        ax.set_title(ttl)
        ax.tick_params(axis="x", rotation=20)
        ax.grid(True, axis="y", alpha=0.3)
    fig.suptitle(f"Cofre Final v8 ({n} seeds x {n_orb} órbitas, IC 95%)")
    plt.tight_layout()
    fig.savefig(OUT_DIR / "comparativo_cofre_v8_final.png", dpi=150)
    plt.close(fig)
    print(f"CONSOLIDADO: {n} seeds -> {OUT_DIR}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", nargs=2, type=int, default=[1000, 1049])
    ap.add_argument("--norb", type=int, default=30)
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--ctrls", nargs="+", default=list(CTRLS_DEFAULT), choices=list(CTRLS_ALL))
    ap.add_argument("--consolidate-only", action="store_true")
    ap.add_argument("--benchmark", action="store_true")
    a = ap.parse_args()
    ctrls = tuple(a.ctrls)
    sys.path.insert(0, str(HERE))
    if a.benchmark:
        t = {}
        for c in ctrls:
            t0 = time.perf_counter()
            _run_one(c, 1000, 2)
            t[c] = (time.perf_counter() - t0) / 2.0
        tot = sum(t.values()) * a.norb * (a.seeds[1] - a.seeds[0] + 1)
        print("s/orbita por controlador:", {k: round(v, 2) for k, v in t.items()})
        print(f"CPU total estimada: {tot/3600:.1f} h | com {a.workers} workers: ~{tot/3600/a.workers:.1f} h (ideal)")
        return
    if not a.consolidate_only:
        lo, hi = a.seeds
        if not (1000 <= lo <= hi <= 1999):
            raise SystemExit("seeds fora da gaveta cofre 1000-1999")
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        done = _done_seeds(a.norb, ctrls)
        todo = [s for s in range(lo, hi + 1) if s not in done]
        print(f"Seeds totais={hi-lo+1} | ja concluidas={len(done)} | pendentes={len(todo)} | workers={a.workers} | norb={a.norb} | ctrls={ctrls}", flush=True)
        t0 = time.perf_counter()
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            futs = {ex.submit(_run_seed, s, a.norb, ctrls): s for s in todo}
            for i, fu in enumerate(as_completed(futs), 1):
                s = futs[fu]
                rows = fu.result()
                with open(CKPT, "a", encoding="utf-8") as f:
                    f.write(json.dumps({"seed": s, "n_orb": a.norb, "rows": rows}) + "\n")
                el = time.perf_counter() - t0
                print(f"[{i}/{len(todo)}] seed {s} ok | decorrido {el/60:.1f} min | ETA {(el/i)*(len(todo)-i)/60:.1f} min", flush=True)
    consolidate(a.norb, ctrls)


if __name__ == "__main__":
    main()
