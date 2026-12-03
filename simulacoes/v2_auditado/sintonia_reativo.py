"""sintonia_reativo.py (v9 = versao de 23/11 "v8 auditada" + Modulo #11) -- Marco 5: sintonia JUSTA do controlador reativo (R) em sementes da Gaveta 1 (500..999), DISJUNTAS das de teste.
ESTADO: as sintonias das campanhas foram geradas pela versao de 23/11 (norb = 6, sementes 500..504, grade de 320 pontos; ver o sintonia_reativo.json de cada pasta). A v9 acrescenta so itens ADITIVOS (opt-in ou metadados no JSON), cobertos por test_modulo11.py, e ainda nao foi usada numa campanha.
Grade (AUDITORIA M10/M16): kp {0,25;0,5;1;2;5;20;60;120}, ki {0,05;0,1;0,5;1,5;3,0}, margem {0;0,5;1;1,5;2;3;4;5} K = 320 pontos por sensor x quant, com 5 sementes de calibracao (500..504).
Margens negativas NAO entram por restricao fisica (setpoint <= 80 C).
Criterio (declarado ANTES de ver resultados; [HIPOTESE DECLARADA]): para cada (sensor, quantizacao), escolher (kp, ki, margem) que MAXIMIZA a vazao media
da ultima orbita (tops_frac_last, media sobre cenarios x sementes de calibracao) SUJEITO a: nenhum run de calibracao com T_j > 80 C (viol_int_Ks == 0, estrito)
e nenhum run abaixo do piso de SoC. O R recebe a mesma exigencia de seguranca do TEMS (zero tempo acima de 80 C) e a margem e escolhida POR sensor.
Se nenhum ponto da grade for viavel, a entrada fica viavel=false e o R_SINT se recusa a rodar naquele sensor (nao existe sintonia "quase boa").
Mudanca v9 (Modulo #11), todas aditivas:
  S-01  --norb-verif N (opt-in): depois de escolher o ponto com --norb, REAVALIA so esse ponto com N orbitas e as mesmas sementes de calibracao e grava
        'verificacao_norb' na entrada do sensor. NAO muda a escolha: so informa se o ponto continua viavel num horizonte maior (e se a vazao cai). Se deixar de
        ser viavel, acrescenta um aviso. Custo: so 2 cenarios x n_sementes execucoes por (sensor, quant).
        --norb < 4 gera um aviso global: a 'ultima orbita' de uma simulacao curta pode conter o transitorio de partida do BESS (ver marco5_tems.summarize).
  S-05  'versao_sintonia' e 'proveniencia' no JSON (norb, dt_ctrl, VERSAO_TEMS, SHA-256 deste script, data UTC, python). valida_sintonia ignora chaves extras.
Uso:  python sintonia_reativo.py --sensors calibrado sem_calibracao --quants none trunc round --seeds-cal 500 501 502 503 504 --norb 6 --norb-verif 20 --jobs 5 --out sintonia_reativo.json
      python sintonia_reativo.py --quick ...   (grade reduzida, so para teste de fumaca)
Sementes de calibracao DEVEM pertencer a Gaveta 1 (500..999) e ser disjuntas das de teste (marco5_tems.carrega_sintonia recusa sobreposicao).
"""
import argparse
import hashlib
import itertools
import json
import platform
import sys
from datetime import datetime, timezone

from contrato_parametros import PROJETO_1P0, SENSOR_MARGEM_K, contract_hash
import marco5_tems
from marco5_tems import run_scenario, chave_sintonia

VERSAO_SINTONIA = 9
SEEDS_CAL_DEFAULT = (500, 501, 502, 503, 504)
CENARIOS_CAL = ("nominal", "burst")
GRADE = {"kp": (0.25, 0.5, 1.0, 2.0, 5.0, 20.0, 60.0, 120.0), "ki": (0.05, 0.1, 0.5, 1.5, 3.0), "margem": (0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0)}
GRADE_QUICK = {"kp": (20.0,), "ki": (0.5,), "margem": (0.0, 1.0, 2.0, 3.0)}
CAMPOS = ("viol_int_Ks", "t_above_80_s", "t_soc_below_min_s", "soc_min", "tops_frac_last", "tj_max_C", "tj_max_last_C", "dE_bess_last_Wh", "energy_resid_rel")
NORB_MIN_REGIME = 4   # abaixo disso a 'ultima orbita' nao tem >= 1 orbita de aquecimento antes dela (mesmo criterio de marco5_tems.summarize.janela)


def _um_run(arg):
    sc, seed, sensor, quant, norb, kp, ki, margem = arg
    qkw = {} if quant == "none" else {"quant_mode": quant}
    r = run_scenario(sc, "R", seed, n_orb=norb, sensor=sensor, cfg_over={"r_kp": kp, "r_ki": ki, "r_margin": margem}, **qkw)
    return {k: r[k] for k in CAMPOS}


def avalia_grade(sensor, quant, grade, seeds, norb, ex=None):
    """Roda TODOS os (ponto da grade x cenario x semente) de uma vez (melhor balanceamento entre processos)."""
    pontos = list(itertools.product(grade["kp"], grade["ki"], grade["margem"]))
    tarefas = [(sc, sd, sensor, quant, norb, kp, ki, m) for (kp, ki, m) in pontos for sc in CENARIOS_CAL for sd in seeds]
    rs = list(ex.map(_um_run, tarefas)) if ex is not None else [_um_run(t) for t in tarefas]
    n = len(CENARIOS_CAL) * len(seeds)
    linhas = []
    for i, (kp, ki, m) in enumerate(pontos):
        r = rs[i * n:(i + 1) * n]
        ok = all(x["viol_int_Ks"] <= 0.0 and x["t_soc_below_min_s"] <= 0.0 for x in r)
        linhas.append({"kp": kp, "ki": ki, "margem": m, "viavel": bool(ok), "n_runs": len(r),
                       "tops_last_medio": sum(x["tops_frac_last"] for x in r) / len(r),
                       "tj_max_pior_C": max(x["tj_max_C"] for x in r), "viol_int_pior_Ks": max(x["viol_int_Ks"] for x in r),
                       "t_above_80_pior_s": max(x["t_above_80_s"] for x in r), "soc_min_pior": min(x["soc_min"] for x in r),
                       "dE_last_pior_abs_Wh": max(abs(x["dE_bess_last_Wh"]) for x in r)})
    return linhas


def escolhe(linhas):
    """Maior vazao entre os viaveis; empate -> menor T_j maximo. Retorna (melhor | None, avisos)."""
    viaveis = [x for x in linhas if x["viavel"]]
    if not viaveis:
        return None, ["nenhum ponto da grade e viavel: ampliar a grade (margem maior / ganhos menores) antes de comparar com o TEMS"]
    best = max(viaveis, key=lambda x: (round(x["tops_last_medio"], 6), -x["tj_max_pior_C"]))
    av = []
    for nome in ("kp", "ki", "margem"):
        vals = sorted(set(x[nome] for x in linhas))
        if len(vals) > 1 and best[nome] in (vals[0], vals[-1]):
            av.append("melhor %s=%g esta na BORDA da grade %s: o otimo pode estar fora" % (nome, best[nome], (vals[0], vals[-1])))
    return best, av


def verifica_ponto(sensor, quant, ponto, seeds, norb_verif, ex=None):
    """S-01: reavalia SO o ponto escolhido (kp, ki, margem) com norb_verif orbitas e as mesmas sementes/cenarios de calibracao. Nao altera a escolha."""
    g = {"kp": (ponto["kp"],), "ki": (ponto["ki"],), "margem": (ponto["margem"],)}
    x = avalia_grade(sensor, quant, g, seeds, int(norb_verif), ex)[0]
    return {"norb_verif": int(norb_verif), "viavel": bool(x["viavel"]), "n_runs": x["n_runs"], "tops_last_medio": x["tops_last_medio"],
            "delta_tops_vs_sintonia": x["tops_last_medio"] - ponto["tops_last_medio"], "tj_max_pior_C": x["tj_max_pior_C"],
            "viol_int_pior_Ks": x["viol_int_pior_Ks"], "t_above_80_pior_s": x["t_above_80_pior_s"], "soc_min_pior": x["soc_min_pior"]}


def _sha256_script():
    try:
        with open(__file__, "rb") as fh:
            return hashlib.sha256(fh.read()).hexdigest().upper()
    except OSError:
        return None


def _proveniencia(norb, norb_verif, seeds_cal, jobs, quick):
    return {"versao_sintonia": VERSAO_SINTONIA, "versao_tems": getattr(marco5_tems, "VERSAO_TEMS", None), "norb": int(norb),
            "norb_verif": (int(norb_verif) if norb_verif else None), "dt_ctrl": PROJETO_1P0.get("dt_ctrl"), "seeds_cal": [int(s) for s in seeds_cal],
            "jobs": int(jobs), "quick": bool(quick), "script_sha256": _sha256_script(),
            "data_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "python": sys.version.split()[0], "plataforma": platform.platform()}


def sintoniza(sensores, quants, seeds_cal, norb, grade, jobs=1, norb_verif=None, quick=False):
    out = {"versao_sintonia": VERSAO_SINTONIA, "contrato_sha256": contract_hash(PROJETO_1P0), "seeds_cal": [int(s) for s in seeds_cal],
           "cenarios_cal": list(CENARIOS_CAL), "norb": norb, "grade": {k: list(v) for k, v in grade.items()},
           "criterio": "max tops_frac_last medio s.t. viol_int_Ks == 0 e SoC >= piso em todos os runs de calibracao", "sensores": {},
           "avisos_globais": [], "proveniencia": _proveniencia(norb, norb_verif, seeds_cal, jobs, quick)}
    if norb < NORB_MIN_REGIME:
        out["avisos_globais"].append("norb=%d < %d: a 'ultima orbita' pode conter o transitorio de partida do BESS; use --norb-verif para checar o ponto escolhido num horizonte maior" % (norb, NORB_MIN_REGIME))
    ex = None
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        ex = ProcessPoolExecutor(max_workers=jobs)
    try:
        for s in sensores:
            for q in quants:
                linhas = avalia_grade(s, q, grade, seeds_cal, norb, ex)
                best, av = escolhe(linhas)
                ent = {"sensor": s, "quant": q, "viavel": best is not None, "avisos": av, "grade_completa": linhas, "margem_sensor_TEMS_K": SENSOR_MARGEM_K[s]}
                if best:
                    ent.update({k: best[k] for k in ("kp", "ki", "margem", "tops_last_medio", "tj_max_pior_C")})
                    if norb_verif:
                        v = verifica_ponto(s, q, best, seeds_cal, norb_verif, ex)
                        ent["verificacao_norb"] = v
                        if not v["viavel"]:
                            ent["avisos"].append("o ponto escolhido com norb=%d NAO e viavel com norb_verif=%d (viol_int_pior=%.4g K.s): a sintonia pode nao valer em regime"
                                                 % (norb, v["norb_verif"], v["viol_int_pior_Ks"]))
                out["sensores"][chave_sintonia(s, q)] = ent
    finally:
        if ex is not None:
            ex.shutdown()
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Sintonia justa do reativo (sementes de calibracao disjuntas das de teste)")
    ap.add_argument("--sensors", nargs="+", default=["ideal", "calibrado", "sem_calibracao"], choices=sorted(SENSOR_MARGEM_K))
    ap.add_argument("--quants", nargs="+", default=["none"], choices=["none", "floor", "trunc", "round"])
    ap.add_argument("--seeds-cal", nargs="+", type=int, default=list(SEEDS_CAL_DEFAULT))
    ap.add_argument("--norb", type=int, default=3)
    ap.add_argument("--norb-verif", dest="norb_verif", type=int, default=None, help="S-01 (opt-in): reavalia so o ponto escolhido com este numero de orbitas (nao muda a escolha)")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="sintonia_R.json")
    a = ap.parse_args(argv)
    if a.norb < 1:
        ap.error("--norb deve ser >= 1")
    if a.norb_verif is not None and a.norb_verif < 1:
        ap.error("--norb-verif deve ser >= 1")
    res = sintoniza(a.sensors, a.quants, a.seeds_cal, a.norb, GRADE_QUICK if a.quick else GRADE, a.jobs, a.norb_verif, a.quick)
    with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, ensure_ascii=False)
    for av in res["avisos_globais"]:
        print("AVISO:", av)
    for k, e in res["sensores"].items():
        print(k, ("VIAVEL kp=%g ki=%g margem=%g tops=%.4f Tjmax_pior=%.2f" % (e["kp"], e["ki"], e["margem"], e["tops_last_medio"], e["tj_max_pior_C"])) if e["viavel"] else "INVIAVEL", e["avisos"])
        v = e.get("verificacao_norb")
        if v:
            print("   verificacao norb=%d: %s tops=%.4f (delta %+.4f) Tjmax_pior=%.2f viol_int_pior=%.4g" % (v["norb_verif"], "VIAVEL" if v["viavel"] else "INVIAVEL",
                  v["tops_last_medio"], v["delta_tops_vs_sintonia"], v["tj_max_pior_C"], v["viol_int_pior_Ks"]))
    return res


if __name__ == "__main__":
    main()
