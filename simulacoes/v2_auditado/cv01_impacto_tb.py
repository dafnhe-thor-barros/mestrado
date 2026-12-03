"""cv01_impacto_tb.py -- Modulo #12, CV-01 (SOMENTE MEDICAO; nao altera nenhum arquivo do projeto e nao sobrescreve o conv_curto).

Pergunta: a tolerancia de fronteira de orbita do teste_convergencia_orbitas.py (1e-9) muda a janela de PUE periodico em relacao a tolerancia
de marco5_tems._TB / janela_pue.TB (1e-6)? Os instantes da simulacao sao arredondados a 1e-6 s, entao uma amostra em t = k*T + 3e-7 cai na ORBITA SEGUINTE com 1e-9.

Criterio de relevancia (declarado ANTES de rodar): o efeito e relevante se, para k = 9, (a) 'final_ok' (rel(N,9) < 1e-3) muda entre as duas tolerancias, ou
(b) o primeiro n que passa o criterio muda, ou (c) a diferenca |rel_1e-9 - rel_1e-6| no n final passa de 10% do limiar (1e-4). [HIPOTESE DECLARADA; sem fonte]

Uso (na pasta dos .py do projeto; roda 2 simulacoes de n_orb orbitas, TEMS_RC3, sem torch):
    python cv01_impacto_tb.py --autoteste
    python cv01_impacto_tb.py --norb 20 --seed 10 --sensor sem_calibracao --cenario nominal --soc0 0.20 0.95 --out cv01_impacto_tb.json
ATENCAO: nao sei com quais argumentos o conv_curto original foi gerado (cenario, quant, dt). Se forem outros, ajuste os argumentos; o script imprime os que usou.
"""
import argparse
import json
import sys

import numpy as np

LIM_PUE = 1e-3
TOLS = (1e-9, 1e-6)
KS = (1, 3, 9)


def por_orbita(ser, T, norb, tb):
    """soc no fim de cada orbita, energia de TI [Wh] e n de amostras por orbita, com tolerancia de fronteira tb (a mesma regra do janela_pue.por_orbita)."""
    t, h = np.asarray(ser["t"], float), np.asarray(ser["h"], float)
    soc, p_ti = np.asarray(ser["soc"], float), np.asarray(ser["p_ti"], float)
    soc_end, ti, n_am = [], [], []
    for k in range(int(norb)):
        m = (t > k * T + tb) & (t <= (k + 1) * T + tb)
        if not m.any():
            break
        soc_end.append(float(soc[m][-1]))
        ti.append(float(np.sum(p_ti[m] * h[m]) / 3600.0))
        n_am.append(int(m.sum()))
    return {"soc_end": soc_end, "ti_Wh": ti, "n_amostras": n_am}


def rel(soc, ti, ecap, k, n):
    """|SoC_fim(n) - SoC_fim(n-k)| * ecap / soma(E_TI das orbitas n-k+1..n); n 1-based; exige n >= k+1."""
    if k < 1 or n < k + 1 or n > len(soc) or n > len(ti):
        return None
    tt = sum(ti[n - k:n])
    return (abs(soc[n - 1] - soc[n - k - 1]) * ecap / tt) if tt > 0 else None


def analisa(ser, T, norb, ecap, ks=KS, tols=TOLS):
    L = {tb: por_orbita(ser, T, norb, tb) for tb in tols}
    a, b = tols
    N = min(len(L[a]["soc_end"]), len(L[b]["soc_end"]))
    desloc = [k + 1 for k in range(N) if (L[a]["n_amostras"][k] != L[b]["n_amostras"][k] or abs(L[a]["soc_end"][k] - L[b]["soc_end"][k]) > 1e-15)]   # contagem OU ultimo SoC da orbita diferente
    out = {"norb_obtidas": {str(tb): len(L[tb]["soc_end"]) for tb in tols}, "orbitas_com_fronteira_deslocada": desloc, "por_k": {}}
    for k in ks:
        linhas = []
        for n in range(k + 1, N + 1):
            ra = rel(L[a]["soc_end"], L[a]["ti_Wh"], ecap, k, n)
            rb = rel(L[b]["soc_end"], L[b]["ti_Wh"], ecap, k, n)
            linhas.append({"n": n, "rel_%g" % a: ra, "rel_%g" % b: rb, "dif_abs": (abs(ra - rb) if (ra is not None and rb is not None) else None)})
        ok = lambda key: [l["n"] for l in linhas if l[key] is not None and l[key] < LIM_PUE]
        pa, pb = ok("rel_%g" % a), ok("rel_%g" % b)
        fin = linhas[-1] if linhas else None
        out["por_k"][str(k)] = {
            "n_final": (fin["n"] if fin else None),
            "rel_final": ({str(a): fin["rel_%g" % a], str(b): fin["rel_%g" % b]} if fin else None),
            "final_ok": ({str(a): (fin["rel_%g" % a] < LIM_PUE if fin["rel_%g" % a] is not None else None),
                          str(b): (fin["rel_%g" % b] < LIM_PUE if fin["rel_%g" % b] is not None else None)} if fin else None),
            "primeiro_n_que_passa": {str(a): (pa[0] if pa else None), str(b): (pb[0] if pb else None)},
            "n_que_passam": {str(a): len(pa), str(b): len(pb)}, "n_total": len(linhas),
            "dif_abs_max": (max(l["dif_abs"] for l in linhas if l["dif_abs"] is not None) if any(l["dif_abs"] is not None for l in linhas) else None),
            "dif_abs_final": (fin["dif_abs"] if fin else None), "linhas": linhas}
    k9 = out["por_k"].get("9")
    if k9 and k9["final_ok"]:
        fa, fb = k9["final_ok"][str(a)], k9["final_ok"][str(b)]
        out["relevante_k9"] = {"final_ok_muda": (fa != fb), "primeiro_n_muda": (k9["primeiro_n_que_passa"][str(a)] != k9["primeiro_n_que_passa"][str(b)]),
                               "dif_final_maior_que_10pct_do_limiar": bool(k9["dif_abs_final"] is not None and k9["dif_abs_final"] > 0.1 * LIM_PUE)}
    else:
        out["relevante_k9"] = None   # menos de 10 orbitas: k=9 nao e avaliavel
    return out


def autoteste():
    """Serie sintetica: passo 1 s, T = 100 s, e as amostras de fronteira em k*T + 3e-7 (como o arredondamento a 1e-6 da simulacao)."""
    T, norb = 100.0, 5
    t = np.arange(1.0, norb * T + 1.0)
    t[99::100] += 3e-7
    ser = {"t": t.tolist(), "h": [1.0] * len(t), "soc": (1.0 - t / 1000.0).tolist(), "p_ti": [3600.0] * len(t)}
    a = por_orbita(ser, T, norb, 1e-9)
    b = por_orbita(ser, T, norb, 1e-6)
    assert b["n_amostras"] == [100] * 5, b["n_amostras"]                  # com 1e-6 cada orbita tem as suas 100 amostras
    assert a["n_amostras"][0] == 99 and a["n_amostras"][1] == 100, a["n_amostras"]   # com 1e-9 a amostra da fronteira vai para a orbita seguinte
    assert sum(a["n_amostras"]) <= sum(b["n_amostras"])
    r = analisa(ser, T, norb, 1000.0, ks=(1,))
    assert r["orbitas_com_fronteira_deslocada"] == [1, 2, 3, 4, 5], r["orbitas_com_fronteira_deslocada"]
    assert abs(rel([0.9, 0.8, 0.7], [100.0] * 3, 1000.0, 1, 2) - 1.0) < 1e-9 and rel([0.9, 0.8], [100.0] * 2, 1000.0, 2, 2) is None
    print("autoteste OK")


def main(argv=None):
    ap = argparse.ArgumentParser(description="CV-01: impacto da tolerancia de fronteira de orbita (1e-9 x 1e-6) na janela de PUE periodico (somente medicao)")
    ap.add_argument("--autoteste", action="store_true")
    ap.add_argument("--norb", type=int, default=20)
    ap.add_argument("--seed", type=int, default=10)
    ap.add_argument("--sensor", default="sem_calibracao")
    ap.add_argument("--cenario", default="nominal")
    ap.add_argument("--ctrl", default="TEMS_RC3")
    ap.add_argument("--soc0", nargs="+", type=float, default=[0.20, 0.95])
    ap.add_argument("--out", default="cv01_impacto_tb.json")
    a = ap.parse_args(argv)
    if a.autoteste:
        return autoteste()
    import marco5_tems as m
    if abs(m._TB - 1e-6) > 1e-18:
        print("AVISO: marco5_tems._TB = %r (esperado 1e-6)" % m._TB)
    res = {"argumentos": vars(a), "TB_marco5_tems": m._TB, "execucoes": []}
    for s0 in a.soc0:
        r = m.run_scenario(a.cenario, a.ctrl, a.seed, n_orb=a.norb, sensor=a.sensor, cfg_over={"soc0": float(s0)}, series=True)
        an = analisa(r["series"], m.T_ORB, a.norb, float(r["ecap_Wh"]))
        an["soc0"] = float(s0)
        res["execucoes"].append(an)
        k9 = an["por_k"].get("9")
        print("soc0=%.2f | fronteiras deslocadas com 1e-9 (orbitas): %s" % (s0, an["orbitas_com_fronteira_deslocada"]))
        for k, v in an["por_k"].items():
            print("  k=%s n_final=%s rel_final=%s final_ok=%s primeiro_n=%s dif_abs_max=%s" % (k, v["n_final"], v["rel_final"], v["final_ok"], v["primeiro_n_que_passa"], v["dif_abs_max"]))
        print("  relevante_k9:", an["relevante_k9"], "" if k9 else "(k=9 exige >= 10 orbitas)")
    with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, ensure_ascii=False)
    print("gravado:", a.out)


if __name__ == "__main__":
    main()
