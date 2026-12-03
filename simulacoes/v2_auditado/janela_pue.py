"""janela_pue.py -- janela de PUE periodico calculada FORA do codigo congelado (opcao b). Python puro; numpy so em por_orbita/enriquece.
(auditoria 22/11/2026: tolerancia de fronteira corrigida.)
(Modulo #11: campo aditivo orb_pv_Wh, PUE da janela, conferencia contra o summarize e criterio opcional de deriva de T_j. Nada do que existia mudou.)

Definicao (a mesma de marco5_tems.summarize.janela(k) -- funcao interna do summarize; L612-623 na revisao do Modulo #10 --, mas com k livre):
  rel(n, k) = |SoC_fim(n) - SoC_fim(n-k)| * E_cap / soma(E_TI das orbitas n-k+1..n)      (exige n >= k+1)
  'passa' se rel < LIM_PUE (1e-3). Com k = 9 o menor n valido e 10.
Os JSONs de resultado ganham (via marco5_orbitas.py) as listas por orbita orb_soc_end, orb_ti_Wh, orb_tops, orb_tj_max_C e, desde o Modulo #11,
orb_pv_Wh (energia FV usada); a janela k e calculada depois, aqui, sem tocar no marco5_tems.py.
A janela de 9 orbitas e emenda POS-HOC (escolhida depois do teste de convergencia de 1 semente, RC3, sem_calibracao).

ESCOPO DO CRITERIO (J-01): rel(n, k) mede so a periodicidade do SoC do BESS (|dE| / E_TI). Ele NAO testa a periodicidade termica. O PUE da janela
(pv_used / E_TI) e calculavel por pue_ponta/avalia_pue (precisa de orb_pv_Wh, presente so em resultados gerados depois do Modulo #11).
avalia_run_tj e um criterio OPCIONAL de deriva do T_j maximo por orbita; seu limite NAO tem valor padrao (nao ha limite na literatura do projeto: declare-o
antes de olhar os resultados, como [HIPOTESE DECLARADA]).

TB duplica marco5_tems._TB de proposito (este modulo nao importa o marco5_tems, que e pesado); marco5_orbitas.py e test_modulo11.py conferem a igualdade.
"""
LIM_PUE = 1e-3
TB = 1e-6   # AUDITORIA: os instantes da simulacao sao arredondados a 1e-6 s; a tolerancia de fronteira de orbita tem de ser >= 5e-7 (antes 1e-9: 9 de 20 fronteiras caiam na orbita seguinte)


def por_orbita(ser, T, fmax, soc0, norb, t0k=273.15):
    """ser: dict de listas (t, h, tj [K], soc, f [MHz], p_ti [W], e opcionalmente pv_used [W]) da simulacao inteira. Retorna listas por orbita.
    soc0 e aceito por compatibilidade e NAO e usado aqui (o SoC inicial real vem do cfg da simulacao); enriquece() o grava como metadado orb_soc0.
    orb_pv_Wh so existe se ser tiver 'pv_used'."""
    import numpy as np
    t, h = np.array(ser["t"], float), np.array(ser["h"], float)
    soc, f, p_ti = np.array(ser["soc"], float), np.array(ser["f"], float), np.array(ser["p_ti"], float)
    pv = np.array(ser["pv_used"], float) if "pv_used" in ser else None
    tj = np.array(ser["tj"], float) - t0k
    out = {"orb_soc_end": [], "orb_ti_Wh": [], "orb_tops": [], "orb_tj_max_C": []}
    if pv is not None:
        out["orb_pv_Wh"] = []
    for k in range(int(norb)):
        m = (t > k * T + TB) & (t <= (k + 1) * T + TB)
        if not m.any():
            break
        out["orb_soc_end"].append(float(soc[m][-1]))
        out["orb_ti_Wh"].append(float(np.sum(p_ti[m] * h[m]) / 3600.0))
        out["orb_tops"].append(float(np.sum(f[m] * h[m]) / np.sum(h[m]) / fmax))
        out["orb_tj_max_C"].append(float(tj[m].max()))
        if pv is not None:
            out["orb_pv_Wh"].append(float(np.sum(pv[m] * h[m]) / 3600.0))
    return out


def enriquece(r, T, fmax, soc0, norb, t0k=273.15, nd=7):
    """Acrescenta ao dict de resultado r (com r['series'] e r['ecap_Wh']) as listas por orbita. Nao remove 'series'."""
    o = por_orbita(r["series"], T, fmax, soc0, norb, t0k)
    for k, v in o.items():
        r[k] = [round(x, nd) for x in v]
    r["orb_T_s"] = float(T)
    r["orb_soc0"] = float(soc0)
    return r


def rel_ponta(soc, ti, ecap, k, n):
    """Valor relativo da janela de k orbitas terminando na orbita n (1-based). None se n < k+1 ou sem energia de TI."""
    if k < 1 or n < k + 1 or n > len(soc) or n > len(ti):
        return None
    tt = sum(ti[n - k:n])
    if tt <= 0:
        return None
    return abs(soc[n - 1] - soc[n - k - 1]) * ecap / tt


def avalia_run(r, k, lim=LIM_PUE):
    """Resultado da janela k para um registro de execucao. None se o registro nao tem as listas por orbita."""
    soc, ti, ecap = r.get("orb_soc_end"), r.get("orb_ti_Wh"), r.get("ecap_Wh")
    if not soc or not ti or ecap is None or len(soc) != len(ti):
        return None
    N = len(soc)
    vals = []
    for n in range(k + 1, N + 1):
        v = rel_ponta(soc, ti, float(ecap), k, n)
        if v is not None:
            vals.append((n, v))
    if not vals:
        return {"N": N, "final": None, "final_ok": None, "n_pass": 0, "n_tot": 0, "max_rel": None}
    nf, vf = vals[-1]
    return {"N": N, "final": vf if nf == N else None, "final_ok": (vf < lim) if nf == N else None,
            "n_pass": sum(1 for _, v in vals if v < lim), "n_tot": len(vals), "max_rel": max(v for _, v in vals)}


def pue_ponta(pv, ti, k, n):
    """PUE (energia FV usada / energia de TI) na janela de k orbitas terminando na orbita n (1-based). Mesma convencao de rel_ponta:
    None se n < k+1, se as listas forem curtas ou se nao houver energia de TI. E a mesma conta de summarize.pue_last3 quando k=3 e n=N."""
    if k < 1 or n < k + 1 or n > len(pv) or n > len(ti):
        return None
    tt = sum(ti[n - k:n])
    if tt <= 0:
        return None
    return sum(pv[n - k:n]) / tt


def avalia_pue(r, k):
    """PUE da janela de k orbitas que termina na ULTIMA orbita do registro. None se o registro nao tem orb_pv_Wh (resultado anterior ao Modulo #11)."""
    pv, ti = r.get("orb_pv_Wh"), r.get("orb_ti_Wh")
    if not pv or not ti or len(pv) != len(ti):
        return None
    return pue_ponta(pv, ti, k, len(ti))


def confere_last3(r, tol=1e-6):
    """Cruza a janela de 3 orbitas calculada AQUI (listas por orbita, arredondadas a 7 casas) com o que o marco5_tems.summarize gravou
    (dE_over_ti_last3 e, se houver orb_pv_Wh e pue_last3, o PUE). Retorna None se faltar dado (ex.: menos de 4 orbitas) ou
    {'rel', 'ref', 'dif', 'pue', 'pue_ref', 'pue_dif', 'ok'}. tol=1e-6 e ~1e-3 do limiar LIM_PUE: cobre o arredondamento a 7 casas."""
    soc, ti, ecap = r.get("orb_soc_end"), r.get("orb_ti_Wh"), r.get("ecap_Wh")
    ref = r.get("dE_over_ti_last3")
    if not soc or not ti or ecap is None or ref is None or len(soc) != len(ti):
        return None
    v = rel_ponta(soc, ti, float(ecap), 3, len(soc))
    if v is None:
        return None
    dif = abs(v - float(ref))
    pue, pue_ref = avalia_pue(r, 3), r.get("pue_last3")
    pue_dif = abs(pue - float(pue_ref)) if (pue is not None and pue_ref is not None) else None
    return {"rel": v, "ref": float(ref), "dif": dif, "pue": pue, "pue_ref": pue_ref, "pue_dif": pue_dif,
            "ok": bool(dif <= tol and (pue_dif is None or pue_dif <= tol))}


def deriva_tj_ponta(tj_max, k, n):
    """|T_j,max(orbita n) - T_j,max(orbita n-k)| [K], orbita 1-based. None se n < k+1 ou lista curta. E uma deriva do MAXIMO por orbita, nao da media."""
    if k < 1 or n < k + 1 or n > len(tj_max):
        return None
    return abs(tj_max[n - 1] - tj_max[n - k - 1])


def avalia_run_tj(r, k, lim_k):
    """Criterio OPCIONAL de periodicidade termica: deriva do T_j maximo por orbita em k orbitas < lim_k [K]. lim_k e obrigatorio (sem padrao, ver o cabecalho).
    None se o registro nao tem orb_tj_max_C. Chaves analogas a avalia_run, com max_deriva_K no lugar de max_rel."""
    if lim_k is None or not (lim_k == lim_k) or lim_k <= 0 or lim_k == float("inf"):
        raise ValueError("lim_k deve ser finito e > 0 [K]")
    tj = r.get("orb_tj_max_C")
    if not tj:
        return None
    N = len(tj)
    vals = [(n, deriva_tj_ponta(tj, k, n)) for n in range(k + 1, N + 1)]
    vals = [(n, v) for n, v in vals if v is not None]
    if not vals:
        return {"N": N, "final": None, "final_ok": None, "n_pass": 0, "n_tot": 0, "max_deriva_K": None}
    vf = vals[-1][1]
    return {"N": N, "final": vf, "final_ok": vf < lim_k, "n_pass": sum(1 for _, v in vals if v < lim_k), "n_tot": len(vals),
            "max_deriva_K": max(v for _, v in vals)}


def _txt(x, pad):
    try:
        if x is None or x != x:
            return pad
    except Exception:
        return pad
    return str(x)


def resume(linhas, k, lim=LIM_PUE):
    """Agrega por controlador e por grupo (cenario, sensor, quant, mtotal, dt_ctrl, ctrl)."""
    por_ctrl, grupos = {}, {}
    for r in linhas:
        a = avalia_run(r, k, lim)
        ctrl = _txt(r.get("ctrl"), "?")
        gk = (_txt(r.get("cenario"), "?"), _txt(r.get("sensor"), "?"), _txt(r.get("quant"), "none"), _txt(r.get("mtotal"), "nan"), _txt(r.get("dt_ctrl"), "60.0"), ctrl)
        for d, key in ((por_ctrl, ctrl), (grupos, gk)):
            e = d.setdefault(key, {"n_exec": 0, "sem_orb": 0, "curtas": 0, "final_ok": 0, "final_tot": 0, "frac_n": [], "pior": []})
            e["n_exec"] += 1
            if a is None:
                e["sem_orb"] += 1
            elif a["n_tot"] == 0 or a["final"] is None:
                e["curtas"] += 1
            else:
                e["final_tot"] += 1
                e["final_ok"] += 1 if a["final_ok"] else 0
                e["frac_n"].append(a["n_pass"] / a["n_tot"])
                e["pior"].append(a["max_rel"])
    return {"k": k, "limiar": lim, "por_ctrl": por_ctrl, "grupos": {"|".join(g): v for g, v in grupos.items()}}


def linha_csv(nome, e):
    fo = ("%.4f" % (e["final_ok"] / e["final_tot"])) if e["final_tot"] else "-"
    fn = ("%.4f" % (sum(e["frac_n"]) / len(e["frac_n"]))) if e["frac_n"] else "-"
    pw = ("%.2e" % max(e["pior"])) if e["pior"] else "-"
    return "%s,%d,%d,%d,%s,%s,%s" % (nome, e["n_exec"], e["sem_orb"], e["curtas"], fo, fn, pw)


CABECALHO_CSV = "chave,n_exec,sem_listas_por_orbita,orbitas_insuficientes,frac_passa_no_n_final,frac_media_dos_n_que_passam,pior_valor_relativo"
