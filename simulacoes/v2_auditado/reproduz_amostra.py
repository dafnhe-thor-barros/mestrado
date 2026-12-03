"""reproduz_amostra.py (rev. 2, tolerancia 1e-6, --localiza/--alvo/--modulos) -- Modulo #12, A-01 (SOMENTE LEITURA do projeto; roda na SUA maquina; nao altera nem sobrescreve nada do projeto, so grava o --out).
Pergunta: as campanhas antigas (contratos antigos) sao reproduzidas pelo codigo ATUAL (contrato FA346C6E..., schema 2)? Reexecuta execucoes gravadas e compara campo a campo com o JSON.
rev. 2 (apos a 1a medicao do usuario):
  - TOLERANCIA: os JSONs gravam 7 ALGARISMOS SIGNIFICATIVOS (ex.: 79.80263 contra 79.8026329...). A rev. 1 usava 1e-9 e marcava arredondamento como diferenca. Agora |dif| <= 1e-9 + 1e-6*|gravado|
    (o arredondamento a 7 algarismos tem erro relativo <= 5e-7). [HIPOTESE DECLARADA, definida depois de ver a 1a medicao.]
  - --modulos A B ...: roda a MESMA execucao com varios modulos (ex.: marco5_tems e marco5_tems_orig = HEAD) e compara os resultados ENTRE si com tolerancia 1e-12. Separa 'o codigo atual mudou' de 'o JSON veio de outra versao'.
  - --alvo cenario:ctrl:sensor:quant:seed ...: escolhe execucoes especificas (em vez de amostrar).
  - --localiza cenario:ctrl:sensor:quant:seed ...: percorre a pasta e lista QUAIS arquivos .json contem a execucao e qual contrato_sha256 cada um declara (nao simula nada).
Uso:
  python reproduz_amostra.py --autoteste
  python reproduz_amostra.py --pasta m5_n20_4860_v2_dev --localiza nominal:TEMS_RC3:sem_calibracao:none:27
  python reproduz_amostra.py --pasta m5_n20_4860_v2_dev --alvo nominal:TEMS_RC3:sem_calibracao:none:27 --modulos marco5_tems marco5_tems_orig --out reproduz_bissecao.json
  python reproduz_amostra.py --pasta m5_n20_4860_v2_dev --n 6 --ctrls S1 R_SINT TEMS_RC3 --out reproduz_v2_dev.json
LIMITES: (i) so se comparam campos presentes nos DOIS lados; (ii) decision_ms_* e orb_* nao entram; (iii) a sintonia do R_SINT vem do sintonia_reativo.json DA PASTA (nao passa pelo valida_sintonia);
(iv) TEMS_PINN exige --ckpt e torch; (v) um modulo alternativo (ex.: marco5_tems_orig) usa o contrato_parametros ATUAL, nao o do commit dele; (vi) so a rev. 1 foi executada pelo usuario.
"""
import json
import math
import random

CAMPOS = ("tj_max_C", "tj_max_last_C", "tops_frac_last", "tops_frac_mean", "soc_min", "soc_max", "viol_int_Ks", "t_above_80_s", "shed_Wh",
          "pue_last", "dE_bess_last_Wh", "n_infeasible", "n_fallback", "pred_err_min_last_K", "pred_err_rms_last_K")
TOL_ABS, TOL_REL = 1e-9, 1e-6          # gravado x novo (JSON com 7 algarismos significativos)
TOL_ENTRE = (1e-12, 1e-12)             # modulo A x modulo B (ambos em precisao total)


def _num(x):
    return x is not None and isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def compara(gravado, novo, campos=CAMPOS, tol_abs=TOL_ABS, tol_rel=TOL_REL):
    """Retorna (n_comparados, [diferencas]) para os campos numericos presentes nos dois lados."""
    n, dif = 0, []
    for k in campos:
        if k in gravado and k in novo and _num(gravado[k]) and _num(novo[k]):
            n += 1
            g, v = float(gravado[k]), float(novo[k])
            if abs(g - v) > tol_abs + tol_rel * abs(g):
                dif.append({"campo": k, "gravado": g, "novo": v, "dif_abs": abs(g - v)})
    return n, dif


def parse_alvo(s):
    p = str(s).split(":")
    if len(p) != 5 or not p[4].lstrip("-").isdigit():
        raise ValueError("alvo invalido %r: use cenario:ctrl:sensor:quant:seed (quant 'none' se nao houver)" % (s,))
    return {"cenario": p[0], "ctrl": p[1], "sensor": p[2], "quant": (p[3] or "none"), "seed": int(p[4])}


def casa(r, alvo):
    try:
        return (r.get("cenario") == alvo["cenario"] and r.get("ctrl") == alvo["ctrl"] and r.get("sensor") == alvo["sensor"]
                and (r.get("quant") or "none") == alvo["quant"] and int(r.get("seed")) == alvo["seed"])
    except (TypeError, ValueError):
        return False


def amostra(linhas, n, ctrls, seed=0):
    """Amostra deterministica (random.Random(seed)) de n linhas, cobrindo o maior numero possivel de controladores pedidos."""
    cand = [r for r in linhas if r.get("ctrl") in ctrls]
    rng = random.Random(seed)
    rng.shuffle(cand)
    vistos, esc = set(), []
    for r in cand:
        if r["ctrl"] not in vistos and len(esc) < n:
            vistos.add(r["ctrl"])
            esc.append(r)
    for r in cand:
        if len(esc) >= n:
            break
        if r not in esc:
            esc.append(r)
    return esc


def localiza(pasta, alvos):
    """Percorre a pasta e, para cada .json com lista 'resultados', conta as execucoes que casam com cada alvo e mostra o contrato declarado. Retorna a lista de ocorrencias."""
    import os
    achados = []
    for raiz, _, arqs in os.walk(pasta):
        for f in sorted(arqs):
            if not f.lower().endswith(".json"):
                continue
            p = os.path.join(raiz, f)
            try:
                d = json.load(open(p, encoding="utf-8"))
            except Exception:
                continue
            rows = d.get("resultados") if isinstance(d, dict) else None
            if not isinstance(rows, list):
                continue
            contr = d.get("contrato_sha256") or d.get("contratos") or d.get("contrato")
            for al in alvos:
                n = sum(1 for r in rows if isinstance(r, dict) and casa(r, al))
                if n:
                    achados.append({"arquivo": p, "alvo": al, "n": n, "contrato": contr, "n_linhas_arquivo": len(rows)})
    return achados


def roda(m, r, norb, sint, ckpt, PROJETO_1P0):
    """Reexecuta a linha r com o modulo m. Retorna (resultado | None, motivo_da_pulada | None)."""
    quant = r.get("quant") or "none"
    qkw = {} if quant == "none" else {"quant_mode": quant}
    over = None
    if r["ctrl"] == "R_SINT":
        e = (sint or {}).get("sensores", {}).get(m.chave_sintonia(r["sensor"], quant))
        if not e or not e.get("viavel"):
            return None, "sem sintonia viavel na pasta"
        over = {"r_kp": e["kp"], "r_ki": e["ki"], "r_margin": e["margem"]}
    dt = r.get("dt_ctrl")
    c = PROJETO_1P0 if (not _num(dt) or float(dt) == 60.0) else dict(PROJETO_1P0, nome="PROJETO_1P0_dt%d" % int(dt), dt_ctrl=float(dt))
    mt = r.get("mtotal")
    novo = m.run_scenario(r["cenario"], r["ctrl"], int(r["seed"]), c=c, n_orb=norb, sensor=r["sensor"], ckpt=ckpt, m_total=(float(mt) if _num(mt) else None), cfg_over=over,
                          burst_per_orbit=int(r.get("burst_per_orbit") or 4), **qkw)
    return novo, None


def autoteste():
    # tolerancia: arredondamento a 7 algarismos NAO e diferenca; divergencia real e
    assert compara({"tj_max_C": 79.80263, "tops_frac_last": 0.8833358}, {"tj_max_C": 79.8026329483144, "tops_frac_last": 0.8833358467309673}) == (2, [])
    n, d = compara({"tj_max_C": 78.791}, {"tj_max_C": 78.695})
    assert n == 1 and d[0]["campo"] == "tj_max_C" and abs(d[0]["dif_abs"] - 0.096) < 1e-9
    n, d = compara({"n_infeasible": 5.0}, {"n_infeasible": 2.0})
    assert n == 1 and len(d) == 1
    assert compara({"a": 1.0}, {"tj_max_C": 1.0}) == (0, []) and compara({"tj_max_C": None}, {"tj_max_C": 1.0}) == (0, [])
    assert compara({"tj_max_C": 1.0}, {"tj_max_C": 1.0 + 1e-10}, tol_abs=TOL_ENTRE[0], tol_rel=TOL_ENTRE[1])[1] != []      # entre modulos o criterio e estrito
    # alvo
    a = parse_alvo("nominal:TEMS_RC3:sem_calibracao:none:27")
    assert a == {"cenario": "nominal", "ctrl": "TEMS_RC3", "sensor": "sem_calibracao", "quant": "none", "seed": 27}
    for ruim in ("nominal:TEMS_RC3:sem_calibracao:none", "a:b:c:d:x"):
        try:
            parse_alvo(ruim)
            raise AssertionError("deveria recusar %r" % ruim)
        except ValueError:
            pass
    assert casa({"cenario": "nominal", "ctrl": "TEMS_RC3", "sensor": "sem_calibracao", "quant": None, "seed": 27.0}, a)
    assert not casa({"cenario": "nominal", "ctrl": "TEMS_RC3", "sensor": "sem_calibracao", "quant": "trunc", "seed": 27}, a)
    # amostra deterministica
    L = [{"ctrl": "S1", "seed": s} for s in range(5)] + [{"ctrl": "R_SINT", "seed": 0}, {"ctrl": "TEMS_RC3", "seed": 0}]
    e = amostra(L, 3, ("S1", "R_SINT", "TEMS_RC3"))
    assert {r["ctrl"] for r in e} == {"S1", "R_SINT", "TEMS_RC3"} and e == amostra(L, 3, ("S1", "R_SINT", "TEMS_RC3"))
    # localiza (precisa de os/tempfile; pulado onde nao houver)
    try:
        import os
        import tempfile
    except ImportError:
        print("autoteste OK (parte de arquivos pulada)")
        return
    with tempfile.TemporaryDirectory() as t:
        os.makedirs(os.path.join(t, "partes"))
        json.dump({"contrato_sha256": "AAA", "resultados": [{"cenario": "nominal", "ctrl": "TEMS_RC3", "sensor": "sem_calibracao", "quant": None, "seed": 27}, {"ctrl": "S1"}]},
                  open(os.path.join(t, "partes", "p1.json"), "w", encoding="utf-8"))
        json.dump({"contratos": ["BBB", "CCC"], "resultados": [{"cenario": "nominal", "ctrl": "S1", "sensor": "ideal", "quant": "none", "seed": 1}]}, open(os.path.join(t, "junto.json"), "w", encoding="utf-8"))
        open(os.path.join(t, "lixo.json"), "w", encoding="utf-8").write("{nao e json")
        ach = localiza(t, [a])
        assert len(ach) == 1 and ach[0]["contrato"] == "AAA" and ach[0]["n"] == 1 and ach[0]["arquivo"].endswith("p1.json"), ach
    print("autoteste OK")


def main(argv=None):
    import argparse
    import importlib
    import os
    ap = argparse.ArgumentParser(description="A-01: reexecuta execucoes gravadas e compara com o JSON (somente leitura do projeto)")
    ap.add_argument("--autoteste", action="store_true")
    ap.add_argument("--pasta", default="m5_n20_4860_v2_dev")
    ap.add_argument("--json", default="m5_campanha_nominal.json")
    ap.add_argument("--n", type=int, default=4)
    ap.add_argument("--ctrls", nargs="+", default=["S1", "R_SINT", "TEMS_RC3"])
    ap.add_argument("--alvo", nargs="+", default=None, help="cenario:ctrl:sensor:quant:seed (substitui a amostragem)")
    ap.add_argument("--localiza", nargs="+", default=None, help="so lista os arquivos da pasta que contem a execucao e o contrato declarado")
    ap.add_argument("--modulos", nargs="+", default=["marco5_tems"], help="modulos a comparar (ex.: marco5_tems marco5_tems_orig)")
    ap.add_argument("--ckpt", default="v2c.pt")
    ap.add_argument("--semente-amostra", type=int, default=0)
    ap.add_argument("--out", default="reproduz_amostra.json")
    a = ap.parse_args(argv)
    if a.autoteste:
        return autoteste()
    if a.localiza:
        for ach in localiza(a.pasta, [parse_alvo(s) for s in a.localiza]):
            print("%-70s n=%d de %d linhas | contrato: %s" % (ach["arquivo"], ach["n"], ach["n_linhas_arquivo"], ach["contrato"]))
        return
    from contrato_parametros import PROJETO_1P0, contract_hash
    mods = [(nome, importlib.import_module(nome)) for nome in a.modulos]
    cfg = json.load(open(os.path.join(a.pasta, "campanha_config.json"), encoding="utf-8"))
    dados = json.load(open(os.path.join(a.pasta, a.json), encoding="utf-8"))
    linhas = dados["resultados"] if isinstance(dados, dict) else dados
    sint = None
    p_s = os.path.join(a.pasta, "sintonia_reativo.json")
    if os.path.exists(p_s):
        sint = json.load(open(p_s, encoding="utf-8"))
    norb = int(cfg["norb"])
    if a.alvo:
        alvos = [parse_alvo(s) for s in a.alvo]
        escolhidas = [r for r in linhas if any(casa(r, al) for al in alvos)]
        if not escolhidas:
            raise SystemExit("nenhuma execucao de %s casa com --alvo %s (use --localiza para achar o arquivo certo)" % (a.json, a.alvo))
    else:
        escolhidas = amostra(linhas, a.n, tuple(a.ctrls), a.semente_amostra)
    res = {"versao_script": 2, "pasta": a.pasta, "json": a.json, "norb": norb, "modulos": a.modulos, "contrato_gravado": dados.get("contratos") if isinstance(dados, dict) else None,
           "contrato_atual": contract_hash(PROJETO_1P0), "criterio": {"gravado_x_novo": {"tol_abs": TOL_ABS, "tol_rel": TOL_REL}, "entre_modulos": {"tol_abs": TOL_ENTRE[0], "tol_rel": TOL_ENTRE[1]}},
           "execucoes": []}
    for r in escolhidas:
        ident = [r.get("cenario"), r["ctrl"], r.get("sensor"), r.get("quant") or "none", r.get("seed")]
        item = {"id": ident, "contrato_da_linha": r.get("contrato_sha256"), "por_modulo": {}}
        novos = {}
        for nome, m in mods:
            novo, motivo = roda(m, r, norb, sint, a.ckpt, PROJETO_1P0)
            if novo is None:
                item["por_modulo"][nome] = {"pulada": motivo}
                continue
            novos[nome] = novo
            n, dif = compara(r, novo)
            item["por_modulo"][nome] = {"campos_comparados": n, "igual": (n > 0 and not dif), "diferencas": dif}
            print("%-58s %-18s %s (%d campos)" % (ident, nome, "IGUAL" if (n > 0 and not dif) else ("SEM CAMPOS" if n == 0 else "DIFERE: " + ", ".join(d["campo"] for d in dif)), n))
        nomes = list(novos)
        if len(nomes) >= 2:
            n, dif = compara(novos[nomes[0]], novos[nomes[1]], tol_abs=TOL_ENTRE[0], tol_rel=TOL_ENTRE[1])
            item["entre_modulos"] = {"par": nomes[:2], "campos_comparados": n, "identicos": (n > 0 and not dif), "diferencas": dif}
            print("%-58s %s x %s: %s" % (ident, nomes[0], nomes[1], "IDENTICOS" if (n > 0 and not dif) else "DIFEREM: " + ", ".join(d["campo"] for d in dif)))
        res["execucoes"].append(item)
    res["resumo"] = {"n": len(res["execucoes"]),
                     "iguais_ao_gravado_por_modulo": {nome: sum(1 for x in res["execucoes"] if x["por_modulo"].get(nome, {}).get("igual")) for nome, _ in mods},
                     "diferem_do_gravado_por_modulo": {nome: sum(1 for x in res["execucoes"] if x["por_modulo"].get(nome, {}).get("diferencas")) for nome, _ in mods}}
    with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print(res["resumo"], "-> gravado:", a.out)


if "artifact_strings" in globals():      # validacao no sandbox (sem os/torch): so as funcoes puras
    autoteste()
    result = {"json": json.dumps({"autoteste": "OK"})}
elif __name__ == "__main__":
    main()
