"""aplica_modulo12b.py -- Modulo #12, Etapa 2, PARTE 2 (RC-04, RC-05, RC-06, RC-07) por TROCA EXATA DE TEXTO. Mesmo metodo do aplica_modulo12.py (precisa estar na mesma pasta).
  RC-05  P4 conta os pares descartados por ter < 2 pontos no Pareto (antes: 'continue' silencioso)         -> detalhe[].n_desc_menos_de_2_pontos_no_pareto e P4.pares_descartados_menos_de_2_pontos_no_pareto
  RC-07  P4 reporta a semi-amplitude do IC t-Bonferroni (~ menor diferenca detectavel) e avisa que EMPATE nao e equivalencia -> detalhe[].semi_amplitude_ic_bonferroni_vazao
  RC-06  P5: calcula_veredito(..., janela_k=None). Com janela_k=k, a fracao de PUE periodico usa janela_pue.avalia_run (k orbitas, listas orb_*) em vez de dE_over_ti_last3 (3 orbitas).
         Padrao (None) = comportamento atual. junta_campanhas.py ganha --janela-p5 (usa a mesma janela k do --janela).
  RC-04  junta_campanhas.py avisa identidades de execucao repetidas DENTRO de uma pasta (inclusive com uma pasta so). So AVISA: nao sei quais colunas distinguem execucoes legitimas em todos os blocos.
NAO feito aqui (o codigo nao foi lido): cfg_id sem chunk/sensores/quants/mt/pert/hash do rtune (parte do RC-04), RC-02, RC-03, RC-09, A-01.
Uso:  python aplica_modulo12b.py --dry-run   |   python aplica_modulo12b.py
Grava <arquivo>.bak_modulo12b antes de alterar; preserva CRLF/LF; se alguma troca nao casar exatamente 1 vez, NADA e gravado naquele arquivo.
"""
try:
    from aplica_modulo12 import aplica
except ImportError:      # sandbox de validacao (sem o outro arquivo na pasta): copia identica da funcao
    def aplica(txt, trocas):
        rel = []
        for i, (velho, novo) in enumerate(trocas, 1):
            n = txt.count(velho)
            if novo in txt:
                rel.append((i, "ja_aplicada"))
            elif n == 1:
                txt = txt.replace(velho, novo)
                rel.append((i, "aplicada"))
            else:
                raise ValueError("troca %d: texto antigo aparece %d vez(es) (esperado 1): %r" % (i, n, velho[:80]))
        return txt, rel

RCB = [
    # --- assinatura (RC-06)
    ("def calcula_veredito(linhas, lat=None, tol_soc=1e-6, diverg=None):",
     "def calcula_veredito(linhas, lat=None, tol_soc=1e-6, diverg=None, janela_k=None):"),
    # --- RC-05: contador de pares descartados
    ("    p4_raw = []\n    for sn in sorted(set(par[\"sensor\"]) & set(ref[\"sensor\"])):",
     "    p4_raw, p4_sem = [], {}      # RC-05: p4_sem[(sensor, ctrl)] = pares descartados por < 2 pontos no Pareto\n    for sn in sorted(set(par[\"sensor\"]) & set(ref[\"sensor\"])):"),
    ("            diffs, f_ac, f_ab = [], 0, 0",
     "            diffs, f_ac, f_ab, f_sem = [], 0, 0, 0"),
    ("                if len(c) < 2:\n                    continue",
     "                if len(c) < 2:\n                    f_sem += 1      # RC-05: antes descartado em silencio\n                    continue"),
    ("            p4_raw.append((sn, ct, diffs, f_ac, f_ab))",
     "            p4_sem[(sn, ct)] = f_sem\n            p4_raw.append((sn, ct, diffs, f_ac, f_ab))"),
    # --- RC-05 / RC-07: campos novos por linha do P4
    ("\"metodo_ic\": \"t_student_pareado_bonferroni\", \"classe\": cl,",
     "\"metodo_ic\": \"t_student_pareado_bonferroni\", \"classe\": cl,\n"
     "                      \"n_desc_menos_de_2_pontos_no_pareto\": p4_sem.get((sn, ct), 0),\n"
     "                      \"semi_amplitude_ic_bonferroni_vazao\": (None if lo is None else float((hi - lo) / 2.0)),"),
    ("\"nota\": \"EMPATE = IC t de Student",
     "\"nota\": \"RC-07 (Modulo #12): EMPATE NAO e equivalencia; veja tost_equivalente e semi_amplitude_ic_bonferroni_vazao (a semi-amplitude do IC e a ordem da menor diferenca detectavel com estas sementes). \"\n"
     "                       \"RC-05: pares com < 2 pontos no Pareto sao descartados e contados (n_desc_menos_de_2_pontos_no_pareto). EMPATE = IC t de Student"),
    ("    # ---- clausula de falsificacao: estrita + sensibilidade secundaria (pos-hoc)",
     "    out[\"P4\"][\"pares_descartados_menos_de_2_pontos_no_pareto\"] = int(sum(p4_sem.values()))      # RC-05\n"
     "    # ---- clausula de falsificacao: estrita + sensibilidade secundaria (pos-hoc)"),
    # --- RC-06: janela do PUE periodico no P5
    ("    def _pue_frac(g, ct):\n        v = pd.to_numeric(g[g[\"ctrl\"] == ct][\"dE_over_ti_last3\"], errors=\"coerce\").abs().dropna()",
     "    def _pue_frac(g, ct):\n"
     "        if janela_k:      # RC-06 (opt-in): janela de k orbitas pelas listas orb_* (janela_pue.avalia_run); sem listas ou sem orbitas suficientes a execucao nao conta\n"
     "            import janela_pue as _jp\n"
     "            regs = [r for r in g[g[\"ctrl\"] == ct].to_dict(\"records\") if isinstance(r.get(\"orb_soc_end\"), list) and isinstance(r.get(\"orb_ti_Wh\"), list)]\n"
     "            av = [a for a in (_jp.avalia_run(r, int(janela_k)) for r in regs) if a is not None and a.get(\"final_ok\") is not None]\n"
     "            return float(sum(1 for a in av if a[\"final_ok\"]) / len(av)) if av else None\n"
     "        v = pd.to_numeric(g[g[\"ctrl\"] == ct][\"dE_over_ti_last3\"], errors=\"coerce\").abs().dropna()"),
    ("\"detalhe\": rows5, \"latencia_decisao_ms\": lat_txt,",
     "\"detalhe\": rows5, \"janela_pue_k\": (int(janela_k) if janela_k else 3), \"latencia_decisao_ms\": lat_txt,"),
]

JNT = [
    ("NOMES = dict(rc.NOMES)",
     "NOMES = dict(rc.NOMES)\nJANELA_P5 = False   # RC-06: True => o P5 usa a janela de k orbitas (--janela-p5); ajustado em main()"),
    ("def le_latencia(pasta):",
     "def avisos_duplicatas(nome, i):\n"
     "    \"\"\"RC-04: identidades de execucao repetidas DENTRO de uma pasta (ex.: retomada com --chunk diferente gera partes duplicadas). So avisa: se algum bloco tiver outra coluna\n"
     "    distintiva, um aviso pode ser falso positivo; confira os exemplos.\"\"\"\n"
     "    cols = list(dict.fromkeys([\"bloco\"] + list(rc.KEYS) + [\"ctrl\", \"seed\", \"burst_per_orbit\"]))\n"
     "    cont = {}\n"
     "    for r in i[\"linhas\"]:\n"
     "        k = tuple(rc._texto_chave(r.get(c), \"-\") for c in cols)\n"
     "        cont[k] = cont.get(k, 0) + 1\n"
     "    dup = [(k, v) for k, v in cont.items() if v > 1]\n"
     "    if not dup:\n"
     "        return []\n"
     "    return [\"%s: %d identidades de execucao repetidas (%d execucoes a mais); exemplo: %s x%d. Retomada com --chunk diferente? As duplicatas entram em dobro nas medias.\" % (nome, len(dup), sum(v - 1 for _, v in dup), \"|\".join(dup[0][0]), dup[0][1])]\n"
     "\n\n"
     "def le_latencia(pasta):"),
    ("        v = rc.calcula_veredito(linhas, lat, diverg=div)",
     "        v = rc.calcula_veredito(linhas, lat, diverg=div, janela_k=(k if JANELA_P5 else None))"),
    ("    ap.add_argument(\"--out\", default=\"m5_juntas\")",
     "    ap.add_argument(\"--out\", default=\"m5_juntas\")\n"
     "    ap.add_argument(\"--janela-p5\", dest=\"janela_p5\", action=\"store_true\", help=\"RC-06: o P5 usa a janela de PUE periodico de --janela orbitas (padrao: dE_over_ti_last3, 3 orbitas)\")"),
    ("    a = ap.parse_args(argv)\n    if a.autoteste:",
     "    a = ap.parse_args(argv)\n    globals()[\"JANELA_P5\"] = bool(a.janela_p5)\n    if a.autoteste:"),
    ("    erros, avisos = checa_compat(infos, a.forca) if len(infos) > 1 else ([], [])",
     "    erros, avisos = checa_compat(infos, a.forca) if len(infos) > 1 else ([], [])\n"
     "    avisos = list(avisos) + [m for n, i in infos for m in avisos_duplicatas(n, i)]      # RC-04"),
]

ALVOS = [("rodar_campanha_marco5.py", RCB), ("rodar_campanha_marco5_v8.py", RCB), ("junta_campanhas.py", JNT)]


def main():
    import argparse
    import os
    ap = argparse.ArgumentParser(description="Aplica os patches RC-04..RC-07 do Modulo #12 (parte 2)")
    ap.add_argument("--dir", default=".")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    erros = 0
    for nome, trocas in ALVOS:
        p = os.path.join(a.dir, nome)
        if not os.path.exists(p):
            print("%-34s ausente (ignorado)" % nome)
            continue
        raw = open(p, "rb").read()
        crlf = b"\r\n" in raw
        txt = raw.decode("utf-8").replace("\r\n", "\n")
        try:
            novo, rel = aplica(txt, trocas)
        except ValueError as e:
            print("%-34s FALHOU, nada gravado: %s" % (nome, e))
            erros += 1
            continue
        print("%-34s %s" % (nome, ", ".join("%d:%s" % r for r in rel)))
        if a.dry_run or all(s == "ja_aplicada" for _, s in rel):
            continue
        bak = p + ".bak_modulo12b"
        if not os.path.exists(bak):
            open(bak, "wb").write(raw)
        open(p, "wb").write((novo.replace("\n", "\r\n") if crlf else novo).encode("utf-8"))
    raise SystemExit(1 if erros else 0)


def _valida_sandbox():
    """Modo sandbox (so leitura): confere que cada troca casa 1 vez no texto do HEAD e que uma 2a aplicacao e idempotente."""
    import json
    textos = []
    for s in artifact_strings:
        try:
            d = json.loads(s)
        except Exception:
            d = s
        textos.append(d["text"] if isinstance(d, dict) and "text" in d else (d if isinstance(d, str) else json.dumps(d)))
    out = {"n_artefatos": len(textos)}
    for rotulo, marca, trocas in (("rc", "def calcula_veredito", RCB), ("junta", "def checa_compat", JNT)):
        t = next((x for x in textos if marca in x), None)
        out[rotulo + "_lido"] = t is not None
        if t is None:
            continue
        novo, rel = aplica(t, trocas)
        novo2, rel2 = aplica(novo, trocas)
        out[rotulo] = {"1a": [s for _, s in rel], "2a": [s for _, s in rel2], "idempotente": novo2 == novo, "crescimento_linhas": novo.count("\n") - t.count("\n")}
        try:
            import ast
            ast.parse(novo)
            out[rotulo]["sintaxe_ok"] = True
        except SyntaxError as e:
            out[rotulo]["sintaxe_ok"] = "ERRO linha %s: %s" % (e.lineno, e.msg)
        except Exception as e:      # noqa: ast indisponivel no sandbox
            out[rotulo]["sintaxe_ok"] = "nao verificada (%s)" % type(e).__name__
    return {"json": json.dumps(out, ensure_ascii=False)}


if "artifact_strings" in globals():
    result = _valida_sandbox()
elif __name__ == "__main__":
    main()
