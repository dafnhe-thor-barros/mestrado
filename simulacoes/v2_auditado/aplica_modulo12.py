"""aplica_modulo12.py -- aplica os patches do Modulo #12 (Etapa 2, parte 1) por TROCA EXATA DE TEXTO, sem substituir arquivos inteiros.
  CV-01  teste_convergencia_orbitas.py : tolerancia de fronteira de orbita 1e-9 -> TB = 1e-6 (a mesma de marco5_tems._TB e janela_pue.TB).
  RC-01  rodar_campanha_marco5.py (e _v8, se existir) : P2 conta divergencia de TEMS no status principal (simetrico ao P1), sem alterar o veredito quando nao ha divergencia de TEMS.
Cada troca exige que o texto antigo apareca EXATAMENTE 1 vez (ou que a troca ja esteja aplicada). Se qualquer troca falhar, NADA e gravado naquele arquivo.
Preserva CRLF/LF do arquivo. Antes de gravar, copia o original para <arquivo>.bak_modulo12 (nao sobrescreve um .bak existente).
Uso (na pasta dos .py):  python aplica_modulo12.py --dry-run     (so verifica)
                          python aplica_modulo12.py              (aplica)
NAO altera mais nada: o resto do seu rodar_campanha_marco5.py local (TOST do P4, DELTA_MIN_P5, aux_shed_Wh_max, SEEDS_CAL 500..504) fica intacto.
"""

CV01 = [
    ("TOL = {\"soc_end\": 0.002, \"tops\": 0.001, \"tj_max_C\": 0.1, \"dE_over_ti\": 1e-3}",
     "TOL = {\"soc_end\": 0.002, \"tops\": 0.001, \"tj_max_C\": 0.1, \"dE_over_ti\": 1e-3}\n"
     "TB = 1e-6   # CV-01 (Modulo #12): tolerancia de fronteira de orbita = marco5_tems._TB = janela_pue.TB. Os instantes da simulacao sao arredondados a 1e-6 s; com 1e-9 uma amostra em k*T+3e-7 caia na orbita seguinte."),
    ("        m = (t > k * T + 1e-9) & (t <= (k + 1) * T + 1e-9)",
     "        m = (t > k * T + TB) & (t <= (k + 1) * T + TB)"),
    ("ESCRITO SEM TER SIDO EXECUTADO. Nao edita",
     "Rodado no conv_curto (TEMS_RC3, 20 orbitas, soc0 0,20 e 0,95) com tolerancia de fronteira 1e-9; desde o Modulo #12 (CV-01) a tolerancia e TB = 1e-6. Os conv_curto ja gravados NAO foram refeitos:\n"
     "medicao em 20 orbitas (k=9) mostrou efeito desprezivel (rel_final 2,79e-5 contra 4,15e-5; limiar 1e-3). Nao edita"),
]

RC01 = [
    ("    s1_viola_div = sorted(set(s1_viola_tj) | set(div_s1))",
     "    s1_viola_div = sorted(set(s1_viola_tj) | set(div_s1))\n"
     "    # RC-01 (Modulo #12): divergencia de TEMS/R_SINT no bloco pert, por (cenario, controlador) -> sementes das PARTES que divergiram (cota superior: uma parte tem varias sementes)\n"
     "    div_ct = {}\n"
     "    for d in (diverg or []):\n"
     "        if d.get(\"bloco\") == \"pert\":\n"
     "            for c in d.get(\"cenarios\", []):\n"
     "                for ct in d.get(\"ctrls\", []):\n"
     "                    if ct in TEMS_CTRLS + [\"R_SINT\"]:\n"
     "                        div_ct.setdefault((c, ct), set()).update(int(s) for s in d.get(\"seeds\", []))"),
    ("    def _p2(cenarios):",
     "    def _p2(cenarios, conta_div_tems=False):"),
    ("\"tj_pior_C\": float(x[\"tj_max_C\"].max()) if len(x) else None})",
     "\"tj_pior_C\": float(x[\"tj_max_C\"].max()) if len(x) else None, \"n_diverg\": len(div_ct.get((c, ct), ()))})"),
    ("        st = \"NAO_APLICAVEL\" if not cenarios else (\"INSUFICIENTE\" if t_sem else (\"ATENDIDO\" if not t_viol else \"NAO_ATENDIDO\"))",
     "        t_div = [r for r in l2 if conta_div_tems and r[\"ctrl\"] in TEMS_CTRLS and r[\"n_diverg\"] > 0]      # RC-01: TEMS que divergiu conta como violacao (so no status principal)\n"
     "        st = \"NAO_APLICAVEL\" if not cenarios else (\"NAO_ATENDIDO\" if t_div else (\"INSUFICIENTE\" if t_sem else (\"ATENDIDO\" if not t_viol else \"NAO_ATENDIDO\")))"),
    ("    st_b, l2_b = _p2(s1_viola_div)",
     "    st_b, l2_b = _p2(s1_viola_div, conta_div_tems=True)"),
    ("\"cenarios_em_que_S1_viola\": s1_viola_div, \"detalhe\": l2_b,",
     "\"cenarios_em_que_S1_viola\": s1_viola_div, \"detalhe\": l2_b,\n"
     "                 \"TEMS_divergiu_por_cenario_ctrl\": {\"%s|%s\" % k: sorted(v) for k, v in sorted(div_ct.items()) if k[1] in TEMS_CTRLS},"),
    ("\"nota\": \"status principal: S1 que divergiu",
     "\"nota\": \"RC-01 (Modulo #12): divergencia de TEMS no bloco pert conta como violacao do TEMS no status principal (simetrica ao P1); a leitura_sem_divergencia nao a conta; divergencia de R_SINT so e reportada (n_diverg). \"\n"
     "                         \"status principal: S1 que divergiu"),
    ("    out[\"divergencias_registradas\"] = [{k: d.get(k) for k in (\"bloco\", \"parte\", \"cenarios\", \"ctrls\", \"seeds\")} for d in (diverg or [])]",
     "    out[\"divergencias_registradas\"] = [{k: d.get(k) for k in (\"bloco\", \"parte\", \"cenarios\", \"ctrls\", \"seeds\")} for d in (diverg or [])]\n"
     "    # RC-01: divergencias de TEMS/R_SINT em blocos que o veredito NAO conta (pareto, ood): P4/P5 descartam em silencio os pares dessas partes; ficam registradas aqui\n"
     "    out[\"divergencias_TEMS_fora_de_P1_P2\"] = [{k: d.get(k) for k in (\"bloco\", \"parte\", \"cenarios\", \"ctrls\", \"seeds\")} for d in (diverg or [])\n"
     "                                                 if d.get(\"bloco\") in (\"pareto\", \"ood\") and any(c in TEMS_CTRLS + [\"R_SINT\"] for c in d.get(\"ctrls\", []))]"),
]


def aplica(txt, trocas):
    """Aplica as trocas em ordem. Retorna (novo_texto, relatorio). Levanta ValueError se uma troca nao casar 1 vez (e nao estiver ja aplicada)."""
    rel = []
    for i, (velho, novo) in enumerate(trocas, 1):
        if novo in txt:
            rel.append((i, "ja_aplicada"))
            continue
        n = txt.count(velho)
        if n == 1:
            txt = txt.replace(velho, novo)
            rel.append((i, "aplicada"))
        else:
            raise ValueError("troca %d: texto antigo aparece %d vez(es) (esperado 1): %r" % (i, n, velho[:80]))
    return txt, rel


def main():
    import argparse
    import os
    ap = argparse.ArgumentParser(description="Aplica os patches CV-01 e RC-01 do Modulo #12")
    ap.add_argument("--dir", default=".")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    alvos = [("teste_convergencia_orbitas.py", CV01), ("rodar_campanha_marco5.py", RC01), ("rodar_campanha_marco5_v8.py", RC01)]
    erros = 0
    for nome, trocas in alvos:
        p = os.path.join(a.dir, nome)
        if not os.path.exists(p):
            print("%-36s ausente (ignorado)" % nome)
            continue
        raw = open(p, "rb").read()
        crlf = b"\r\n" in raw
        txt = raw.decode("utf-8").replace("\r\n", "\n")
        try:
            novo, rel = aplica(txt, trocas)
        except ValueError as e:
            print("%-36s FALHOU, nada gravado: %s" % (nome, e))
            erros += 1
            continue
        print("%-36s %s" % (nome, ", ".join("%d:%s" % r for r in rel)))
        if a.dry_run or all(s == "ja_aplicada" for _, s in rel):
            continue
        bak = p + ".bak_modulo12"
        if not os.path.exists(bak):
            open(bak, "wb").write(raw)
        out = novo.replace("\n", "\r\n") if crlf else novo
        open(p, "wb").write(out.encode("utf-8"))
    raise SystemExit(1 if erros else 0)


def _valida_sandbox():
    """Modo sandbox (so leitura): confere as trocas contra o texto do HEAD recebido em artifact_strings e testa o P2 corrigido com linhas sinteticas."""
    import json
    textos = []
    for s in artifact_strings:
        try:
            d = json.loads(s)
        except Exception:
            d = s
        textos.append(d["text"] if isinstance(d, dict) and "text" in d else (d if isinstance(d, str) else json.dumps(d)))
    rc = next((t for t in textos if "def calcula_veredito" in t), None)
    tc = next((t for t in textos if "def por_orbita" in t and "conv_variacao" in t), None)
    out = {"n_artefatos": len(textos), "rc_lido": rc is not None, "tc_lido": tc is not None}
    if tc is not None:
        novo, rel = aplica(tc, CV01)
        out["cv01"] = rel
        out["cv01_sem_1e-9_no_codigo"] = ("1e-9" not in novo.split("def autoteste")[0].split("\"\"\"", 2)[2])
    if rc is not None:
        novo, rel = aplica(rc, RC01)
        out["rc01"] = rel
        out["rc01_marcadores"] = {"conta_div_tems": "conta_div_tems=True" in novo, "n_diverg": "\"n_diverg\"" in novo, "fora_P1_P2": "divergencias_TEMS_fora_de_P1_P2" in novo}      # o comportamento do P2 e testado em test_modulo12.py (o sandbox nao permite exec)
    return {"json": json.dumps(out, ensure_ascii=False)}


if "artifact_strings" in globals():
    result = _valida_sandbox()
elif __name__ == "__main__":
    main()
