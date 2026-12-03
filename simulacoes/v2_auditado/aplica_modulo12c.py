"""aplica_modulo12c.py -- Modulo #12, Etapa 2, PARTE 3 (RC-02, RC-03, RC-04/cfg_id, RC-09) por TROCA EXATA DE TEXTO. Mesmo metodo do aplica_modulo12.py/12b.
  RC-02  --strict (opt-in): liga M5_STRICT=1 sem exigir --nova. Padrao inalterado (so --nova liga o modo estrito).
  RC-03  --seeds-cal (opt-in; padrao = SEEDS_CAL), --norb-verif-sint (opt-in; repassa --norb-verif ao sintonia_reativo v8) e AVISO quando --norb-sint < 4. Nao muda o padrao.
  RC-04  campanha_proveniencia.json (historico de execucoes, arquivo NOVO; nao entra no cfg_id, entao nao quebra a retomada de pastas antigas). Na retomada AVISA (nao recusa) se
         chunk, sensores, quants, mt, pert ou o hash da sintonia mudaram desde a execucao anterior.
  RC-09  o resumo passa a calcular o SHA-256 com fim de linha normalizado para LF e acrescenta o hash dos arquivos que ele omitia (marco5_orbitas, janela_pue, junta_campanhas, rodar_campanha_longa, ...).
         ATENCAO: os hashes do resumo mudam de valor em relacao a resumos antigos (antes: bytes crus). O resumo registra 'sha256_normalizacao': 'LF'.
NAO feito: A-02 (1.768 x 1.728 execucoes); LaTeX. O A-01 esta no reproduz_amostra.py (arquivo novo, nao altera nada).
Uso:  python aplica_modulo12c.py --dry-run   |   python aplica_modulo12c.py
Grava <arquivo>.bak_modulo12c antes de alterar; preserva CRLF/LF; se alguma troca nao casar exatamente 1 vez, NADA e gravado naquele arquivo.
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

_ARG_NOVA = '    ap.add_argument("--nova", action="store_true", help="campanha final: exige --out sem partes/sintonia (sem cache)")'

_ARGS_NOVOS = (
    '\n    ap.add_argument("--strict", action="store_true", help="RC-02: M5_STRICT=1 (checkpoint treinado em outra planta = erro) sem exigir --nova")'
    '\n    ap.add_argument("--seeds-cal", dest="seeds_cal", nargs="+", type=int, default=None, help="RC-03: sementes de CALIBRACAO do R_SINT (padrao: SEEDS_CAL); precisam ser disjuntas das de teste")'
    '\n    ap.add_argument("--norb-verif-sint", dest="norb_verif_sint", type=int, default=None, help="RC-03: repassa --norb-verif ao sintonia_reativo (reavalia so o ponto escolhido num horizonte maior)")'
)

_AUX = r'''def _sha_lf(path, _resumo=False):
    """RC-09 (Modulo #12): SHA-256 do arquivo com fim de linha normalizado para LF (comparavel entre Windows e Linux)."""
    return hashlib.sha256(open(path, "rb").read().replace(b"\r\n", b"\n")).hexdigest().upper()


ARQUIVOS_PROVENIENCIA = ("marco5_tems.py", "marco5_orbitas.py", "janela_pue.py", "sintonia_reativo.py", "rodar_campanha_marco5.py", "rodar_campanha_longa.py", "junta_campanhas.py",
                         "contrato_parametros.py", "modelo_pinn.py", "modelo_termico.py", "modelo_bess.py", "modelo_barramento.py", "modelo_ia.py", "modelo_fv.py", "modelo_orbital.py")
CHAVES_RETOMADA = ("chunk", "sensores", "quants", "mt", "pert", "rtune_sha256")


def _sha_extra():
    """RC-09: hash LF-normalizado dos arquivos que geram a campanha, inclusive os que o resumo antigo omitia (None se ausente)."""
    return {f: (_sha_lf(os.path.join(AQUI, f)) if os.path.exists(os.path.join(AQUI, f)) else None) for f in ARQUIVOS_PROVENIENCIA}


def registra_proveniencia(out, cfg, a, seeds_cal, contrato_sha):
    """RC-04/RC-02/RC-03/RC-09 (Modulo #12): acrescenta uma entrada a campanha_proveniencia.json e AVISA (nao recusa) se a retomada mudou chunk, sensores, quants, mt, pert ou a sintonia.
    O cfg_id do campanha_config.json NAO muda (pastas antigas continuam retomaveis). Retorna a lista de avisos."""
    import datetime
    import platform
    p = os.path.join(out, "campanha_proveniencia.json")
    rtune = cfg.get("rtune")
    atual = {"chunk": cfg["chunk"], "sensores": list(cfg["sensores"]), "quants": list(cfg["quants"]), "mt": list(cfg["mt"]), "pert": [str(x) for x in cfg["pert"]],
             "rtune_sha256": (_sha_lf(rtune) if rtune and os.path.exists(rtune) else None)}
    hist = {"execucoes": []}
    if os.path.exists(p):
        try:
            hist = json.load(open(p, encoding="utf-8"))
        except Exception:
            hist = {"execucoes": []}
    avisos = []
    if hist.get("execucoes"):
        ant = hist["execucoes"][-1].get("retomada", {})
        for k in CHAVES_RETOMADA:
            if k in ant and ant[k] is not None and atual[k] is not None and ant[k] != atual[k]:
                avisos.append("RC-04: %s mudou desde a execucao anterior (%r -> %r); as partes ja gravadas ficam no cache e podem duplicar ou misturar configuracoes" % (k, ant[k], atual[k]))
    hist.setdefault("execucoes", []).append({"data_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "argv": list(sys.argv[1:]),
                                             "nova": bool(a.nova), "strict": os.environ.get("M5_STRICT") == "1", "quick": bool(a.quick), "norb": cfg["norb"], "norb_sint": a.norb_sint,
                                             "seeds": list(cfg["seeds"]), "seeds_cal": [int(s) for s in seeds_cal], "burst_per_orbit": cfg["burst_per_orbit"], "ckpt": a.ckpt,
                                             "contrato_sha256": contrato_sha, "retomada": atual, "sha256_lf": _sha_extra(), "python": sys.version.split()[0], "plataforma": platform.platform()})
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(hist, fh, ensure_ascii=False, indent=1)
    for m in avisos:
        print("AVISO:", m)
    return avisos


'''

_MAIN_VELHO = 'def main(argv=None):\n    ap = argparse.ArgumentParser(description="Campanha do Marco 5")'

_BLOCO_SEEDS_CAL = r'''    # RC-03 (Modulo #12): --seeds-cal / --norb-verif-sint (opt-in) e aviso de --norb-sint curto; o padrao continua SEEDS_CAL
    seeds_cal = [int(s) for s in a.seeds_cal] if a.seeds_cal else ([SEEDS_CAL[0]] if a.quick else list(SEEDS_CAL))
    if a.seeds_cal:
        if len(set(seeds_cal)) != len(seeds_cal):
            raise SystemExit("--seeds-cal com repeticao")
        if set(seeds_cal) & set(seeds):
            raise SystemExit("--seeds-cal coincide com --seeds (calibracao e teste precisam ser disjuntas): %s" % sorted(set(seeds_cal) & set(seeds)))
        _i, _j = sint.index("--seeds-cal"), sint.index("--norb")
        sint = sint[:_i + 1] + [str(s) for s in seeds_cal] + sint[_j:]
    if a.norb_verif_sint:
        sint = sint + ["--norb-verif", str(a.norb_verif_sint)]
    if a.norb_sint < 4 and not a.quick:
        print("AVISO (RC-03): --norb-sint=%d < 4: a 'ultima orbita' da sintonia pode conter o transitorio de partida do BESS; use --norb-sint >= 4 (a v2_dev usou 6) ou --norb-verif-sint." % a.norb_sint)
'''

_CONF = '"contrato_sha256": contract_hash(PROJETO_1P0), "planta_sha256": plant_fingerprint()}, a.nova, a.ignora_config)'

RCC = [
    (_ARG_NOVA, _ARG_NOVA + _ARGS_NOVOS),
    (_MAIN_VELHO, _AUX + _MAIN_VELHO),
    ("    B = monta(cfg)\n    if a.dry_run:", _BLOCO_SEEDS_CAL + "    B = monta(cfg)\n    if a.dry_run:"),
    ("    if a.nova:\n        os.environ[\"M5_STRICT\"] = \"1\"", "    if a.nova or a.strict:      # RC-02\n        os.environ[\"M5_STRICT\"] = \"1\""),
    (_CONF, _CONF + "\n    registra_proveniencia(out, cfg, a, seeds_cal, contract_hash(PROJETO_1P0))      # RC-04"),
    ("hashlib.sha256(open(os.path.join(AQUI, f), \"rb\").read()).hexdigest().upper()", "_sha_lf(os.path.join(AQUI, f), True)"),
    ("\"sha256_arquivos\": sha, \"LIM_PUE(|dE|)\": LIM_PUE,", "\"sha256_arquivos\": sha, \"sha256_normalizacao\": \"LF\", \"sha256_arquivos_modulo12\": _sha_extra(), \"LIM_PUE(|dE|)\": LIM_PUE,"),
]

ALVOS = [("rodar_campanha_marco5.py", RCC), ("rodar_campanha_marco5_v8.py", RCC)]


def main():
    import argparse
    import os
    ap = argparse.ArgumentParser(description="Aplica os patches RC-02, RC-03, RC-04 (proveniencia) e RC-09 do Modulo #12 (parte 3)")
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
        bak = p + ".bak_modulo12c"
        if not os.path.exists(bak):
            open(bak, "wb").write(raw)
        open(p, "wb").write((novo.replace("\n", "\r\n") if crlf else novo).encode("utf-8"))
    raise SystemExit(1 if erros else 0)


def _valida_sandbox():
    """Modo sandbox (so leitura): confere que cada troca casa 1 vez no texto do HEAD, que a 2a aplicacao e idempotente e que a sintaxe do resultado e valida."""
    import json
    textos = []
    for s in artifact_strings:
        try:
            d = json.loads(s)
        except Exception:
            d = s
        textos.append(d["text"] if isinstance(d, dict) and "text" in d else (d if isinstance(d, str) else json.dumps(d)))
    out = {"n_artefatos": len(textos)}
    t = next((x for x in textos if "def calcula_veredito" in x), None)
    out["rc_lido"] = t is not None
    if t is not None:
        novo, rel = aplica(t, RCC)
        novo2, rel2 = aplica(novo, RCC)
        out["rc"] = {"1a": [s for _, s in rel], "2a": [s for _, s in rel2], "idempotente": novo2 == novo, "crescimento_linhas": novo.count("\n") - t.count("\n"),
                     "hash_antigo_restante": novo.count("hashlib.sha256(open(os.path.join(AQUI, f)"), "sha_lf_chamadas": novo.count("_sha_lf(")}
        try:
            import ast
            ast.parse(novo)
            out["rc"]["sintaxe_ok"] = True
        except SyntaxError as e:
            out["rc"]["sintaxe_ok"] = "ERRO linha %s: %s" % (e.lineno, e.msg)
        except Exception as e:      # noqa
            out["rc"]["sintaxe_ok"] = "nao verificada (%s)" % type(e).__name__
    return {"json": json.dumps(out, ensure_ascii=False)}


if "artifact_strings" in globals():
    result = _valida_sandbox()
elif __name__ == "__main__":
    main()
