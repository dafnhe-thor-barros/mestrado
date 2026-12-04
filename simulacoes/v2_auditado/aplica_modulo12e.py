"""aplica_modulo12e.py -- Modulo #9 (decisao do usuario): a referencia do solver da auditoria passa a N=160 nos e dt=1,0 s (antes 80 e 2,0 s), por TROCA EXATA DE TEXTO.
Motivo: com a referencia fina (saida_m9_ref160.json) o pior caso da PINN no dominio e 1,08662 C (1,087 arredondado, como no Capitulo 4, L69); com a grossa era 1,08648 C (1,086). A maior diferenca
entre as duas referencias nas metricas comparadas foi 1,2e-3 C (RC3, p95); nenhum caso passa de 1,09 K em nenhuma das duas. O benchmark dos solvers extras (erro_solver) ja usa N_ref=160, dt_ref=1,0.
Custo: a auditoria completa leva ~133 s (antes ~61 s).
As ancoras vem das SUAS saidas (Select-String: linhas 576 e 577 de auditoria_marco4_robusta.py). A troca do docstring (linha 18) e OPCIONAL: so se o trecho aparecer exatamente 1 vez.
O JSON de saida continua registrando proveniencia.solver_referencia, entao resultados antigos (80/2) e novos (160/1) sao distinguiveis.
Uso:  python aplica_modulo12e.py --dry-run   |   python aplica_modulo12e.py
Grava <arquivo>.bak_modulo12e antes de alterar; preserva CRLF/LF; se alguma troca OBRIGATORIA nao casar exatamente 1 vez, NADA e gravado.
"""
try:
    from aplica_modulo12 import aplica
except ImportError:      # copia identica da funcao (arquivo isolado)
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

TROCAS = [
    ('ap.add_argument("--ref-N", type=int, default=80, help="nos do solver de referencia (padrao 80)")',
     'ap.add_argument("--ref-N", type=int, default=160, help="nos do solver de referencia (padrao 160; ate o Modulo #12 era 80)")'),
    ('ap.add_argument("--ref-dt", type=float, default=2.0, help="passo do solver de referencia em s (padrao 2)")',
     'ap.add_argument("--ref-dt", type=float, default=1.0, help="passo do solver de referencia em s (padrao 1; ate o Modulo #12 era 2)")'),
]
OPCIONAL = [("(solver de referencia; padrao 80 e 2 s)", "(solver de referencia; padrao 160 e 1 s desde o Modulo #12, antes 80 e 2 s)")]
ALVO = "auditoria_marco4_robusta.py"
ALVOS = [(ALVO, TROCAS)]      # no mesmo formato dos outros aplica_*.py (o teste usa dict(ALVOS))


def main():
    import argparse
    import os
    ap = argparse.ArgumentParser(description="Aplica o patch da referencia 160/1,0 (Modulo #9)")
    ap.add_argument("--dir", default=".")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    p = os.path.join(a.dir, ALVO)
    if not os.path.exists(p):
        print("%s ausente" % ALVO)
        raise SystemExit(1)
    raw = open(p, "rb").read()
    crlf = b"\r\n" in raw
    txt = raw.decode("utf-8").replace("\r\n", "\n")
    try:
        novo, rel = aplica(txt, TROCAS)
    except ValueError as e:
        print("%-32s FALHOU, nada gravado: %s" % (ALVO, e))
        raise SystemExit(1)
    opc = []
    for velho, nv in OPCIONAL:
        n = novo.count(velho)
        if nv in novo:
            opc.append("ja_aplicada")
        elif n == 1:
            novo = novo.replace(velho, nv)
            opc.append("aplicada")
        else:
            opc.append("pulada(%d ocorrencias)" % n)
    print("%-32s obrigatorias: %s | opcional: %s" % (ALVO, ", ".join("%d:%s" % r for r in rel), ", ".join(opc)))
    if a.dry_run or (all(s == "ja_aplicada" for _, s in rel) and all(s != "aplicada" for s in opc)):
        return
    bak = p + ".bak_modulo12e"
    if not os.path.exists(bak):
        open(bak, "wb").write(raw)
    open(p, "wb").write((novo.replace("\n", "\r\n") if crlf else novo).encode("utf-8"))
    print("gravado:", p)


if __name__ == "__main__":
    main()
