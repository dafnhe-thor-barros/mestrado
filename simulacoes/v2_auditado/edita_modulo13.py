import os, sys
DIAG, FIGS = "gerar_diagrama_controle_tems.py", "gerar_figuras_marco5.py"
TROCAS = {
 DIAG: [
  (r'Preditor PINN (v2c)\nMLP 4x64 (8,70 ms)\nBarreira OOD',
   r'Preditor PINN (v2c)\n2 MLP 4x64 (26.178 parâm.)\nBarreira OOD'),
  (r'Preditor / Fallback RC3\n3 nós (49,35 ms)', r'Preditor / Fallback RC3\n3 nós'),
  (r'10 iterações (1,08 MHz)\n',
   r'10 iterações (1,08 MHz)\nDecisão (média): PINN 8,70 ms | RC3 49,35 ms\n'),
 ],
 FIGS: [
  ('# (b) Latencia isolada (m5_n20_4860_s10_29)',
   '# (b) Latencia isolada (m5_n20_4860_v2_dev/latencia_isolada.json; decision_ms_mean = decisao completa)'),
 ],
}
def aplica(txt, trocas):
    rel = []
    for i, (a, b) in enumerate(trocas, 1):
        if b in txt:
            rel.append((i, "ja_aplicada"))
        elif txt.count(a) == 1:
            txt = txt.replace(a, b); rel.append((i, "aplicada"))
        else:
            raise ValueError("troca %d: texto antigo aparece %d vez(es)" % (i, txt.count(a)))
    return txt, rel
if __name__ == "__main__":
    erros = 0
    for nome, trocas in TROCAS.items():
        raw = open(nome, "rb").read()
        crlf = b"\r\n" in raw
        txt = raw.decode("utf-8").replace("\r\n", "\n")
        try:
            novo, rel = aplica(txt, trocas)
        except ValueError as e:
            print(nome, "FALHOU, nada gravado:", e); erros += 1; continue
        print(nome, ", ".join("%d:%s" % r for r in rel))
        if "--dry-run" in sys.argv or all(s == "ja_aplicada" for _, s in rel):
            continue
        if not os.path.exists(nome + ".bak_modulo13"):
            open(nome + ".bak_modulo13", "wb").write(raw)
        open(nome, "wb").write((novo.replace("\n", "\r\n") if crlf else novo).encode("utf-8"))
    sys.exit(1 if erros else 0)
