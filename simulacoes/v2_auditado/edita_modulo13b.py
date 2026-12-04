import os, sys
p = "gerar_diagrama_controle_tems.py"
a = r'Preditor / Fallback RC3\n3 nós (49,35 ms)'
b = r'Preditor / Fallback RC3\n3 nós'
raw = open(p, "rb").read()
crlf = b"\r\n" in raw
t = raw.decode("utf-8").replace("\r\n", "\n")
n = t.count(a)
if n == 0 and t.count("49,35 ms") == 1:
    print("ja_aplicada"); sys.exit(0)
if n != 1:
    print("FALHOU: texto antigo aparece %d vez(es)" % n); sys.exit(1)
if "--dry-run" in sys.argv:
    print("dry-run ok: 1 ocorrencia"); sys.exit(0)
if not os.path.exists(p + ".bak_modulo13b"):
    open(p + ".bak_modulo13b", "wb").write(raw)
t = t.replace(a, b)
open(p, "wb").write((t.replace("\n", "\r\n") if crlf else t).encode("utf-8"))
print("aplicada")
