"""gerar_checksums.py -- gera/confere CHECKSUMS.txt (SHA256 de *.py e *.pt da pasta).
Uso:  python gerar_checksums.py            -> reescreve CHECKSUMS.txt (formato 'HASH  nome', ordem alfabetica)
      python gerar_checksums.py --check    -> so confere; imprime divergencias; sai com codigo 1 se houver.
Rodar --gerar SO depois da ultima edicao de cada rodada (Gate Final): qualquer edicao em .py muda o SHA256.
"""
import os
import re
import sys

from contrato_parametros import sha256_file

ARQ = "CHECKSUMS.txt"
_RE_HASH = re.compile(r"\b[0-9A-Fa-f]{64}\b")
_RE_NOME = re.compile(r"[\w\-./\\]+\.(?:py|pt|tex|txt|json)")


def ler_checksums(caminho):
    """Le CHECKSUMS.txt em qualquer formato 'HASH nome' ou 'nome: HASH'. Devolve {nome: HASH_MAIUSCULO}."""
    out = {}
    with open(caminho, encoding="utf-8") as fh:
        for linha in fh:
            mh = _RE_HASH.search(linha)
            if not mh:
                continue
            resto = linha[:mh.start()] + " " + linha[mh.end():]
            mn = _RE_NOME.search(resto)
            if mn:
                out[mn.group(0).replace("\\", "/").split("/")[-1]] = mh.group(0).upper()
    return out


def calcular(pasta):
    out = {}
    for nome in sorted(os.listdir(pasta)):
        caminho = os.path.join(pasta, nome)
        if nome == ARQ or nome.startswith(".") or not nome.endswith((".py", ".pt")) or not os.path.isfile(caminho):
            continue
        out[nome] = sha256_file(caminho)
    return out


def escrever(pasta):
    d = calcular(pasta)
    with open(os.path.join(pasta, ARQ), "w", encoding="utf-8", newline="\n") as fh:
        for nome, h in d.items():
            fh.write("%s  %s\n" % (h, nome))
    return d


def conferir(pasta):
    """Devolve lista de divergencias entre CHECKSUMS.txt e o disco."""
    lido, real = ler_checksums(os.path.join(pasta, ARQ)), calcular(pasta)
    div = []
    for nome in sorted(set(lido) | set(real)):
        if nome not in real:
            div.append("%s: listado em %s mas ausente em disco" % (nome, ARQ))
        elif nome not in lido:
            div.append("%s: em disco mas nao listado em %s" % (nome, ARQ))
        elif lido[nome] != real[nome]:
            div.append("%s: %s=%s != disco=%s" % (nome, ARQ, lido[nome], real[nome]))
    return div


if __name__ == "__main__":
    pasta = os.path.dirname(os.path.abspath(__file__))
    if "--check" in sys.argv:
        d = conferir(pasta)
        print("\n".join(d) if d else "CHECKSUMS.txt consistente com o disco")
        sys.exit(1 if d else 0)
    d = escrever(pasta)
    print("%d arquivos gravados em %s" % (len(d), ARQ))
