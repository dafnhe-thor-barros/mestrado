"""test_modulo12c.py -- testes da PARTE 3 do Modulo #12 (RC-02, RC-03, RC-04/proveniencia, RC-09). Rodar na pasta dos .py, DEPOIS de aplicar aplica_modulo12c.py:  pytest -q test_modulo12c.py
O teste de 'patch aplicado' FALHA de proposito se o aplica_modulo12c.py ainda nao foi rodado.
"""
import hashlib
import json
import os
from types import SimpleNamespace

import pytest

AQUI = os.path.dirname(os.path.abspath(__file__))


@pytest.mark.parametrize("nome", ["rodar_campanha_marco5.py", "rodar_campanha_marco5_v8.py"])
def test_parte3_patch_ja_aplicado_nos_arquivos_locais(nome):
    ap = pytest.importorskip("aplica_modulo12c")
    p = os.path.join(AQUI, nome)
    if not os.path.exists(p):
        pytest.skip("%s ausente" % nome)
    txt = open(p, "rb").read().decode("utf-8").replace("\r\n", "\n")
    _, rel = ap.aplica(txt, dict(ap.ALVOS)[nome])
    assert all(s == "ja_aplicada" for _, s in rel), rel


@pytest.fixture
def rc():
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    m = pytest.importorskip("rodar_campanha_marco5")
    if not hasattr(m, "registra_proveniencia"):
        pytest.fail("registra_proveniencia ausente: rode aplica_modulo12c.py")
    return m


def test_rc09_sha_lf_normaliza_fim_de_linha(rc, tmp_path):
    a, b = tmp_path / "a.txt", tmp_path / "b.txt"
    a.write_bytes(b"x\r\ny\r\n")
    b.write_bytes(b"x\ny\n")
    assert rc._sha_lf(str(a)) == rc._sha_lf(str(b)) == hashlib.sha256(b"x\ny\n").hexdigest().upper()


def _cfg(chunk=5):
    return {"seeds": [10, 11, 12], "norb": 6, "chunk": chunk, "burst_per_orbit": 12, "sensores": ["calibrado"], "quants": ["trunc"], "mt": [0, 1], "pert": ["r_int_alto"], "rtune": None}


def _args():
    return SimpleNamespace(nova=False, quick=False, norb_sint=6, ckpt="v2c.pt")


def test_rc04_proveniencia_grava_historico_e_avisa_mudanca_de_chunk(rc, tmp_path):
    out = str(tmp_path)
    assert rc.registra_proveniencia(out, _cfg(5), _args(), [500, 501], "HASH") == []
    assert rc.registra_proveniencia(out, _cfg(5), _args(), [500, 501], "HASH") == []      # mesma configuracao: sem aviso
    av = rc.registra_proveniencia(out, _cfg(1), _args(), [500, 501], "HASH")
    assert len(av) == 1 and "chunk" in av[0]
    h = json.load(open(os.path.join(out, "campanha_proveniencia.json"), encoding="utf-8"))
    assert len(h["execucoes"]) == 3 and h["execucoes"][0]["seeds_cal"] == [500, 501] and h["execucoes"][0]["contrato_sha256"] == "HASH"
    assert "marco5_tems.py" in h["execucoes"][0]["sha256_lf"]


def test_rc03_seeds_cal_disjuntas_das_de_teste(rc, tmp_path):
    with pytest.raises(SystemExit):
        rc.main(["--dry-run", "--out", str(tmp_path), "--seeds", "10", "11", "12", "--seeds-cal", "10", "700"])
    with pytest.raises(SystemExit):
        rc.main(["--dry-run", "--out", str(tmp_path), "--seeds", "10", "11", "12", "--seeds-cal", "700", "700"])


def test_rc03_dry_run_aceita_seeds_cal_e_avisa_norb_sint_curto(rc, tmp_path, capsys):
    assert rc.main(["--dry-run", "--out", str(tmp_path), "--seeds", "10", "11", "12", "--seeds-cal", "700", "701", "--norb-sint", "3"]) == 0
    assert "RC-03" in capsys.readouterr().out
    assert rc.main(["--dry-run", "--out", str(tmp_path), "--seeds", "10", "11", "12", "--norb-sint", "6", "--strict"]) == 0
    assert "RC-03" not in capsys.readouterr().out
