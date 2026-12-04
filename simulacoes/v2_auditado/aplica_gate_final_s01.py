"""aplica_gate_final_s01.py -- Gate Final (S-01): valida_sintonia recusa norb < 4 (e opt-in M5_STRICT_SINTONIA_NORB=1)."""
import os
import sys

ALVO_MT = "marco5_tems.py"
OLD_MT = '''    comum = set(int(s) for s in seeds_teste) & set(int(s) for s in t["seeds_cal"])
    if comum:
        raise RuntimeError("sementes de teste coincidem com as de calibracao do R: %s" % sorted(comum))'''

NEW_MT = '''    comum = set(int(s) for s in seeds_teste) & set(int(s) for s in t["seeds_cal"])
    if comum:
        raise RuntimeError("sementes de teste coincidem com as de calibracao do R: %s" % sorted(comum))
    norb_s = t.get("norb") if t.get("norb") is not None else (t.get("proveniencia") or {}).get("norb")
    if norb_s is not None and int(norb_s) < 4:
        raise RuntimeError("S-01: sintonia do R feita com norb=%s (< 4 orbitas): refazer sintonia_reativo.py" % (norb_s,))
    if os.environ.get("M5_STRICT_SINTONIA_NORB") == "1" and (norb_s is None or int(norb_s) < 6):
        raise RuntimeError("S-01 (estrito): sintonia do R exige norb >= 6 (recebido %r)" % (norb_s,))'''

ALVO_T11 = "test_modulo11.py"
TEST_ADD = '''

def test_gate_final_s01_valida_sintonia_norb(monkeypatch):
    mt = pytest.importorskip("marco5_tems")
    cp = pytest.importorskip("contrato_parametros")
    base = {
        "contrato_sha256": cp.contract_hash(cp.PROJETO_1P0),
        "seeds_cal": [500, 501, 502, 503, 504],
        "sensores": {"sem_calibracao": {"viavel": True, "kp": 20.0, "ki": 0.5, "margem": 2.0}},
    }
    monkeypatch.delenv("M5_STRICT_SINTONIA_NORB", raising=False)
    # norb=6 (v2_dev) deve passar
    assert mt.valida_sintonia(dict(base, norb=6), "fake.json", [10, 11], "sem_calibracao")["r_kp"] == 20.0
    # norb=3 (< 4) deve ser recusado
    with pytest.raises(RuntimeError, match="S-01"):
        mt.valida_sintonia(dict(base, norb=3), "fake.json", [10, 11], "sem_calibracao")
    # opt-in estrito: norb=4 recusado, norb=6 aceito
    monkeypatch.setenv("M5_STRICT_SINTONIA_NORB", "1")
    with pytest.raises(RuntimeError, match="S-01"):
        mt.valida_sintonia(dict(base, norb=4), "fake.json", [10, 11], "sem_calibracao")
    assert mt.valida_sintonia(dict(base, norb=6), "fake.json", [10, 11], "sem_calibracao")["r_kp"] == 20.0
'''


def _patch(path, old, new, bak_suffix=".bak_gate_final", dry_run=False):
    raw = open(path, "rb").read()
    crlf = b"\r\n" in raw
    txt = raw.decode("utf-8").replace("\r\n", "\n")
    if new in txt:
        print("%-25s ja_aplicada" % path)
        return
    if old is not None:
        if txt.count(old) != 1:
            raise RuntimeError("%s: anchor aparece %d vezes" % (path, txt.count(old)))
        novo = txt.replace(old, new)
    else:
        novo = txt.rstrip("\n") + "\n" + new
    print("%-25s aplicada" % path)
    if dry_run:
        return
    bak = path + bak_suffix
    if not os.path.exists(bak):
        open(bak, "wb").write(raw)
    open(path, "wb").write((novo.replace("\n", "\r\n") if crlf else novo).encode("utf-8"))


if __name__ == "__main__":
    dry = "--dry-run" in sys.argv
    _patch(ALVO_MT, OLD_MT, NEW_MT, dry_run=dry)
    _patch(ALVO_T11, None, TEST_ADD, dry_run=dry)
