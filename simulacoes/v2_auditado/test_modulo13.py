import json, os
import pytest
AQUI = os.path.dirname(os.path.abspath(__file__))
def _txt(nome):
    p = os.path.join(AQUI, nome)
    if not os.path.exists(p):
        pytest.skip(nome + " ausente")
    return open(p, "rb").read().decode("utf-8").replace("\r\n", "\n")
def test_diagrama_rotulos_corrigidos():
    t = _txt("gerar_diagrama_controle_tems.py")
    assert "2 MLP 4x64" in t and "Decisão (média)" in t
    assert "MLP 4x64 (8,70 ms)" not in t and "3 nós (49,35 ms)" not in t
    assert t.count("8,70 ms") == 1 and t.count("49,35 ms") == 1
def test_comentario_da_latencia_aponta_para_a_campanha_reportada():
    t = _txt("gerar_figuras_marco5.py")
    assert "(m5_n20_4860_s10_29)" not in t and "m5_n20_4860_v2_dev" in t
def _acha(o, chave):
    if isinstance(o, dict):
        for k, v in o.items():
            if k == chave and isinstance(v, (int, float)):
                yield float(v)
            yield from _acha(v, chave)
    elif isinstance(o, list):
        for v in o:
            yield from _acha(v, chave)
def test_latencias_do_diagrama_batem_com_o_json():
    p = os.path.join(AQUI, "m5_n20_4860_v2_dev", "latencia_isolada.json")
    if not os.path.exists(p):
        pytest.skip("latencia_isolada.json ausente")
    vals = list(_acha(json.load(open(p, encoding="utf-8")), "decision_ms_mean"))
    if not vals:
        pytest.skip("chave decision_ms_mean ausente")
    fmt = {("%.2f" % v).replace(".", ",") for v in vals}
    assert "8,70" in fmt and "49,35" in fmt, fmt
def test_pinn_tem_duas_redes_4x64_e_26178_parametros():
    torch = pytest.importorskip("torch")
    mp = pytest.importorskip("modelo_pinn")
    ck = os.path.join(AQUI, "v2c.pt")
    if not os.path.exists(ck):
        pytest.skip("v2c.pt ausente")
    m = mp.load(ck)
    lin = lambda s: [l.out_features for l in s if isinstance(l, torch.nn.Linear)]
    assert lin(m.fin) == [64, 64, 64, 64, 1] and lin(m.mod) == [64, 64, 64, 64, 1]
    n = lambda s: sum(p.numel() for p in s.parameters())
    assert (n(m.fin), n(m.mod), n(m.fin) + n(m.mod)) == (13121, 13057, 26178)
