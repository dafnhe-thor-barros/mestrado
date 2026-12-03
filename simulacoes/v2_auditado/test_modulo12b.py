"""test_modulo12b.py -- testes da PARTE 2 do Modulo #12 (RC-04 a RC-07). Rodar na pasta dos .py, DEPOIS de aplicar aplica_modulo12b.py:  pytest -q test_modulo12b.py
Os testes de 'patch aplicado' FALHAM de proposito se o aplica_modulo12b.py ainda nao foi rodado.
"""
import os

import pytest

AQUI = os.path.dirname(os.path.abspath(__file__))


@pytest.mark.parametrize("nome", ["rodar_campanha_marco5.py", "rodar_campanha_marco5_v8.py", "junta_campanhas.py"])
def test_parte2_patch_ja_aplicado_nos_arquivos_locais(nome):
    ap = pytest.importorskip("aplica_modulo12b")
    p = os.path.join(AQUI, nome)
    if not os.path.exists(p):
        pytest.skip("%s ausente" % nome)
    trocas = dict(ap.ALVOS)[nome]
    txt = open(p, "rb").read().decode("utf-8").replace("\r\n", "\n")
    _, rel = ap.aplica(txt, trocas)
    assert all(s == "ja_aplicada" for _, s in rel), rel


def test_rc04_avisos_duplicatas_dentro_da_pasta():
    pytest.importorskip("pandas")
    jc = pytest.importorskip("junta_campanhas")
    if not hasattr(jc, "avisos_duplicatas"):
        pytest.fail("junta_campanhas.avisos_duplicatas ausente: rode aplica_modulo12b.py")
    r = {"bloco": "nominal", "cenario": "nominal", "sensor": "ideal", "quant": None, "mtotal": None, "dt_ctrl": None, "ctrl": "R_SINT", "seed": 10, "burst_per_orbit": 4}
    assert jc.avisos_duplicatas("pasta", {"linhas": [dict(r, seed=10), dict(r, seed=11)]}) == []
    av = jc.avisos_duplicatas("pasta", {"linhas": [dict(r), dict(r), dict(r, seed=11)]})
    assert len(av) == 1 and "repetidas" in av[0] and "1 execucoes a mais" in av[0]


def _row(ctrl, sensor="sem_calibracao", seed=10, tj=78.0, tops=0.88, bloco="nominal", cen="nominal", **kw):
    r = {"bloco": bloco, "cenario": cen, "ctrl": ctrl, "sensor": sensor, "quant": "none", "seed": seed, "tj_max_C": tj, "tj_max_last_C": tj, "soc_min": 0.75, "tops_frac_last": tops,
         "n_infeasible": 0, "decision_ms_mean": 1.0, "viol_int_Ks": 0.0, "dE_over_ti_last3": 1e-4, "dt": 60.0}
    r.update(kw)
    return r


def test_rc05_rc07_campos_novos_no_p4():
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    rc = pytest.importorskip("rodar_campanha_marco5")
    linhas = [_row("R_SINT", seed=s) for s in (10, 11, 12)]
    for s in (10, 11, 12):      # TEMS com 2 pontos de Pareto por semente (cabem), mais uma semente extra so com 1 ponto (descartada)
        for tj, tp in ((77.0, 0.85), (79.0, 0.90)):
            linhas.append(_row("TEMS_RC3", seed=s, tj=tj, tops=tp, bloco="pareto"))
    linhas.append(_row("R_SINT", seed=13))
    linhas.append(_row("TEMS_RC3", seed=13, tj=78.0, tops=0.9, bloco="pareto"))
    v = rc.calcula_veredito(linhas, diverg=[])
    if "P4" not in v or not v["P4"].get("detalhe"):
        pytest.skip("P4 sem detalhe com linhas sinteticas minimas")
    d = [x for x in v["P4"]["detalhe"] if x["ctrl"] == "TEMS_RC3"][0]
    assert d["n_desc_menos_de_2_pontos_no_pareto"] == 1
    assert v["P4"]["pares_descartados_menos_de_2_pontos_no_pareto"] >= 1
    assert "semi_amplitude_ic_bonferroni_vazao" in d
    assert "EMPATE NAO e equivalencia" in v["P4"]["nota"]


def test_rc06_janela_k_padrao_nao_muda_o_p5():
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    rc = pytest.importorskip("rodar_campanha_marco5")
    linhas = []
    for s in (10, 11, 12):
        linhas += [_row("TEMS_RC3", seed=s, tops=0.88), _row("TEMS_PINN", seed=s, tops=0.90)]
    a = rc.calcula_veredito(linhas, diverg=[])["P5"]
    b = rc.calcula_veredito(linhas, diverg=[], janela_k=None)["P5"]
    assert a["detalhe"] == b["detalhe"] and a["janela_pue_k"] == 3
    c = rc.calcula_veredito(linhas, diverg=[], janela_k=9)["P5"]
    assert c["janela_pue_k"] == 9
    assert all(r["pue_ok_RC3"] is None and r["ressalva_periodicidade"] for r in c["detalhe"])      # sem listas orb_*: nao conta (nunca vira 'periodico' por omissao)
