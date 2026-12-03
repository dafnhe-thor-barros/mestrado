"""test_modulo12.py -- testes do Modulo #12 (Etapa 2, parte 1): CV-01 (tolerancia de fronteira) e RC-01 (P2 conta divergencia de TEMS).
Rodar na pasta dos .py, DEPOIS de aplicar aplica_modulo12.py:  pytest -q test_modulo12.py
Sem pandas/scipy os testes do P2 sao pulados. Os testes de 'patch aplicado' FALHAM de proposito se o aplica_modulo12.py ainda nao foi rodado.
"""
import os

import numpy as np
import pytest

AQUI = os.path.dirname(os.path.abspath(__file__))


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# CV-01
# ----------------------------------------------------------------------------------------------------------------------------------------------------
def test_cv01_tb_igual_ao_do_marco5_tems():
    tc = pytest.importorskip("teste_convergencia_orbitas")
    assert getattr(tc, "TB", None) == 1e-6, "teste_convergencia_orbitas.TB ausente ou diferente de 1e-6: rode aplica_modulo12.py"
    m = pytest.importorskip("marco5_tems")
    assert tc.TB == m._TB


def test_cv01_amostra_de_fronteira_fica_na_propria_orbita():
    tc = pytest.importorskip("teste_convergencia_orbitas")
    T, n = 100.0, 3
    t = np.arange(1.0, n * T + 1.0)
    t[99::100] += 3e-7      # como o arredondamento a 1e-6 da simulacao: a ultima amostra de cada orbita cai um pouco depois de k*T
    ser = {"t": t.tolist(), "h": [1.0] * len(t), "tj": [350.0] * len(t), "soc": (1.0 - t / 1000.0).tolist(), "f": [705.0] * len(t), "p_ti": [3600.0] * len(t)}
    rows = tc.por_orbita(ser, T, 1000.0, 1410.0, 1.0, n)
    assert len(rows) == 3
    assert [r["ti_Wh"] for r in rows] == pytest.approx([100.0] * 3)      # 100 amostras de 1 s a 3600 W em cada orbita
    assert rows[0]["soc_end"] == pytest.approx(1.0 - (100.0 + 3e-7) / 1000.0)


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# aplica_modulo12 (idempotencia e recusa)
# ----------------------------------------------------------------------------------------------------------------------------------------------------
def test_aplica_troca_exata_idempotente_e_recusa():
    ap = pytest.importorskip("aplica_modulo12")
    novo, rel = ap.aplica("a\nB\nc", [("B", "X")])
    assert novo == "a\nX\nc" and rel == [(1, "aplicada")]
    novo2, rel2 = ap.aplica(novo, [("B", "X")])
    assert novo2 == novo and rel2 == [(1, "ja_aplicada")]
    with pytest.raises(ValueError):
        ap.aplica("a\nb\nb", [("b", "x")])      # aparece 2 vezes
    with pytest.raises(ValueError):
        ap.aplica("a", [("zzz", "x")])           # nao aparece


@pytest.mark.parametrize("nome,attr", [("teste_convergencia_orbitas.py", "CV01"), ("rodar_campanha_marco5.py", "RC01")])
def test_patch_ja_aplicado_nos_arquivos_locais(nome, attr):
    ap = pytest.importorskip("aplica_modulo12")
    p = os.path.join(AQUI, nome)
    if not os.path.exists(p):
        pytest.skip("%s ausente" % nome)
    txt = open(p, "rb").read().decode("utf-8").replace("\r\n", "\n")
    _, rel = ap.aplica(txt, getattr(ap, attr))
    assert all(s == "ja_aplicada" for _, s in rel), rel


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# RC-01: P2
# ----------------------------------------------------------------------------------------------------------------------------------------------------
@pytest.fixture
def rc():
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    return pytest.importorskip("rodar_campanha_marco5")


def _row(bloco, cen, ct, tj, seed=10):
    return {"bloco": bloco, "cenario": cen, "ctrl": ct, "sensor": "sem_calibracao", "quant": "none", "seed": seed, "tj_max_C": tj, "tj_max_last_C": tj, "soc_min": 0.75,
            "tops_frac_last": 0.88, "n_infeasible": 0, "decision_ms_mean": 1.0, "viol_int_Ks": 0.0}


def _div(bloco, ctrl, cen="r_int_alto", seeds=(10,)):
    return {"bloco": bloco, "parte": "x.json", "cenarios": [cen], "ctrls": [ctrl], "seeds": list(seeds)}


def _base():
    return [_row("nominal", "nominal", c, 79.0) for c in ("TEMS_RC3", "TEMS_PINN", "R_SINT")]


def _pert(sem=()):
    """S1 viola (82 C) em r_int_alto; TEMS e R_SINT ficam em 78 C em duas sementes. 'sem' = controladores sem dados."""
    return [_row("pert", "r_int_alto", "S1", 82.0)] + [_row("pert", "r_int_alto", c, 78.0, s) for c in ("TEMS_RC3", "TEMS_PINN", "R_SINT") if c not in sem for s in (10, 11)]


def _linha(r, ct):
    return next(x for x in r["P2"]["detalhe"] if x["ctrl"] == ct)


def test_p2_sem_divergencia_nao_muda(rc):
    r = rc.calcula_veredito(_base() + _pert(), diverg=[])
    assert r["P2"]["status"] == "ATENDIDO" and r["P2"]["leitura_sem_divergencia"]["status"] == "ATENDIDO"
    assert r["P2"]["cenarios_em_que_S1_viola"] == ["r_int_alto"]
    assert all(x["n_diverg"] == 0 for x in r["P2"]["detalhe"])
    assert r["divergencias_TEMS_fora_de_P1_P2"] == []


def test_p2_divergencia_de_tems_conta_no_status_principal(rc):
    r = rc.calcula_veredito(_base() + _pert(), diverg=[_div("pert", "TEMS_PINN")])
    assert r["P2"]["status"] == "NAO_ATENDIDO"
    assert r["P2"]["leitura_sem_divergencia"]["status"] == "ATENDIDO"      # a segunda leitura NAO conta divergencia
    assert _linha(r, "TEMS_PINN")["n_diverg"] == 1 and _linha(r, "TEMS_RC3")["n_diverg"] == 0
    assert r["P2"]["TEMS_divergiu_por_cenario_ctrl"] == {"r_int_alto|TEMS_PINN": [10]}


def test_p2_divergencia_de_tems_sem_dados_da_parte_e_nao_atendido(rc):
    # a parte que divergiu nao gerou linhas: antes era INSUFICIENTE (vies de sobrevivencia); agora e NAO_ATENDIDO no principal
    r = rc.calcula_veredito(_base() + _pert(sem=("TEMS_PINN",)), diverg=[_div("pert", "TEMS_PINN")])
    assert r["P2"]["status"] == "NAO_ATENDIDO"
    assert r["P2"]["leitura_sem_divergencia"]["status"] == "INSUFICIENTE"


def test_p2_sem_dados_e_sem_divergencia_continua_insuficiente(rc):
    r = rc.calcula_veredito(_base() + _pert(sem=("TEMS_PINN",)), diverg=[])
    assert r["P2"]["status"] == "INSUFICIENTE"


def test_p2_divergencia_de_r_sint_so_e_reportada(rc):
    r = rc.calcula_veredito(_base() + _pert(), diverg=[_div("pert", "R_SINT")])
    assert r["P2"]["status"] == "ATENDIDO"
    assert _linha(r, "R_SINT")["n_diverg"] == 1


def test_p2_divergencia_fora_do_bloco_pert_fica_registrada_a_parte(rc):
    r = rc.calcula_veredito(_base() + _pert(), diverg=[_div("ood", "TEMS_PINN"), _div("pareto", "R_SINT"), _div("nominal", "S1")])
    assert r["P2"]["status"] == "ATENDIDO"
    fora = r["divergencias_TEMS_fora_de_P1_P2"]
    assert sorted(d["bloco"] for d in fora) == ["ood", "pareto"]      # S1 em 'nominal' nao entra: so TEMS/R_SINT


def test_p2_sem_cenario_em_que_s1_viola_nao_se_aplica(rc):
    pert = [_row("pert", "r_int_alto", "S1", 78.0)] + [_row("pert", "r_int_alto", c, 78.0, s) for c in ("TEMS_RC3", "TEMS_PINN", "R_SINT") for s in (10, 11)]
    r = rc.calcula_veredito(_base() + pert, diverg=[_div("pert", "TEMS_PINN")])
    assert r["P2"]["status"] == "NAO_APLICAVEL"      # sem cenario em que o S1 viola, o P2 nao tem o que comparar (divergencia de TEMS continua registrada em n_diverg)
