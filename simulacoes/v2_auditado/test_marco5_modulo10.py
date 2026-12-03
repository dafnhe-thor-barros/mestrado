"""test_marco5_modulo10.py -- testes pytest das mudancas do Modulo #10 em marco5_tems.py (02/12/2026). Arquivo NOVO (nao edita test_marco5.py).
Rodar:  pytest -q test_marco5_modulo10.py        (regressao completa de 4 orbitas: M10_FULL=1 pytest -q test_marco5_modulo10.py)
STATUS DE EXECUCAO: NENHUM destes testes foi executado pelo assistente. O sandbox recusa `import argparse` (sem linha de comando) e nao tem modelo_termico nem
contrato_parametros, entao marco5_tems.py nao pode ser importado nem executado la; a sintaxe do arquivo tambem nao foi validada por execucao.
Os valores de regressao (tj_max_last_C, pred_err_min_last_K, tops_frac_last, n_infeasible) vem do relatorio que o USUARIO enviou em 02/12/2026
(--scenarios nominal --sensor ideal --norb 4), nao de execucao do assistente.
Testes que precisam de torch/checkpoint (fb_margem='rc3' com a PINN, load(verificar=True)) NAO existem aqui: ficaram sem cobertura.
"""
import math
import os
import types

import numpy as np
import pytest

tm = pytest.importorskip("marco5_tems")
mt = pytest.importorskip("modelo_termico")

V2C_RNG = {"f": (300.0, 1410.0), "q_abs": (90.0, 145.0), "q_rest": (800.0, 7500.0), "tr0": (265.0, 330.0), "dtip": (0.0, 15.0)}
AMP_RNG = dict(V2C_RNG, q_abs=(80.0, 180.0))
DJR = (5.0, 40.0)
Q_PROJETO = (1353.752, 156.2, 5552.0, 351.0, 321.0, 6.0)          # pico de sol do ambiente de projeto do Modulo #2 (q_abs = 156,2 W/m2)
R04 = (1372.827, 130.697, 3826.510, 318.058, 315.973, 2.287)       # caso R04 do eval do Modulo #8 (dado do usuario)


def _pred(dominio="v2c", com_dominios=True):
    p = object.__new__(tm.PINNPred)                                  # sem __init__: nao exige torch nem checkpoint
    mp = types.SimpleNamespace(RNG_=V2C_RNG, DJR=DJR)
    if com_dominios:
        mp.DOMINIOS = {"v2c": {"RNG_": V2C_RNG, "DJR": DJR}, "ampliado": {"RNG_": AMP_RNG, "DJR": DJR}}
    p.mp, p.model = mp, types.SimpleNamespace(dominio=dominio)
    return p


def _dist_antiga(case):
    """Formula do domain_distance ANTES do Modulo #10 (RNG_ e DJR fixos)."""
    f, qa, qr, tj0, tr0, dtip = case
    ex = [max(0.0, lo - v, v - hi) / (hi - lo) for v, (lo, hi) in ((f, V2C_RNG["f"]), (qa, V2C_RNG["q_abs"]), (qr, V2C_RNG["q_rest"]),
                                                                    (tr0, V2C_RNG["tr0"]), (dtip, V2C_RNG["dtip"]), (tj0 - tr0, DJR))]
    return float(math.sqrt(sum(e * e for e in ex)))


# ---------------------------------------------------------------- M-02
@pytest.mark.parametrize("case", [Q_PROJETO, R04, (1000.0, 120.0, 4000.0, 330.0, 310.0, 8.0), (1353.752, 174.5, 5552.0, 351.0, 321.0, 6.0)])
def test_m02_v2c_identico_a_formula_anterior(case):
    assert _pred("v2c").domain_distance(case) == _dist_antiga(case)
    assert _pred("v2c", com_dominios=False).domain_distance(case) == _dist_antiga(case)     # modelo_pinn antigo (sem DOMINIOS): cai em RNG_ e DJR


def test_m02_valores_de_referencia():
    assert abs(_pred("v2c").domain_distance(Q_PROJETO) - 11.2 / 55.0) < 1e-12
    assert abs(_pred("v2c").domain_distance(R04) - (5.0 - (318.058 - 315.973)) / 35.0) < 1e-12       # 0,0833
    assert _pred("ampliado").domain_distance(Q_PROJETO) == 0.0 and _pred("ampliado").domain_distance((1353.752, 174.5, 5552.0, 351.0, 321.0, 6.0)) == 0.0


def test_m02_checkpoint_sem_atributo_dominio_usa_v2c():
    p = _pred("v2c")
    p.model = types.SimpleNamespace()
    assert p.domain_distance(Q_PROJETO) == _dist_antiga(Q_PROJETO)


# ---------------------------------------------------------------- M-01
def _rc3(method="euler", dt_cap=None):
    return tm.RC3(tm.plant_par(tm.PROJETO_1P0), tm.A_PL_PROJETO, method, dt_cap)


def test_m01_validacao_de_metodo_e_passo():
    for bad in (dict(method="rk4"), dict(dt_cap=0.0), dict(dt_cap=-1.0), dict(dt_cap=True), dict(dt_cap=float("nan")), dict(dt_cap=float("inf"))):
        with pytest.raises(ValueError):
            _rc3(**bad)
    assert _rc3("euler").name == "RC3_euler" and _rc3("radau").name == "RC3_radau"


STATE = np.array([330.0, 310.0, 310.0 - (2.0 / 3.0) * 8.0])


def test_m01_dt_cap_maior_que_dt_max_nao_muda_nada():
    a = _rc3("euler").window(STATE, 1000.0, 120.0, 4000.0, 300.0, 15.0)
    b = _rc3("euler", dt_cap=100.0).window(STATE, 1000.0, 120.0, 4000.0, 300.0, 15.0)
    assert len(a["tj"]) == 21 and np.array_equal(a["tj"], b["tj"]) and np.array_equal(a["end"], b["end"])


def test_m01_passo_menor_aproxima_o_radau():
    ref = _rc3("radau").window(STATE, 1000.0, 120.0, 4000.0, 300.0, 15.0)["tj"]
    e15 = _rc3("euler").window(STATE, 1000.0, 120.0, 4000.0, 300.0, 15.0)["tj"]
    w3 = _rc3("euler", dt_cap=3.0).window(STATE, 1000.0, 120.0, 4000.0, 300.0, 15.0)["tj"]
    assert len(w3) == 101 and np.abs(w3[::5] - ref).max() < np.abs(e15 - ref).max()


# ---------------------------------------------------------------- M-03
def _controller(fb="pinn"):
    c = tm.PROJETO_1P0
    s, ecap = tm.battery_for(c)
    cfg = {"ctrl": "TEMS", "pred": _rc3(), "m_sensor": 0.0}
    if fb is not None:
        cfg["fb_margem"] = fb
    return tm.Controller(cfg, c, tm._merge(tm.plant_par(c)), tm.A_PL_PROJETO, ecap)


def test_m03_padrao_e_validacao():
    assert _controller(None).fb_margem == "pinn" and _controller("rc3").fb_margem == "rc3"
    with pytest.raises(ValueError):
        _controller("xyz")
    assert _controller().ood_d == [] and _controller().m_tot_hist == []


# ---------------------------------------------------------------- consistencia
def test_consistencia_com_os_modulos_reais():
    assert tm.verifica_consistencia_tems(tm.PROJETO_1P0, mt) == []
    div = tm.verifica_consistencia_tems(tm.LEGADO_2B_0P90, mt)
    assert any("kappa_dab" in x for x in div)                          # o legado (eta_pol = 0,90) diverge do PAR, que e eta_pol = 1


def test_consistencia_com_stubs():
    mp = types.SimpleNamespace(A_PL=tm.A_PL_PROJETO, W_S=300.0, DOMINIOS={"v2c": {}})
    cp = types.SimpleNamespace(M_PRED_K=tm.M_PRED_K, M_PRED_K_RC3=tm.M_PRED_K_RC3, M_OOD_MAX_K=tm.M_OOD_MAX_K, DTIP_PRIOR=tm.DTIP_PRIOR, A_PL_PROJETO=tm.A_PL_PROJETO,
                               OOD_CORTES=tm.OOD_CORTES)
    assert tm.verifica_consistencia_tems(tm.PROJETO_1P0, mt, mp, cp) == []
    assert any("A_PL_PROJETO" in x for x in tm.verifica_consistencia_tems(None, None, types.SimpleNamespace(A_PL=51.0, W_S=300.0, DOMINIOS={"v2c": {}})))
    assert any("DOMINIOS" in x for x in tm.verifica_consistencia_tems(None, None, types.SimpleNamespace(A_PL=tm.A_PL_PROJETO, W_S=300.0)))
    assert any("M_PRED_K" in x for x in tm.verifica_consistencia_tems(None, None, None, types.SimpleNamespace(**dict(vars(cp), M_PRED_K=1.0))))
    assert any("OOD_CORTES" in x for x in tm.verifica_consistencia_tems(None, None, None, types.SimpleNamespace(**dict(vars(cp), OOD_CORTES=(0.1, 0.35)))))
    assert any("ausente" in x for x in tm.verifica_consistencia_tems(None, None, None, types.SimpleNamespace()))
    assert any("sem as chaves" in x for x in tm.verifica_consistencia_tems({"n_mod": 100}))


def test_consistencia_com_pinn_e_contrato_reais_se_existirem():
    mp = pytest.importorskip("modelo_pinn")
    cp = pytest.importorskip("contrato_parametros")
    assert tm.verifica_consistencia_tems(tm.PROJETO_1P0, mt, mp, cp) == []


# ---------------------------------------------------------------- malha fechada (1 orbita; leva dezenas de segundos)
def test_chaves_novas_do_json_sem_preditor_e_com_rc3():
    s0 = tm.run_scenario("nominal", "S0", 0, n_orb=1, sensor="ideal")
    assert s0["ood_dist_max"] is None and s0["m_total_K_max"] is None and s0["n_dec_ood_gt_015"] is None
    r = tm.run_scenario("nominal", "TEMS_RC3", 0, n_orb=1, sensor="ideal")
    assert r["ood_dist_max"] == 0.0 and r["n_dec_ood_gt_015"] == 0 and r["n_dec_ood_gt_035"] == 0         # RC3 nao tem caixa de treino: distancia 0
    assert abs(r["m_total_K_max"] - tm.M_PRED_K_RC3) < 1e-12 and abs(r["m_total_K_media"] - tm.M_PRED_K_RC3) < 1e-12   # sensor ideal: m_total = m_pred
    assert r["n_dec"] > 0 and "tj_max_last_C" in r and "pred_err_min_last_K" in r


def test_opcoes_explicitas_iguais_ao_padrao():
    a = tm.run_scenario("nominal", "TEMS_RC3", 0, n_orb=1, sensor="ideal")
    b = tm.run_scenario("nominal", "TEMS_RC3", 0, n_orb=1, sensor="ideal", rc3_metodo="euler", rc3_dt=15.0, fb_margem="pinn", verificar_pinn=False)
    for k in ("tj_max_C", "tj_max_last_C", "tops_frac_last", "pred_err_min_last_K", "n_infeasible", "m_total_K_max"):
        assert a[k] == b[k], k


def test_regressao_do_relatorio_do_usuario_4_orbitas():
    """Valores do relatorio do usuario (--scenarios nominal --sensor ideal --norb 4, sementes 0/1/2 identicas). Lento: M10_FULL=1."""
    if os.environ.get("M10_FULL") != "1":
        pytest.skip("defina M10_FULL=1 (4 orbitas; Radau leva alguns minutos)")
    e = tm.run_scenario("nominal", "TEMS_RC3", 0, n_orb=4, sensor="ideal")
    assert abs(e["tj_max_last_C"] - 79.46355) < 1e-3 and abs(e["pred_err_min_last_K"] + 0.4716125) < 2e-3
    assert e["n_infeasible"] == 0 and abs(e["tops_frac_last"] - 0.884767) < 1e-4
    r = tm.run_scenario("nominal", "TEMS_RC3", 0, n_orb=4, sensor="ideal", rc3_metodo="radau")      # --rc3-metodo radau == TEMS_RC3R
    assert abs(r["pred_err_min_last_K"] + 0.1314689) < 2e-3 and abs(r["tj_max_last_C"] - 79.46355) < 1e-3 and abs(r["tops_frac_last"] - 0.884767) < 1e-4
