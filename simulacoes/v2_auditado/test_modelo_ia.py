"""test_modelo_ia.py -- testes pytest do modelo_ia (Marco 2d), revisao do Modulo #4 (01/12/2026).
Rodar:  pytest -q test_modelo_ia.py
Verificacao = o codigo implementa as equacoes e reproduz os numeros medidos; NAO e validacao experimental da A100.
[REGRESSAO] fixa valores medidos em 01/12/2026 (sandbox) com os parametros [HIPOTESE DECLARADA] atuais; quebram se algum parametro mudar.
"""
import math
import numpy as np
import pytest
import modelo_ia as mi

try:
    import contrato_parametros as cp
except Exception:                      # pragma: no cover
    cp = None
try:
    import modelo_termico as mt
except Exception:                      # pragma: no cover
    mt = None


# ---------- selftests embutidos ----------
def test_selftests_embutidos_passam():
    res = mi.run_selftests()
    falhas = {k: v for k, v in res.items() if not (v.startswith("PASS") or v.startswith("SKIPPED"))}
    assert not falhas, falhas
    assert len(res) == 15


# ---------- regressao numerica ----------
def test_calibracao_400_w():
    c = mi.p_components(1410.0, 80.0, 1.0)
    assert abs(c["p_mod"] - 400.0) < 1e-9 and abs(c["p_leak"] - 80.0) < 1e-9 and abs(c["p_fix"] - 80.0) < 1e-9 and abs(c["p_dyn"] - 240.0) < 1e-9


@pytest.mark.parametrize("tj,f,p", [(60.0, 300.0, 142.4736), (80.0, 300.0, 156.6203), (80.0, 900.0, 256.3407), (80.0, 1100.0, 307.0074), (60.0, 1410.0, 373.6256)])
def test_regressao_potencia_do_modulo(tj, f, p):
    assert abs(mi.p_mod(f, tj) - p) < 1e-3


def test_regressao_alocacao_18kw_tj80():
    r = mi.best_allocation(18000.0, 80.0)
    assert r["n_act"] == 56 and abs(r["f_MHz"] - 1152.287) < 0.01 and abs(r["tops"] - 28557.11) < 0.1
    assert abs(r["p_used_W"] - 18000.0) < 1e-6


def test_regressao_alocacao_sol_e_pico():
    s = mi.best_allocation(33904.08, 80.0)
    assert s["n_act"] == 100 and abs(s["f_MHz"] - 1213.81) < 0.01 and abs(s["tops"] - 53717.5) < 0.1
    p = mi.best_allocation(40000.0, 80.0)
    assert p["n_act"] == 100 and p["flag"] == "teto" and abs(p["tops"] - 62400.0) < 1e-9


def test_alocacao_f_comum_18kw():
    r = mi.allocation_common_f(18000.0, 80.0)
    assert r["feasible"] and r["n_act"] == 100 and abs(r["f_MHz"] - 508.066) < 0.01 and abs(r["tops"] - 22484.6) < 0.1
    assert r["tops"] < mi.best_allocation(18000.0, 80.0)["tops"]          # f comum rende menos que escolher n_act (medido: -21%)
    assert not mi.allocation_common_f(10000.0, 80.0)["feasible"]


def test_piso_do_modulo_e_100_modulos_no_eclipse():
    assert abs(mi.p_mod(300.0, 80.0) - 156.6203) < 1e-3
    assert mi.allocation_common_f(15662.0, 80.0)["feasible"] is False and mi.allocation_common_f(15663.0, 80.0)["feasible"] is True


# ---------- I-01 eta_pol ----------
def test_i01_eta_pol_padrao_e_1():
    assert mi.DEFAULTS["eta_pol"] == 1.0
    c = mi.heat_chain(30000.0)
    assert abs(c["p_bus"] - 31071.98) < 0.01
    assert abs(mi.heat_chain(30000.0, {"eta_pol": 0.90})["p_bus"] - 34524.43) < 0.01
    assert abs(c["q_pol"]) < 1e-12                                          # eta_pol = 1 => sem perda no POL


def test_calor_q_aux_somado_e_903_2():
    assert abs(mi.DEFAULTS["q_aux_other"] + mi.DEFAULTS["q_oisl"] - 903.2) < 1e-12


# ---------- I-02 consistencia ----------
@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_i02_consistencia_com_contrato():
    assert mi.verifica_consistencia_ia(cp.PROJETO_1P0) == []
    div = mi.verifica_consistencia_ia(cp.LEGADO_2B_0P90)
    assert any(x.startswith("eta_pol") for x in div)                        # o legado diverge so em eta_pol


@pytest.mark.skipif(mt is None, reason="modelo_termico nao importavel")
def test_i02_consistencia_com_modelo_termico():
    div = [x for x in mi.verifica_consistencia_ia(None, mt) if "sem equivalente" not in x]
    assert div == [], div


@pytest.mark.skipif(mt is None, reason="modelo_termico nao importavel")
def test_i02_grade_potencia_igual_a_ia_p():
    r = mi.compara_grade_com_modelo_termico(mt)
    assert r["max_dif_W"] is None or r["max_dif_W"] < 1e-9, r                # None = INCONCLUSIVO (assinatura de ia_p nao lida): inspecionar a nota


def test_i02_divergencia_detectada():
    assert mi.verifica_consistencia_ia({"eta_dab": 0.95, "eta_pol": 1.0, "tops_mod": 624.0, "f_min": 300.0, "f_max": 1410.0, "q_oisl": 343.2,
                                        "q_aux": 903.2, "n_mod": 100}) != []


# ---------- I-03 opt-ins ----------
def test_lei_linear_v2_calibra_em_400_w_e_difere_fora_do_ponto():
    h = {"lei_fuga": "linear_v2"}
    assert abs(mi.p_mod(1410.0, 80.0, 1.0, h) - 400.0) < 1e-9
    assert abs(mi.p_mod(300.0, 60.0, 1.0, h) - 155.59) < 0.01              # +9,2% vs exponencial (142,47)
    assert abs(mi.p_mod(1410.0, 100.0, 1.0, h) - 416.56) < 0.01             # -5,2% vs exponencial (439,35)
    assert abs(mi.BETA_LIN_NY - 0.0051 / 0.4929) < 1e-12


def test_perfis_empiricos_17_e_monotonos():
    assert len(mi.PERFIS_EMPIRICOS) == 17
    assert all(mi.perfil_monotono(n) for n in mi.PERFIS_EMPIRICOS)
    assert max(mi.p_empirico(1410.0, n) for n in mi.PERFIS_EMPIRICOS) < 400.0     # nenhum perfil chega ao TDP


@pytest.mark.parametrize("nome,p300,p900,p1410", [("zenodo_A100_AMBER1", 61.0638, 66.5792, 94.9084), ("zenodo_A100_AMBER5", 96.4604, 164.8022, 391.8610),
                                                  ("zenodo_A100_GROMACS3", 80.7785, 126.9212, 266.2617)])
def test_regressao_perfis_empiricos(nome, p300, p900, p1410):
    assert abs(mi.p_empirico(300.0, nome) - p300) < 1e-3
    assert abs(mi.p_empirico(900.0, nome) - p900) < 1e-3
    assert abs(mi.p_empirico(1410.0, nome) - p1410) < 1e-3


def test_perfil_empirico_ignora_tj_e_recusa_util():
    n = "zenodo_A100_AMBER5"
    assert mi.p_mod(900.0, 20.0, 1.0, None, n) == mi.p_mod(900.0, 150.0, 1.0, None, n)
    with pytest.raises(ValueError):
        mi.p_mod(900.0, 80.0, 0.5, None, n)
    with pytest.raises(ValueError):
        mi.p_mod(900.0, 80.0, 1.0, None, "inexistente")


def test_perfil_empirico_alocacao_18kw_amber5():
    r = mi.best_allocation(18000.0, 80.0, 1.0, 100, None, "zenodo_A100_AMBER5")
    assert r["n_act"] == 99 and abs(r["f_MHz"] - 1049.39) < 0.05 and abs(r["tops"] - 45976.7) < 1.0


def test_perfil_leve_liga_todos_no_teto():
    r = mi.best_allocation(18000.0, 80.0, 1.0, 100, None, "zenodo_A100_AMBER1")
    assert r["n_act"] == 100 and r["flag"] == "teto" and abs(r["tops"] - 62400.0) < 1e-9


# ---------- I-04 ponto fixo termico ----------
@pytest.mark.parametrize("f,tc,rm", [(1410.0, 40.0, 0.17114), (1410.0, 70.0, 0.12566), (300.0, 40.0, 0.39157), (300.0, 70.0, 0.27814)])
def test_regressao_rth_max_existencia(f, tc, rm):
    assert abs(mi.rth_max_fixed_point(f, tc) - rm) < 2e-5


def test_existencia_separa_convergencia_de_fuga_termica():
    rm = mi.rth_max_fixed_point(1410.0, 40.0)
    assert mi.thermal_fixed_point(1410.0, 40.0, 0.9 * rm)["converged"]
    assert mi.thermal_fixed_point(1410.0, 40.0, 1.1 * rm)["runaway"]
    assert rm < mi.rth_critical(1410.0, 80.0) < 0.7                         # rth_critical (local, 0,625) e MAIOR que o limite de existencia (0,171)


def test_t_cold_max_e_exemplos_a_1410():
    assert abs(mi.t_cold_max(1410.0, 0.08) - 107.186) < 0.01
    assert abs(mi.thermal_fixed_point(1410.0, 50.0, 0.08)["tj"] - 82.301) < 0.01     # acima do limite de 80 C
    assert abs(mi.thermal_fixed_point(1410.0, 70.0, 0.08)["tj"] - 106.466) < 0.01
    assert abs(mi.t_cold_max(1410.0, 0.0) - 300.0) < 1e-9


def test_rth_critico_local():
    assert abs(mi.rth_critical(1410.0, 80.0) - 0.625) < 1e-12


# ---------- sensibilidades (I-03): o que decide a alocacao ----------
@pytest.mark.parametrize("h,n,tops", [({"fix": 0.10}, 79, 30334.6), ({"fix": 0.30}, 45, 28080.0), ({"leak": 0.10}, 63, 29070.1), ({"v_min": 0.60}, 70, 29991.9),
                                      ({"fv": 0.70}, 77, 33618.4), ({"fv": 0.70, "fix": 0.10, "leak": 0.10}, 86, 37557.7), ({"p_off": 50.0}, 66, 25110.8)])
def test_sensibilidade_da_contagem_de_modulos(h, n, tops):
    r = mi.best_allocation(18000.0, 80.0, 1.0, 100, h)
    assert r["n_act"] == n and abs(r["tops"] - tops) < 0.2, r


def test_beta_nao_altera_nada_em_80c():
    assert mi.best_allocation(18000.0, 80.0, 1.0, 100, {"beta": 0.01}) == mi.best_allocation(18000.0, 80.0)


# ---------- dominio ----------
def test_dominio_e_bool():
    for bad in (lambda: mi.p_mod(100.0, 80.0), lambda: mi.p_mod(900.0, 80.0, 1.5), lambda: mi.p_mod(900.0, 400.0), lambda: mi.p_mod(900.0, 80.0, 1.0, {"x": 1}),
                lambda: mi.p_mod(900.0, 80.0, 1.0, {"tdp": True}), lambda: mi.heat_chain(True), lambda: mi.p_mod(900.0, 80.0, 1.0, {"lei_fuga": "x"}),
                lambda: mi.allocation_common_f(-1.0, 80.0)):
        with pytest.raises(ValueError):
            bad()


def test_reprodutibilidade():
    assert mi.best_allocation(18000.0, 80.0) == mi.best_allocation(18000.0, 80.0)
    assert mi.allocation_common_f(18000.0, 80.0) == mi.allocation_common_f(18000.0, 80.0)
