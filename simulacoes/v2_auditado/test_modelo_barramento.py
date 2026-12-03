"""test_modelo_barramento.py -- testes pytest do modelo_barramento (Marco 2b), revisao do Modulo #5 (01/12/2026).
Rodar:  pytest -q test_modelo_barramento.py
Verificacao = o codigo implementa o balanco e reproduz os valores do contrato/LaTeX; NAO e validacao experimental dos conversores.
[REGRESSAO-CONTRATO] fixa os valores do LaTeX Cap. 3 (periodo kepleriano, t_ecl = 1105,3908 s). Quebra se algum parametro [HIPOTESE DECLARADA] mudar.
"""
import math
import types
import numpy as np
import pytest
import modelo_barramento as mb

try:
    import contrato_parametros as cp
except Exception:                      # pragma: no cover
    cp = None
try:
    import modelo_termico as mt
except Exception:                      # pragma: no cover
    mt = None
try:
    import modelo_ia as mi
except Exception:                      # pragma: no cover
    mi = None

TE, T = mb.T_ECL_CONTRATO_S, mb.T_ORB_KEPLER_S


# ---------- selftests embutidos ----------
def test_selftests_embutidos_passam():
    res = mb.run_selftests()
    assert all(v == "PASS" for v in res.values()), {k: v for k, v in res.items() if v != "PASS"}
    assert len(res) == 15


# ---------- regressao do contrato / LaTeX ----------
def test_regressao_balanco_orbital():
    o = mb.orbit_budget(TE, T)
    assert abs(o["L_ecl_bus_W"] - 19643.19) < 0.01
    assert abs(o["P_TI_sun_sustentavel_W"] - 38176.18) < 0.01
    assert abs(o["E_nom_req_Wh"] - 32051.76) < 0.01
    assert abs(o["E_term_ecl_Wh"] - 6218.04) < 0.01 and abs(o["E_chem_ecl_Wh"] - 6410.35) < 0.01
    assert abs(o["P_TI_sun_sem_carga_W"] - 42964.75) < 0.01 and o["viavel_sol"]


def test_regressao_fluxos_e_q_node():
    ps = mb.orbit_budget(TE, T)["P_TI_sun_sustentavel_W"]
    s = mb.bus_flow(mb.PV_OUT_DESIGN_W, ps)
    assert abs(s["q_buck"] - 4500.0) < 1e-6 and abs(s["q_dab"] - 1364.14) < 0.01 and abs(s["q_pol"]) < 1e-12
    assert abs(s["q_bd"] - 148.79) < 0.01 and abs(s["s_bat_term"] - 4810.89) < 0.01 and abs(s["curtail_array"]) < 1e-6
    assert abs(s["q_node"] - 45092.31) < 0.01
    e = mb.bus_flow(0.0, 18000.0)
    assert abs(e["q_node"] - 20153.91) < 0.01 and abs(e["q_bd"] - 607.52) < 0.01 and abs(e["s_bat_term"] + 20250.71) < 0.01


def test_regressao_etapas_do_modulo_5_vs_versao_anterior():
    """Efeito medido em 01/12/2026: eta_pol 0.90->1.0 sobe P_TI_sol em +4.273 W; eta_ch/eta_dis/fade o reduzem em 166,9 W e elevam E_nom em +28,9%."""
    ant = mb.orbit_budget(TE, T, eta_pol=0.90, eta_ch=1.0, eta_dis=1.0, fade=0.0)
    mid = mb.orbit_budget(TE, T, eta_ch=1.0, eta_dis=1.0, fade=0.0)
    new = mb.orbit_budget(TE, T)
    assert abs(ant["P_TI_sun_sustentavel_W"] - 34070.12) < 0.01 and abs(mid["P_TI_sun_sustentavel_W"] - 38343.06) < 0.01
    assert abs(mid["P_TI_sun_sustentavel_W"] - ant["P_TI_sun_sustentavel_W"] - 4272.95) < 0.05
    assert abs(new["P_TI_sun_sustentavel_W"] - mid["P_TI_sun_sustentavel_W"] + 166.88) < 0.05
    assert abs(new["E_nom_req_Wh"] / mid["E_nom_req_Wh"] - 1.0 - 0.2886) < 5e-4


# ---------- B-01 ----------
def test_b01_eta_pol_padrao_1():
    assert mb.ETA_POL == 1.0 and abs(mb.load_chain(30000.0)["q_pol"]) < 1e-12
    assert abs(mb.load_chain(30000.0, mb.ETA_DAB, 0.90)["p_bus"] - 34524.43) < 0.01


# ---------- B-02 ----------
def test_b02_com_e_sem_perdas_da_bateria():
    sem = mb.orbit_budget(TE, T, eta_ch=1.0, eta_dis=1.0, fade=0.0)
    com = mb.orbit_budget(TE, T)
    assert com["P_TI_sun_sustentavel_W"] < sem["P_TI_sun_sustentavel_W"] and com["E_nom_req_Wh"] > sem["E_nom_req_Wh"]
    assert abs(com["E_chem_ecl_Wh"] - com["E_term_ecl_Wh"] / mb.ETA_DIS) < 1e-9
    assert abs(com["E_nom_req_Wh"] - com["E_eol_req_Wh"] / (1.0 - mb.FADE)) < 1e-9


def test_b02_fade_so_altera_capacidade():
    a, b = mb.orbit_budget(TE, T, fade=0.0), mb.orbit_budget(TE, T, fade=0.30)
    assert a["P_TI_sun_sustentavel_W"] == b["P_TI_sun_sustentavel_W"]
    assert abs(b["E_nom_req_Wh"] / a["E_nom_req_Wh"] - 1.0 / 0.70) < 1e-12


def test_b02_p_ti_ecl_max_para_e_nom():
    e_nom_j = 9.0e3 * 3600.0
    o = mb.orbit_budget(TE, T, e_nom_j=e_nom_j)
    # ida e volta: com a energia nominal requerida, P_TI_ecl maximo deve ser o P_TI_ecl de projeto (18 kW)
    o2 = mb.orbit_budget(TE, T, e_nom_j=mb.orbit_budget(TE, T)["E_nom_req_Wh"] * 3600.0)
    assert abs(o2["P_TI_ecl_max_para_E_nom_W"] - 18000.0) < 1e-6
    assert o["P_TI_ecl_max_para_E_nom_W"] < 18000.0


def test_b02_fechamento_periodico():
    o = mb.orbit_budget(TE, T)
    assert abs(mb.orbit_budget(TE, T, p_ti_sun=o["P_TI_sun_sustentavel_W"])["saldo_energia_orbita_Wh"]) < 1e-6
    assert mb.orbit_budget(TE, T, p_ti_sun=o["P_TI_sun_sustentavel_W"] + 500.0)["saldo_energia_orbita_Wh"] < 0.0


# ---------- B-04 fronteira termica ----------
@pytest.mark.parametrize("h,sol,ecl", [({"buck": True, "bd": True}, 45092.31, 20153.91), ({"buck": True, "bd": False}, 44943.52, 19546.39),
                                       ({"buck": False, "bd": True}, 40592.31, 20153.91), ({"buck": False, "bd": False}, 40443.52, 19546.39)])
def test_b04_q_node_por_fronteira(h, sol, ecl):
    ps = mb.orbit_budget(TE, T)["P_TI_sun_sustentavel_W"]
    assert abs(mb.bus_flow(mb.PV_OUT_DESIGN_W, ps, heat_in_node=h)["q_node"] - sol) < 0.01
    assert abs(mb.bus_flow(0.0, 18000.0, heat_in_node=h)["q_node"] - ecl) < 0.01


def test_b04_reducao_10_por_cento_no_sol():
    ps = mb.orbit_budget(TE, T)["P_TI_sun_sustentavel_W"]
    a = mb.bus_flow(mb.PV_OUT_DESIGN_W, ps)["q_node"]
    b = mb.bus_flow(mb.PV_OUT_DESIGN_W, ps, heat_in_node={"buck": False, "bd": False})["q_node"]
    assert abs(100.0 * (b / a - 1.0) + 10.31) < 0.01


def test_b04_heat_in_node_invalido():
    for bad in ({"x": 1}, {"buck": 1, "bd": True}, {"buck": True}, [True, True]):
        with pytest.raises(ValueError):
            mb.bus_flow(1.0, 1.0, heat_in_node=bad)


# ---------- balanco e conservacao ----------
def test_conservacao_aleatoria():
    rng = np.random.default_rng(777)
    worst = 0.0
    for _ in range(3000):
        e = rng.uniform(0.8, 1.0, 4)
        r = mb.bus_flow(rng.uniform(0.0, 60e3), rng.uniform(0.0, 45e3), p_aux=rng.uniform(0, 2000), eta_buck=e[0], eta_dab=e[1], eta_pol=e[2], eta_bd=e[3],
                        p_chg_max_bus=rng.choice([float("inf"), 3000.0, 0.0]),
                        heat_in_node={"buck": bool(rng.integers(0, 2)), "bd": bool(rng.integers(0, 2))})
        worst = max(worst, abs(r["residuo_W"]))
    assert worst < 1e-8, worst


def test_conservacao_total_com_eficiencias_unitarias():
    r = mb.bus_flow(50000.0, 30000.0, p_aux=1000.0, eta_buck=1.0, eta_dab=1.0, eta_pol=1.0, eta_bd=1.0)
    assert abs(r["s_bat_term"] - 19000.0) < 1e-9 and r["q_buck"] == r["q_bd"] == r["q_dab"] == r["q_pol"] == 0.0


def test_potencia_aux_dividida_em_calor_e_optica():
    r = mb.bus_flow(50000.0, 30000.0)
    assert abs(r["heat_aux"] - 903.2) < 1e-9 and abs(r["opt_aux"] - 96.8) < 1e-9


def test_limite_de_carga_gera_curtailment():
    r = mb.bus_flow(50000.0, 20000.0, p_chg_max_bus=1000.0)
    assert abs(r["s_bat_term"] - mb.ETA_BD * 1000.0) < 1e-9 and r["curtail_array"] > 0.0 and abs(r["residuo_W"]) < 1e-9
    z = mb.bus_flow(50000.0, 20000.0, p_chg_max_bus=0.0)
    assert z["s_bat_term"] == 0.0 and abs(z["residuo_W"]) < 1e-9


# ---------- sensibilidades medidas em 01/12/2026 ----------
@pytest.mark.parametrize("kw,dp", [({"eta_buck": 0.88}, -1448.25), ({"eta_buck": 0.94}, 1448.25), ({"eta_buck": 0.96}, 2413.75),
                                   ({"eta_dab": 0.95}, -685.84), ({"eta_dab": 0.98}, 641.59), ({"eta_bd": 0.95}, -203.75), ({"eta_bd": 0.99}, 191.52),
                                   ({"eta_ch": 0.98}, -73.29), ({"eta_dis": 0.95}, -100.81), ({"p_pv_out": 0.95 * 50000.0}, -2196.51),
                                   ({"p_aux": 1500.0}, -604.64), ({"p_ti_ecl": 10000.0}, 2019.91), ({"eta_pol": 0.90}, -4272.10)])
def test_sensibilidade_oat_em_p_ti_sol(kw, dp):
    base = mb.orbit_budget(TE, T)["P_TI_sun_sustentavel_W"]
    assert abs(mb.orbit_budget(TE, T, **kw)["P_TI_sun_sustentavel_W"] - base - dp) < 0.05


def test_periodo_nodal_efeito_desprezivel_em_p_ti():
    base = mb.orbit_budget(TE, T)["P_TI_sun_sustentavel_W"]
    nod = mb.orbit_budget(mb.T_ECL_NODAL_S, mb.T_ORB_NODAL_S)["P_TI_sun_sustentavel_W"]
    assert abs(nod - base) < 0.02                                             # +0,009 W medido
    assert 30.0 < mb.orbit_budget(mb.T_ECL_NODAL_S, mb.T_ORB_NODAL_S)["E_nom_req_Wh"] - mb.orbit_budget(TE, T)["E_nom_req_Wh"] < 45.0   # +38,8 Wh medido


def test_eclipse_longo_reduz_p_ti_e_aumenta_capacidade():
    a, b = mb.orbit_budget(TE, T), mb.orbit_budget(2023.33, T)
    assert b["P_TI_sun_sustentavel_W"] < a["P_TI_sun_sustentavel_W"] and b["E_nom_req_Wh"] > a["E_nom_req_Wh"]


# ---------- dominio ----------
@pytest.mark.parametrize("fn", [lambda: mb.load_chain(-1.0), lambda: mb.load_chain(True), lambda: mb.bus_flow(1.0, 1.0, eta_buck=0.0),
                                lambda: mb.bus_flow(float("nan"), 1.0), lambda: mb.bus_flow(1.0, 1.0, p_chg_max_bus=-1.0),
                                lambda: mb.orbit_budget(6000.0, 5926.0), lambda: mb.orbit_budget(1000.0, 5926.0, fade=1.0),
                                lambda: mb.orbit_budget(1000.0, 5926.0, eta_ch=0.0), lambda: mb.orbit_budget(1000.0, 5926.0, eta_dis=1.2),
                                lambda: mb.orbit_budget(1000.0, 5926.0, p_ti_ecl=-5.0)])
def test_dominio(fn):
    with pytest.raises(ValueError):
        fn()


def test_reprodutibilidade():
    assert mb.orbit_budget(TE, T) == mb.orbit_budget(TE, T)


# ---------- B-06 consistencia ----------
def test_consistencia_com_stubs():
    c = {"eta_buck": mb.ETA_BUCK, "eta_dab": mb.ETA_DAB, "eta_pol": mb.ETA_POL, "eta_bd": mb.ETA_BD, "eta_ch": mb.ETA_CH, "eta_dis": mb.ETA_DIS,
         "p_aux": mb.P_AUX_W, "q_aux": mb.Q_AUX_HEAT_W, "p_pv": mb.PV_OUT_DESIGN_W, "fade": mb.FADE, "soc_min": mb.SOC_MIN, "soc_max": mb.SOC_MAX}
    stub_mt = types.SimpleNamespace(BUS={k: c[k] for k in ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "p_pv")},
                                    BESS={k: c[k] for k in ("eta_ch", "eta_dis", "fade", "soc_min", "soc_max")})
    stub_ia = types.SimpleNamespace(DEFAULTS={"eta_dab": c["eta_dab"], "eta_pol": c["eta_pol"], "q_aux_other": 560.0, "q_oisl": 343.2})
    assert mb.verifica_consistencia_barramento(c, stub_mt, stub_ia) == []
    assert mb.verifica_consistencia_barramento(dict(c, eta_dab=0.95)) != []
    assert any(x.startswith("eta_pol") for x in mb.verifica_consistencia_barramento(None, types.SimpleNamespace(BUS=dict(stub_mt.BUS, eta_pol=0.90), BESS=stub_mt.BESS)))
    assert any("ausente" in x for x in mb.verifica_consistencia_barramento(None, types.SimpleNamespace()))


@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_consistencia_com_contrato_real():
    assert mb.verifica_consistencia_barramento(cp.PROJETO_1P0) == []
    assert any(x.startswith("eta_pol") for x in mb.verifica_consistencia_barramento(cp.LEGADO_2B_0P90))


@pytest.mark.skipif(mt is None, reason="modelo_termico nao importavel")
def test_consistencia_com_modelo_termico_real():
    assert mb.verifica_consistencia_barramento(None, mt) == []


@pytest.mark.skipif(mi is None, reason="modelo_ia nao importavel")
def test_consistencia_com_modelo_ia_real():
    assert mb.verifica_consistencia_barramento(None, None, mi) == []


@pytest.mark.skipif(mi is None, reason="modelo_ia nao importavel")
def test_cadeia_de_carga_igual_a_do_modelo_ia():
    for p in (1000.0, 18000.0, 30000.0, 40000.0):
        a, b = mb.load_chain(p), mi.heat_chain(p)
        assert abs(a["p_bus"] - b["p_bus"]) < 1e-9 and abs(a["q_pol"] - b["q_pol"]) < 1e-9 and abs(a["q_dab"] - b["q_dab"]) < 1e-9


@pytest.mark.skipif(mt is None, reason="modelo_termico nao importavel")
def test_t_orb_do_contrato_igual_ao_modelo_termico():
    assert abs(mb.T_ORB_KEPLER_S - mt.T_ORB) < 1e-9 and abs(mb.T_ECL_CONTRATO_S - mt.T_ECL) < 1e-9
