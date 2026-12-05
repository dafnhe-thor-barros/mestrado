"""test_modelo_bess.py -- testes pytest do modelo_bess (Marco 2c), revisao do Modulo #6 (01/12/2026).
Rodar:  pytest -q test_modelo_bess.py
Verificacao = o codigo implementa o balanco e reproduz os valores do contrato/LaTeX e do datasheet Saft; NAO e validacao experimental da bateria.
[REGRESSAO-CONTRATO] fixa os valores do LaTeX Cap. 3 (periodo kepleriano, t_ecl = 1105,3908 s). Quebra se algum parametro [HIPOTESE DECLARADA] mudar.
Valores marcados 'medido em 01/12/2026' vem do sandbox (replica das mesmas formulas), nao da sua maquina.
"""
import math
import types
import numpy as np
import pytest
import modelo_bess as mbs

try:
    import contrato_parametros as cp
except Exception:                      # pragma: no cover
    cp = None
try:
    import modelo_termico as mt
except Exception:                      # pragma: no cover
    mt = None
try:
    import modelo_barramento as mb
except Exception:                      # pragma: no cover
    mb = None

TE, T = mbs.T_ECL_CONTRATO_S, mbs.T_ORB_KEPLER_S


# ---------- selftests embutidos ----------
def test_selftests_embutidos_passam():
    res = mbs.run_selftests()
    falhas = {k: v for k, v in res.items() if not (v == "PASS" or v.startswith("SKIPPED"))}
    assert not falhas, falhas
    assert len(res) == 18


# ---------- celula (datasheet Saft VES 16) ----------
def test_celula_datasheet():
    assert abs(mbs.E_CELL_WH - 16.2) < 1e-12 and mbs.N_SER == 108
    assert abs(mbs.SPEC_E_MIN_WH_KG * mbs.M_CELL_KG - 16.1) < 1e-9                  # 140 Wh/kg x 0,115 kg = 16,1 Wh (0,6% abaixo de 16,2)
    assert mbs.V_CELL_MIN * mbs.N_SER < 400.0 < mbs.V_CELL_MAX * mbs.N_SER           # 291,6 V a 442,8 V
    assert mbs.T_CHG_C == (10.0, 35.0) and mbs.T_DIS_C == (0.0, 40.0) and mbs.LEO_CYCLES_AT_40DOD == 60000


def test_ciclos_da_missao():
    n = mbs.mission_cycles(T)
    assert abs(n - 53249.378) < 0.01 and n < mbs.LEO_CYCLES_AT_40DOD


# ---------- S-01 eta_pol e regressao do contrato ----------
def test_s01_padrao_eta_pol_1():
    assert mbs.PAR["eta_pol"] == 1.0 and mbs.PAR_LEGADO_2B_0P90["eta_pol"] == 0.90


def test_regressao_contrato_novo_padrao():
    s = mbs.size_bess(TE, T, 18000.0)
    assert s["n_par"] == 19 and s["n_cells"] == 2052 and abs(s["n_par_real"] - 18.3195) < 1e-3
    assert abs(s["mass_cells_kg"] - 235.98) < 0.01 and abs(s["E_req_BOL_Wh"] - 32051.76) < 0.01 and abs(s["E_req_EOL_Wh"] - 25641.41) < 0.01
    assert abs(s["E_inst_BOL_Wh"] - 33242.4) < 0.01 and abs(s["dod_eol"] - 0.24105) < 5e-5 and abs(s["dod_bol"] - 0.19284) < 5e-5
    assert abs(s["P_TI_sun_sust_W"] - 38176.18) < 0.02 and abs(s["L_ecl_bus_W"] - 19643.19) < 0.01


def test_s01_legado_eta_pol_090_e_regressao_do_2b():
    s = mbs.size_bess(TE, T, 18000.0, mbs.PAR_LEGADO_2B_0P90)
    assert s["n_par"] == 21 and s["n_cells"] == 2268 and abs(s["mass_cells_kg"] - 260.82) < 0.01
    assert abs(s["E_req_BOL_Wh"] - 35431.77) < 0.01 and abs(s["P_TI_sun_sust_W"] - 33904.08) < 0.02 and abs(s["L_ecl_bus_W"] - 21714.66) < 0.01
    par = dict(mbs.PAR_LEGADO_2B_0P90, eta_ch=1.0, eta_dis=1.0)
    a = mbs.analytic_orbit(1105.39, T, 18000.0, par)
    e = mbs.size_bess(1105.39, T, 18000.0, par, fade=0.0, continuous=True)
    assert abs(a["P_TI_sun_sust_W"] - 34070.12) < 0.05 and abs(e["E_req_EOL_Wh"] - 27495.03) < 0.05           # saida local confirmada do Marco 2b


# ---------- balanco ----------
def test_balanco_igual_ao_barramento_por_formula_independente():
    p = mbs.PAR
    l_ecl = 18000.0 / (p["eta_dab"] * p["eta_pol"]) + p["p_aux"]
    e_chem = l_ecl * TE / p["eta_bd"] / p["eta_dis"]
    l_sun = p["eta_buck"] * p["p_pv_out"] - e_chem / (p["eta_ch"] * p["eta_bd"] * (T - TE))
    a = mbs.analytic_orbit(TE, T, 18000.0)
    assert abs(a["P_TI_sun_sust_W"] - (l_sun - p["p_aux"]) * p["eta_dab"] * p["eta_pol"]) < 1e-9 and abs(a["E_chem_out_Wh"] - e_chem / 3600.0) < 1e-9


def test_perdas_unitarias_reduzem_ao_caso_ideal():
    par = dict(eta_ch=1.0, eta_dis=1.0, eta_bd=1.0, eta_dab=1.0, eta_pol=1.0, eta_buck=1.0)
    a = mbs.analytic_orbit(TE, T, 18000.0, par)
    assert abs(a["L_ecl_bus_W"] - 19000.0) < 1e-9 and abs(a["S_bus_W"] - 19000.0 * TE / (T - TE)) < 1e-9


def test_analytic_orbit_dominio():
    for bad in (lambda: mbs.analytic_orbit(7000.0, 5926.0, 1.0), lambda: mbs.analytic_orbit(-1.0, 5926.0, 1.0), lambda: mbs.analytic_orbit(1000.0, 5926.0, -1.0),
                lambda: mbs.analytic_orbit(1000.0, 5926.0, 1.0, {"eta_ch": 0.0}), lambda: mbs.analytic_orbit(1000.0, 5926.0, 1.0, {"eta_ch": True}),
                lambda: mbs.analytic_orbit(1000.0, 5926.0, 1.0, {"x": 1.0})):
        with pytest.raises(ValueError):
            bad()


# ---------- sensibilidades medidas em 01/12/2026 ----------
@pytest.mark.parametrize("kw,n", [({"fade": 0.10}, 1836), ({"fade": 0.30}, 2268), ({"par": {"eta_dis": 0.99}}, 1944), ({"par": {"eta_dis": 0.95}}, 2052),
                                  ({"par": {"eta_ch": 0.99}}, 2052), ({"par": {"eta_bd": 0.95}}, 2052), ({"par": {"eta_bd": 0.99}}, 1944),
                                  ({"par": {"eta_dab": 0.95}}, 2052), ({"par": {"p_aux": 500.0}}, 1944), ({"par": {"p_aux": 1500.0}}, 2052)])
def test_sensibilidade_oat_numero_de_celulas(kw, n):
    assert mbs.size_bess(TE, T, 18000.0, **kw)["n_cells"] == n


def test_fade_nao_altera_a_energia_exigida_no_eol():
    a, b = mbs.size_bess(TE, T, 18000.0, fade=0.10), mbs.size_bess(TE, T, 18000.0, fade=0.30)
    assert a["E_req_EOL_Wh"] == b["E_req_EOL_Wh"] and abs(b["E_req_BOL_Wh"] / a["E_req_BOL_Wh"] - 0.90 / 0.70) < 1e-12


def test_dimensionamento_por_caso():
    for ti, n in ((0.0, 1), (5000.0, 6), (10000.0, 11), (18000.0, 19), (25000.0, 26)):
        assert mbs.size_bess(TE, T, ti)["n_par"] == n
    for ti, n in ((0.0, 2), (5000.0, 11), (10000.0, 20), (18000.0, 34), (25000.0, 46)):
        assert mbs.size_bess(2023.3335273230243, T, ti)["n_par"] == n


# ---------- S-03 fade (Prevot et al. 2017, leitura grafica) ----------
def test_s03_tabela_de_fade():
    rows = mbs.fade_sensibilidade(TE, T, 18000.0)
    n = {r[0]: r[3] for r in rows}
    assert n == {"20%DoD_20C_EOCV3.9V": 16, "20%DoD_20C_EOCV4.05V": 17, "30%DoD_20C": 18, "20%DoD_30C": 19, "40%DoD_20C": 19, "50%DoD_20C": 21,
                 "contrato (fade 0.20)": 19}
    assert abs(rows[0][4] - 27571.41) < 0.05 and abs(rows[-1][4] - 32051.76) < 0.05


def test_s03_energia_eol_e_constante_na_tabela():
    rows = mbs.fade_sensibilidade(TE, T, 18000.0)[:-1]
    ref = rows[0][4] * (1 - rows[0][1])
    assert all(abs(r[4] * (1 - r[1]) - ref) < 1e-6 for r in rows)


# ---------- S-04 plausibilidade I2R ----------
def test_s04_plausibilidade_i2r():
    s = mbs.size_bess(TE, T, 18000.0)
    t = mbs.taxas_c(s, TE, T, 18000.0)
    for r, ed, ec in ((30.0, 0.97716, 0.99457), (33.0, 0.97487, 0.99403), (38.0, 0.97106, 0.99313)):
        assert abs(mbs.plausibilidade_i2r(t["i_dis_A"], r) - ed) < 2e-5 and abs(mbs.plausibilidade_i2r(t["i_chg_A"], r) - ec) < 2e-5
    assert mbs.plausibilidade_i2r(0.0, 38.0) == 1.0
    with pytest.raises(ValueError):
        mbs.plausibilidade_i2r(-1.0, 30.0)


def test_s04_eta_dis_cai_com_p_ti_no_eclipse():
    s = mbs.size_bess(TE, T, 18000.0)
    v = []
    for ti in (10000.0, 18000.0, 25000.0, 40000.0):
        i = mbs.analytic_orbit(TE, T, ti)["s_out_W"] / (mbs.N_SER * mbs.V_CELL_NOM) / s["n_par"]
        v.append(mbs.plausibilidade_i2r(i, 33.0))
    assert all(v[k + 1] < v[k] for k in range(3)) and abs(v[0] - 0.98547) < 5e-5 and abs(v[3] - 0.94572) < 5e-5


# ---------- S-05 energia da celula (opt-in, leitura grafica) ----------
def test_s05_padrao_e_pontos_de_referencia():
    assert abs(mbs.e_cell_wh(20.0, 0.5) - mbs.E_CELL_WH) < 1e-12
    assert abs(mbs.e_cell_wh(0.0, 0.5) - 14.5104) < 1e-3 and abs(mbs.e_cell_wh(40.0, 0.5) - 17.4920) < 1e-3
    assert abs(mbs.e_cell_wh(20.0, 0.2) - 16.9951) < 1e-3 and abs(mbs.e_cell_wh(20.0, 2.0) - 15.0074) < 1e-3


def test_s05_monotonia():
    ts = [mbs.e_cell_wh(t, 0.5) for t in range(-20, 51, 5)]
    assert all(ts[k + 1] > ts[k] for k in range(len(ts) - 1))
    rs = [mbs.e_cell_wh(20.0, c) for c in (0.2, 0.5, 1.0, 2.0)]
    assert all(rs[k + 1] < rs[k] for k in range(3))


@pytest.mark.parametrize("t,n,cells", [(0.0, 21, 2268), (10.0, 20, 2160), (20.0, 19, 2052), (30.0, 18, 1944), (40.0, 17, 1836)])
def test_s05_dimensionamento_por_temperatura(t, n, cells):
    s = mbs.size_bess(TE, T, 18000.0, e_cell_wh=mbs.e_cell_wh(t, 0.5))
    assert s["n_par"] == n and s["n_cells"] == cells


def test_s05_janela_de_operacao():
    assert mbs.janela_operacao(25.0) == {"carga": True, "descarga": True}
    assert mbs.janela_operacao(5.0) == {"carga": False, "descarga": True}
    assert mbs.janela_operacao(40.0) == {"carga": False, "descarga": True} and mbs.janela_operacao(41.0) == {"carga": False, "descarga": False}


def test_s05_dominio():
    for bad in (lambda: mbs.e_cell_wh(60.0, 0.5), lambda: mbs.e_cell_wh(-30.0, 0.5), lambda: mbs.e_cell_wh(20.0, 5.0), lambda: mbs.e_cell_wh(True, 0.5),
                lambda: mbs.size_bess(1000.0, 5926.0, 1.0, e_cell_wh=0.0), lambda: mbs.size_bess(1000.0, 5926.0, 1.0, e_cell_wh=True)):
        with pytest.raises(ValueError):
            bad()


def test_s05_simulate_usa_e_cell_do_bess():
    t, te = 6000.0, 1200.0
    s = mbs.size_bess(te, t, 18000.0, continuous=True, e_cell_wh=mbs.e_cell_wh(10.0, 0.5))
    a = mbs.analytic_orbit(te, t, 18000.0)
    r = mbs.simulate(s, te, t, n_orb=6, dt=10.0, p_ti_sun_req=a["P_TI_sun_sust_W"])
    assert abs(r["e_cap_Wh"] - s["E_req_EOL_Wh"]) < 1e-6 and abs(r["soc_min_last"] - mbs.SOC_MIN) < 1e-6


# ---------- S-06 / S-07 taxas ----------
def test_s06_s07_taxas_c():
    s = mbs.size_bess(TE, T, 18000.0)
    t = mbs.taxas_c(s, TE, T, 18000.0)
    assert abs(t["i_dis_A"] - 2.7413) < 5e-4 and abs(t["c_dis"] - 0.6092) < 5e-4 and abs(t["i_chg_A"] - 0.6512) < 5e-4 and abs(t["c_chg"] - 0.1447) < 5e-4
    assert abs(t["folga_c_chg"] - 2.764) < 5e-3 and abs(t["margem_i_dis_20A"] - 7.296) < 5e-3 and abs(t["Ah_carga_por_celula"] - 0.8721) < 5e-4


def test_s06_fontes_divergentes_registradas():
    assert abs(mbs.CHG_C_RATE_LEO - 0.4) < 1e-12 and abs(mbs.CHG_C_RATE_PREVOT_TAB2[0.20] - 0.2) < 1e-12 and abs(mbs.CHG_C_RATE_PREVOT_TAB2[0.40] - 0.4) < 1e-12


def test_pior_caso_de_corrente_abaixo_de_20a():
    s = mbs.size_bess(TE, T, 18000.0)
    i = mbs.analytic_orbit(TE, T, 40000.0)["s_out_W"] / (mbs.N_SER * mbs.V_CELL_NOM) / s["n_par"]
    assert abs(i - 5.9213) < 5e-4 and i < mbs.I_DIS_MAX_A


# ---------- simulacao ----------
def test_simulacao_dimensionada_fecha_a_orbita():
    s = mbs.size_bess(TE, T, 18000.0)
    ps = mbs.analytic_orbit(TE, T, 18000.0)["P_TI_sun_sust_W"]
    r = mbs.simulate(s, TE, T, n_orb=12, dt=10.0, p_ti_sun_req=ps)
    assert abs(r["soc_min_last"] - 0.70591) < 5e-4 and abs(r["soc_max_last"] - 0.94796) < 5e-4
    assert r["shed_Wh_orbit"] == 0.0 and r["aux_unmet_Wh_orbit"] == 0.0 and r["curtail_Wh_orbit"] == 0.0
    assert abs(r["ti_ecl_mean_W"] - 18000.0) < 1e-6 and abs(r["q_batt_peak_W"] - 626.31) < 0.05 and r["ledger_resid_max_W"] < 1e-6


def test_simulacao_pedindo_40kw_no_sol_racionaliza_o_eclipse():
    s = mbs.size_bess(TE, T, 18000.0)
    r = mbs.simulate(s, TE, T, n_orb=12, dt=10.0, p_ti_sun_req=40000.0)
    assert abs(r["shed_Wh_orbit"] - 2242.98) < 0.1 and abs(r["ti_ecl_mean_W"] - 10725.47) < 0.1 and r["soc_min_run"] >= mbs.SOC_MIN - 1e-9


def test_simulacao_bess_pequeno_5p():
    r = mbs.simulate({"n_ser": 108, "n_par": 5, "fade": 0.20}, TE, T, n_orb=12, dt=10.0, p_ti_sun_req=mbs.analytic_orbit(TE, T, 18000.0)["P_TI_sun_sust_W"])
    assert abs(r["ti_ecl_mean_W"] - 4189.33) < 0.1 and abs(r["shed_Wh_orbit"] - 4258.29) < 0.1 and abs(r["i_cell_dis_max_A"] - 10.417) < 5e-3
    assert abs(r["i_cell_chg_max_A"] - 1.8) < 1e-9 and r["aux_unmet_Wh_orbit"] == 0.0                   # a carga bate no limite de C/2,5 (1,8 A)


def test_convergencia_em_dt_medida():
    s = mbs.size_bess(TE, T, 18000.0)
    ps = mbs.analytic_orbit(TE, T, 18000.0)["P_TI_sun_sust_W"]
    ref = mbs.simulate(s, TE, T, n_orb=3, dt=1.0, p_ti_sun_req=ps)["soc_min_last"]
    err = {dt: abs(mbs.simulate(s, TE, T, n_orb=3, dt=dt, p_ti_sun_req=ps)["soc_min_last"] - ref) for dt in (40.0, 10.0, 5.0)}
    assert abs(ref - 0.708907) < 5e-5 and err[5.0] < 2e-3 and err[5.0] < err[10.0] < err[40.0]


def test_inverso_max_ti_ecl():
    for n_par, ti in ((5, 4210.82), (10, 9387.14), (20, 19739.78)):
        p, ok = mbs.max_ti_ecl(TE, mbs.N_SER * n_par)
        assert ok and abs(p - ti) < 0.05
    p20, _ = mbs.max_ti_ecl(TE, mbs.N_SER * 20)
    s_back = mbs.size_bess(TE, T, p20, continuous=True)
    assert abs(s_back["n_par"] - 20.0) < 1e-9                       # ida e volta: P_TI maxima de 20 ramos exige exatamente 20 ramos


def test_reprodutibilidade():
    s = mbs.size_bess(TE, T, 18000.0)
    assert mbs.simulate(s, TE, T, n_orb=2) == mbs.simulate(s, TE, T, n_orb=2)


# ---------- consistencia (S-02) ----------
def _stubs():
    c = {"eta_buck": 0.91, "eta_dab": 0.9655, "eta_pol": 1.0, "eta_bd": 0.97, "eta_ch": 0.995, "eta_dis": 0.97, "p_aux": 1000.0, "q_aux": 903.2, "p_pv": 50000.0,
         "fade": 0.20, "soc_min": 0.70, "soc_max": 0.95, "n_ser": 108, "e_cell": 16.2}
    mt_ = types.SimpleNamespace(BUS={k: c[k] for k in ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "p_pv")},
                                BESS={k: c[k] for k in ("eta_ch", "eta_dis", "fade", "soc_min", "soc_max", "n_ser", "e_cell")})
    kw = dict(ETA_BUCK=0.91, ETA_DAB=0.9655, ETA_POL=1.0, ETA_BD=0.97, ETA_CH=0.995, ETA_DIS=0.97, P_AUX_W=1000.0, PV_OUT_DESIGN_W=50000.0, FADE=0.20,
              SOC_MIN=0.70, SOC_MAX=0.95, Q_AUX_HEAT_W=903.2)
    return c, mt_, kw


def test_consistencia_com_stubs():
    c, mt_, kw = _stubs()
    assert mbs.verifica_consistencia_bess(c, mt_, types.SimpleNamespace(**kw)) == []
    assert mbs.verifica_consistencia_bess(dict(c, eta_dab=0.95)) != []
    assert any(x.startswith("eta_pol") for x in mbs.verifica_consistencia_bess(None, types.SimpleNamespace(BUS=dict(mt_.BUS, eta_pol=0.90), BESS=mt_.BESS)))
    assert any(x.startswith("fade") for x in mbs.verifica_consistencia_bess(None, None, types.SimpleNamespace(**dict(kw, FADE=0.1))))
    assert any("ausente" in x for x in mbs.verifica_consistencia_bess(None, types.SimpleNamespace()))


@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_consistencia_com_contrato_real():
    assert mbs.verifica_consistencia_bess(cp.PROJETO_1P0) == []
    assert any(x.startswith("eta_pol") for x in mbs.verifica_consistencia_bess(cp.LEGADO_2B_0P90))


@pytest.mark.skipif(mt is None, reason="modelo_termico nao importavel")
def test_consistencia_com_modelo_termico_real():
    assert mbs.verifica_consistencia_bess(None, mt) == []


@pytest.mark.skipif(mb is None, reason="modelo_barramento nao importavel")
def test_consistencia_com_modelo_barramento_real():
    assert mbs.verifica_consistencia_bess(None, None, mb) == []


@pytest.mark.skipif(mb is None, reason="modelo_barramento nao importavel")
def test_conferencia_cruzada_com_orbit_budget_incluindo_perdas_da_bateria():
    assert mbs._cross_check() == "PASS"
    o = mb.orbit_budget(TE, T)
    s = mbs.size_bess(TE, T, 18000.0, continuous=True)
    assert abs(o["E_nom_req_Wh"] - s["E_req_BOL_Wh"]) < 1e-6 and abs(o["P_TI_sun_sustentavel_W"] - s["P_TI_sun_sust_W"]) < 1e-6


def test_bess_terminal_fade_neutral():
    import modelo_bess as _bess
    cap, rmult = _bess.terminal_fade_factor(0.0, life_profile=None)
    assert cap == 1.0 and rmult == 1.0


def test_bess_terminal_fade_eol():
    import modelo_bess as _bess
    cap, rmult = _bess.terminal_fade_factor(60000.0, life_profile="bess_eol")
    assert 0.50 <= cap < 0.80
    assert rmult > 2.0


def test_bess_terminal_fade_monotonic():
    import modelo_bess as _bess
    c0, r0 = _bess.terminal_fade_factor(0.0, life_profile="bess_bol")
    c1, r1 = _bess.terminal_fade_factor(30000.0, life_profile="bess_bol")
    c2, r2 = _bess.terminal_fade_factor(60000.0, life_profile="bess_bol")
    assert c0 > c1 > c2
    assert r0 < r1 < r2
