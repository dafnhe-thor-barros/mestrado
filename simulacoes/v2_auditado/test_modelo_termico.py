"""test_modelo_termico.py -- testes pytest do modelo_termico (Marco 3), revisao do Modulo #7 (01/12/2026).
Rodar:  pytest -q test_modelo_termico.py
Verificacao = o codigo implementa as equacoes (solucoes analiticas, ordem de convergencia, balanco de energia) e reproduz os valores do contrato/LaTeX.
NAO e validacao experimental (TVAC/orbita). Valores 'medidos em 01/12/2026' vem do sandbox (mesmo codigo), nao da sua maquina.
Os testes que dependem de outros modulos (ia, barramento, bess, orbital, fv, contrato) sao pulados se o modulo nao estiver na pasta.
"""
import math
import types
import numpy as np
import pytest
import modelo_termico as mt

try:
    import contrato_parametros as cp
except Exception:                      # pragma: no cover
    cp = None
mods = {}
for _n in ("modelo_ia", "modelo_barramento", "modelo_bess", "modelo_orbital", "modelo_fv"):
    try:
        mods[_n] = __import__(_n)
    except Exception:                  # pragma: no cover
        mods[_n] = None
ia, mb, mbs, orb, fvm = (mods[k] for k in ("modelo_ia", "modelo_barramento", "modelo_bess", "modelo_orbital", "modelo_fv"))

P_SUN = mt.analytic_orbit(mt.T_ECL, mt.T_ORB, 18000.0)["P_TI_sun_sust_W"]


# ---------- selftests embutidos ----------
def test_selftests_embutidos_passam():
    res = mt.run_selftests()
    falhas = {k: v for k, v in res.items() if not (v.startswith("PASS") or v.startswith("SKIPPED"))}
    assert not falhas, falhas
    assert len(res) == 22


# ---------- plant_fingerprint (T-01..T-08 NAO podem mudar os dicionarios do hash) ----------
def test_par_e_dicionarios_do_hash_inalterados():
    assert set(mt.PAR) == {"coating", "alpha", "eps", "k", "delta", "L", "c_area", "n_nodes", "r_int", "c_mod", "n_mod", "c_fluid", "kappa_dab", "t_space", "t_orb", "t_ecl",
                           "beta_deg", "q_ir", "albedo", "g_sun", "f_view", "linear_h", "t_inf"} and len(mt.PAR) == 23
    assert mt.PAR["c_area"] == 4860.0 and mt.PAR["r_int"] == 0.08 and mt.PAR["c_mod"] == 500.0 and mt.PAR["c_fluid"] == 5.0e4 and mt.PAR["n_nodes"] == 40
    assert mt.BUS["eta_pol"] == 1.0 and mt.COATINGS["Z93_EOL30"] == (0.36, 0.90)
    assert (mt.T_ORB, mt.T_ECL, mt.BETA_DEG, mt.F_VIEW_90) == (5926.379071134441, 1105.3908, 58.37416, 0.232871441130663)


@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_plant_fingerprint_continua_igual_ao_do_contrato():
    assert cp.plant_fingerprint() == "3A4B013FEC539B08D056A5F32F0663900E3A87D628E28E7C3BAF022D4F40AB5D"
    assert cp.CKPT_PLANTA_SHA256["v2c.pt"] == cp.plant_fingerprint()


@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_contrato_consistente_com_o_hub():
    assert mt.verifica_consistencia_termico(cp.PROJETO_1P0) == []
    assert any(x.startswith("eta_pol") for x in mt.verifica_consistencia_termico(cp.LEGADO_2B_0P90))


# ---------- regressao do projeto (contrato / LaTeX) ----------
def test_regressao_fechamento_eta_pol_1():
    s = mt.size_bess(mt.T_ECL, mt.T_ORB, 18000.0)
    assert s["n_par"] == 19 and s["n_cells"] == 2052 and abs(s["mass_cells_kg"] - 235.98) < 0.01 and abs(s["E_req_EOL_Wh"] - 25641.41) < 0.01
    assert abs(s["dod_eol"] - 0.2410458) < 1e-6 and abs(P_SUN - 38176.18) < 0.02 and abs(s["L_ecl_bus_W"] - 19643.19) < 0.01
    assert mt.size_bess(2023.3335273230243, mt.T_ORB, 18000.0)["n_cells"] == 3672
    assert abs(mt.bus_heat(50000.0, 40000.0)["q_node"] - 46924.63) < 0.02


def test_regressao_legado_eta_pol_090():
    s = mt.size_bess(mt.T_ECL, mt.T_ORB, 18000.0, eta_pol=0.90)
    assert s["n_par"] == 21 and s["n_cells"] == 2268 and abs(s["E_inst_BOL_Wh"] - 36741.6) < 0.05 and abs(s["P_TI_sun_sust_W"] - 33904.08) < 0.05
    assert abs(mt.bus_heat(50000.0, 40000.0, eta_pol=0.90)["q_node"] - 51483.17) < 0.02


def test_regressao_area_de_projeto():
    d = mt.design_area(P_SUN)
    assert abs(d["a_pl"] - 49.89754) < 2e-4 and abs(d["a_emit_2faces_m2"] - 99.79508) < 4e-4 and abs(d["eta_fin"] - 0.9313225) < 1e-5
    assert abs(d["f_MHz"] - 1353.752) < 0.01 and abs(d["t_root_C"] - 49.45889) < 5e-4 and abs(d["t_tip_C"] - 41.98668) < 5e-4 and abs(d["q_rej_W"] - 45092.28) < 0.05
    assert abs(d["tj_C"] - 80.0) < 0.01 and d["bi_face"] < 1e-4 and abs(d["balanco_resid_W"]) < 1e-6
    assert abs(mt.design_area(18000.0)["a_pl"] - 22.27616) < 1e-3 and abs(mt.design_area(40000.0)["a_pl"] - 52.9634) < 1e-3


def test_regressao_orbita_acoplada():
    a = mt.design_area(P_SUN)["a_pl"]
    n = mt.PAR["n_mod"]
    hs, he = mt.bus_heat(50000.0, P_SUN), mt.bus_heat(0.0, 18000.0)
    qs, qe = hs["heat_aux"] + hs["q_buck"] + hs["q_bd"], he["heat_aux"] + he["q_buck"] + he["q_bd"]
    r = mt._orbit_run(a, mt.ia_f_for_power(P_SUN / n, 80.0)[0], mt.ia_f_for_power(18000.0 / n, 80.0)[0], qs, qe, 6, 25.0)[1]
    s = mt._orbit_stats(r, mt.T_ORB, 6)
    assert abs(s["tj_max_C"] - 78.13856) < 5e-3 and abs(s["tj_min_C"] - 14.74496) < 5e-2 and abs(s["t_root_max_C"] - 47.82733) < 5e-3 and s["rel_resid_energia"] < 1e-9
    h4, h4e = mt.bus_heat(50000.0, 40000.0), mt.bus_heat(0.0, 40000.0)
    r0 = mt._orbit_run(a, mt.IA["f_nom"], mt.IA["f_nom"], h4["heat_aux"] + h4["q_buck"] + h4["q_bd"], h4e["heat_aux"] + h4e["q_buck"] + h4e["q_bd"], 6, 25.0)[1]
    assert abs(mt._orbit_stats(r0, mt.T_ORB, 6)["tj_max_C"] - 86.4983) < 5e-3


# ---------- convergencia e conservacao ----------
def test_ordens_de_convergencia():
    cn, be = mt._lumped_errors((100.0, 50.0, 25.0, 12.5), 0.5), mt._lumped_errors((100.0, 50.0, 25.0, 12.5), 1.0)
    assert 1.95 < mt._orders(cn)[-1] < 2.05 and 0.95 < mt._orders(be)[-1] < 1.05
    el, en = mt._linear_fin_errors((10, 20, 40, 80, 160)), mt._nonlinear_fin_errors((10, 20, 40, 80, 160))
    assert mt._orders([x[0] for x in el])[-1] > 1.99 and mt._orders([x[0] for x in en])[-1] > 1.99 and en[-1][0] < 5e-4


def test_balanco_de_energia_do_transitorio():
    p = mt._merge()
    pl = mt.Plant(60.0, p, mt.orbit_drive(p, 1300.0, 600.0, 5500.0, 1500.0))
    r = pl.simulate(np.concatenate(([320.0], np.full(pl.N + 1, 300.0))), 5 * p["t_orb"], 25.0, 0.5, mt.orbit_breaks(p, 5))
    assert r["rel_resid"] < 1e-7 and float(r["y"].min()) >= p["t_space"] and bool(np.all(np.isfinite(r["y"])))


def test_estacionario_igual_ao_limite_do_transitorio():
    q = 2.0 * (0.36 * 1361.0 * 0.3 * mt.F_VIEW_90 * 0.5 + 0.9 * 237.0 * mt.F_VIEW_90)
    pl = mt.Plant(60.0, None, mt.static_drive(1300.0, q, 5500.0))
    ys = pl.steady()
    r = pl.simulate(np.concatenate(([320.0], np.full(pl.N + 1, 300.0))), 40000.0, 100.0, 0.5)
    assert ys is not None and float(np.max(np.abs(r["y"] - ys))) < 1e-5


# ---------- T-04 sensibilidade (parametros sem fonte) ----------
@pytest.mark.parametrize("par,dA", [({"r_int": 0.04}, -18.012), ({"r_int": 0.16}, 57.001), ({"delta": 1e-3}, 6.368), ({"delta": 4e-3}, -3.363), ({"L": 0.05}, -3.745),
                                    ({"L": 0.10}, 4.990), ({"k": 100.0}, 4.315), ({"k": 400.0}, -3.931), ({"coating": "Z93_BOL"}, -4.135), ({"coating": "AgFEP_BOL"}, 14.153),
                                    ({"kappa_dab": 1.0 / 0.95 - 1.0}, 1.431), ({"q_ir": 230.0}, -0.302), ({"q_ir": 244.0}, 0.304), ({"albedo": 0.28}, -0.246), ({"albedo": 0.32}, 0.248)])
def test_sensibilidade_da_area(par, dA):
    base = mt.design_area(P_SUN)["a_pl"]
    assert abs(100.0 * (mt.design_area(P_SUN, par)["a_pl"] / base - 1.0) - dA) < 0.01


def test_malha_40_nos_adequada():
    base = mt.design_area(P_SUN)["a_pl"]
    assert abs(100.0 * (mt.design_area(P_SUN, {"n_nodes": 20})["a_pl"] / base - 1.0)) < 0.01       # -0,004% medido


# ---------- T-03 ambiente (opt-in) ----------
def test_t03_padrao_legado_preservado():
    par, cz = mt.par_ambiente()
    assert par == {} and cz is False
    assert mt.design_area(P_SUN, par or None, corr_sza=cz)["a_pl"] == mt.design_area(P_SUN)["a_pl"]
    assert mt.par_ambiente("legado_sp8067") == ({"q_ir": 237.0, "albedo": 0.30}, False)


@pytest.mark.parametrize("amb,rf,A,dA", [("anderson_media_alta_incl", None, 49.37436, -1.0485), ("anderson_quente_24h", None, 49.82264, -0.1501),
                                         ("anderson_quente_896s_comb", None, 50.72742, 1.6632), ("anderson_quente_896s_olrmax", None, 51.00007, 2.2096),
                                         ("anderson_quente_896s_olrmax", mt.RE_M + mt.TOA_ALT_M, 51.1859, 2.5820), ("anderson_quente_30min_olrmax", None, 50.77565, 1.7598),
                                         ("anderson_quente_90min_olrmax", None, 50.1509, 0.5078), (None, mt.RE_M + mt.TOA_ALT_M, 50.0516, 0.3088)])
def test_t03_efeito_do_ambiente_na_area(amb, rf, A, dA):
    base = mt.design_area(P_SUN)["a_pl"]
    par, cz = mt.par_ambiente(amb, rf)
    a = mt.design_area(P_SUN, par or None, corr_sza=cz)["a_pl"]
    assert abs(a - A) < 2e-3 and abs(100.0 * (a / base - 1.0) - dA) < 0.01


def test_t03_albedo_sza_e_fator_de_visao():
    assert mt.albedo_sza_corr(0.0) == 0.0 and abs(mt.albedo_sza_corr(30.0) - 0.027389) < 1e-5 and abs(mt.albedo_sza_corr(mt.BETA_DEG) - 0.075322) < 1e-5
    assert mt.albedo_sza_corr(80.0) == mt.albedo_sza_corr(65.0)
    assert abs(mt.f_view_90() - mt.F_VIEW_90) < 1e-12 and 1.015 < mt.f_view_90(mt.RE_M + mt.TOA_ALT_M) / mt.F_VIEW_90 < 1.03


def test_t03_orbit_drive_corr_sza_so_afeta_a_fase_iluminada():
    p = mt._merge()
    d0, d1 = mt.orbit_drive(p, 1300.0, 600.0, 5500.0, 1500.0), mt.orbit_drive(p, 1300.0, 600.0, 5500.0, 1500.0, corr_sza=True)
    assert d1(0.0)["q_abs"] > d0(0.0)["q_abs"] and d1(0.5 * mt.T_ORB)["q_abs"] == d0(0.5 * mt.T_ORB)["q_abs"]


def test_t03_ambiente_dominio():
    for bad in (lambda: mt.par_ambiente("inexistente"), lambda: mt.par_ambiente(periodo="xyz"), lambda: mt.f_view_90(1e9)):
        with pytest.raises(ValueError):
            bad()


# ---------- T-05 periodo nodal (opt-in) ----------
def test_t05_periodo_nodal():
    par, cz = mt.par_ambiente(periodo="nodal")
    assert par == {"t_orb": mt.T_ORB_NODAL, "t_ecl": mt.T_ECL_NODAL} and cz is False
    assert abs(mt.T_ORB_NODAL - mt.T_ORB - 7.189) < 0.01 and abs(mt.T_ECL_NODAL - mt.T_ECL - 1.339) < 0.01
    assert abs(mt.analytic_orbit(mt.T_ECL_NODAL, mt.T_ORB_NODAL, 18000.0)["P_TI_sun_sust_W"] - P_SUN) < 0.05
    assert mt.design_area(P_SUN, par)["a_pl"] == mt.design_area(P_SUN)["a_pl"]          # design_area e estacionario: nao depende do periodo
    p = mt._merge(par)
    pl = mt.Plant(50.0, par, mt.orbit_drive(p, 1300.0, 600.0, 5500.0, 1500.0))
    r = pl.simulate(np.concatenate(([320.0], np.full(pl.N + 1, 300.0))), 2 * mt.T_ORB_NODAL, 50.0, 0.5, mt.orbit_breaks(p, 2))
    assert r["rel_resid"] < 1e-7


# ---------- T-07 constante de tempo ----------
def test_t07_constante_de_tempo():
    r = mt.report_tau()
    assert abs(r["C_J_K"] - 342502.0) < 1.0 and abs(r["frac_pele"] - 0.7080) < 5e-4 and abs(r["frac_modulos"] - 0.1460) < 5e-4 and abs(r["frac_fluido"] - 0.1460) < 5e-4
    assert abs(r["G_ponta_W_K"] - 593.77) < 0.05 and abs(r["G_raiz_W_K"] - 637.02) < 0.05 and abs(r["tau_ponta_s"] - 576.82) < 0.05 and abs(r["tau_raiz_s"] - 537.66) < 0.05
    assert r["ambiente_896s_adequado"] is True and r["tau_raiz_s"] < r["tau_ponta_s"] < 896.0


# ---------- eficiencias na planta real (pendencia do Modulo #5) ----------
@pytest.mark.parametrize("eb,ed,P,A,q", [(None, None, 38176.18, 49.89754, 45092.28), (0.88, None, 36727.93, 49.12469, 45092.22), (0.96, None, 40589.93, 50.20566, 44481.25),
                                         (None, 0.92, 36162.92, 48.58307, 44866.41), (0.88, 0.92, 34782.92, 47.87151, 44866.41), (0.96, 0.98, 41267.77, 49.5114, 43866.19)])
def test_eficiencias_na_planta_real(eb, ed, P, A, q):
    d = mt.design_area_eficiencias(eb, ed)
    assert abs(d["p_ti_sol_sust_W"] - P) < 0.05 and abs(d["a_pl"] - A) < 2e-3 and abs(d["q_rej_W"] - q) < 0.05 and abs(d["tj_C"] - 80.0) < 0.01


def test_caso_conservador_088_092_reduz_a_area_porque_reduz_a_potencia_sustentavel():
    """Contraintuitivo, mas coerente: a area e dimensionada para a P_TI SUSTENTAVEL; com eficiencias menores ela cai de 38.176 W para 34.783 W (-8,9%) e o calor do no
    cai so 0,5% (45.092 -> 44.866 W). A area NAO e a de uma carga fixa; para carga fixa o calor dos conversores sobe e a area cresceria (nao medido)."""
    b, c = mt.design_area_eficiencias(), mt.design_area_eficiencias(0.88, 0.92)
    assert c["p_ti_sol_sust_W"] < b["p_ti_sol_sust_W"] and abs(100.0 * (c["a_pl"] / b["a_pl"] - 1.0) + 4.060) < 0.01
    assert abs(100.0 * (c["q_rej_W"] / b["q_rej_W"] - 1.0) + 0.50) < 0.02 and c["t_root_C"] > b["t_root_C"]


# ---------- consistencia (T-01/T-02) ----------
def _stubs():
    ia_s = types.SimpleNamespace(DEFAULTS=dict(mt.IA, eta_dab=0.9655, eta_pol=1.0, q_oisl=343.2, q_aux_other=560.0))
    orb_s = types.SimpleNamespace(S_NOMINAL=1361.0, ALBEDO=0.30, Q_IR=237.0, kepler_period_s=lambda h: mt.T_ORB, view_factor_closed=lambda h, phi: mt.F_VIEW_90,
                                  nodal_period_s=lambda h: mt.T_ORB_NODAL, AMBIENTES={k: dict(v, conferir=False) for k, v in mt.AMBIENTES_OPT.items()})
    return ia_s, orb_s


def test_consistencia_com_stubs_e_deteccao_de_divergencia():
    ia_s, orb_s = _stubs()
    assert mt.verifica_consistencia_termico(None, ia_s, None, None, orb_s) == []
    assert any("eta_pol" in x for x in mt.verifica_consistencia_termico(None, types.SimpleNamespace(DEFAULTS=dict(ia_s.DEFAULTS, eta_pol=0.90))))
    amb = dict(orb_s.AMBIENTES, anderson_quente_896s_olrmax=dict(olr=300.0, albedo=0.20, corr_sza=True))
    assert any("olr" in x for x in mt.verifica_consistencia_termico(None, None, None, None, types.SimpleNamespace(**dict(orb_s.__dict__, AMBIENTES=amb))))
    assert any("sem a chave" in x for x in mt.verifica_consistencia_termico({"eta_buck": 0.91}))


@pytest.mark.skipif(any(m is None for m in (ia, mb, mbs, orb, fvm)), reason="algum modulo revisado nao esta na pasta")
def test_consistencia_com_os_modulos_revisados_reais():
    assert mt.verifica_consistencia_termico(None, ia, mb, mbs, orb, fvm) == []


@pytest.mark.skipif(any(m is None for m in (ia, mb, mbs, orb, fvm)), reason="algum modulo revisado nao esta na pasta")
def test_conferencia_cruzada_completa():
    assert mt._cross_check() == "PASS"


@pytest.mark.skipif(ia is None, reason="modelo_ia nao importavel")
def test_ia_p_igual_ao_modelo_ia():
    for f in (300.0, 900.0, 1410.0):
        for tj in (40.0, 80.0, 100.0):
            p, pl = mt.ia_p(f, tj)
            assert abs(ia.p_mod(f, tj) - p) < 1e-9 and abs(ia.p_components(f, tj)["p_leak"] - pl) < 1e-9


@pytest.mark.skipif(mb is None, reason="modelo_barramento nao importavel")
def test_bus_heat_igual_ao_barramento_no_padrao_eta_pol_1():
    for ppv, pti in ((50000.0, 40000.0), (50000.0, P_SUN), (0.0, 18000.0)):
        a, b = mt.bus_heat(ppv, pti), mb.bus_flow(ppv, pti)
        assert abs(a["q_node"] - b["q_node"]) < 1e-6 and abs(a["q_buck"] - b["q_buck"]) < 1e-9 and abs(a["q_bd"] - b["q_bd"]) < 1e-9


# ---------- dominio e reprodutibilidade ----------
@pytest.mark.parametrize("fn", [lambda: mt.Plant(-1.0, None, mt.static_drive(1000.0, 0.0, 0.0)), lambda: mt.Plant(10.0, {"n_nodes": 1}, mt.static_drive(1000.0, 0.0, 0.0)),
                                lambda: mt.Plant(10.0, {"coating": "x"}, mt.static_drive(1000.0, 0.0, 0.0)), lambda: mt.Plant(10.0, {"foo": 1}, mt.static_drive(1000.0, 0.0, 0.0)),
                                lambda: mt.design_area(-5.0), lambda: mt.bus_heat(-1.0, 10.0), lambda: mt.Plant(10.0, None, None)])
def test_dominio(fn):
    with pytest.raises(ValueError):
        fn()


def test_reprodutibilidade():
    p = mt._merge()
    pl = mt.Plant(60.0, p, mt.orbit_drive(p, 1300.0, 600.0, 5500.0, 1500.0))
    y0 = np.concatenate(([320.0], np.full(pl.N + 1, 300.0)))
    a, b = pl.simulate(y0, 3000.0, 50.0, 0.5, mt.orbit_breaks(p, 1)), pl.simulate(y0, 3000.0, 50.0, 0.5, mt.orbit_breaks(p, 1))
    assert bool(np.array_equal(a["tj"], b["tj"])) and bool(np.array_equal(a["y"], b["y"]))
