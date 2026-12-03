"""test_modelo_orbital.py -- testes pytest do modelo_orbital (Marco 1), revisao do Modulo #2 (01/12/2026).
Rodar:  pytest -q test_modelo_orbital.py
Verificacao = codigo implementa a equacao (casos analiticos, convergencia, implementacoes independentes). Nao e validacao experimental.
Testes marcados [REGRESSAO-CONTRATO] fixam os valores publicados no LaTeX/contrato com periodo='kepler'; quebram se o modelo mudar sem decisao.
"""
import math
from datetime import datetime, timezone, timedelta
import numpy as np
import pytest
import modelo_orbital as mo

ALT = 700e3
Z93_EOL = dict(eps=0.90, alpha=0.36)     # COATINGS["Z93_EOL30"] de modelo_termico.py: (alpha, eps) = (0.36, 0.90)


def _utc(y, m, d, h=0):
    return datetime(y, m, d, h, tzinfo=timezone.utc)


# ---------- tempo, Sol, constantes ----------
def test_jd_j2000():
    assert abs(mo.jd_from_datetime(_utc(2000, 1, 1, 12)) - 2451545.0) < 1e-9


def test_b_wgs84_derivado_e_literatura():
    assert abs(mo.WGS84_B_M - mo.WGS84_A_M * (1 - 1 / mo.WGS84_INV_F)) < 1e-9
    assert abs(mo.WGS84_B_M - 6356752.3142) < 1e-3


def test_j2_consistente_com_parametros_definidores_do_wgs84():
    """J2 derivado de a, 1/f, GM e omega (gravidade normal, Heiskanen & Moritz). omega = 7292115e-11 rad/s [NAO VERIFICADO no NGA]."""
    a, b = mo.WGS84_A_M, mo.WGS84_B_M
    f = 1.0 / mo.WGS84_INV_F
    e2, ep = f * (2.0 - f), math.sqrt(a * a - b * b) / b
    m = (7292115.0e-11) ** 2 * a * a * b / mo.WGS84_GM
    q0 = 0.5 * ((1.0 + 3.0 / ep ** 2) * math.atan(ep) - 3.0 / ep)
    j2 = e2 / 3.0 * (1.0 - 2.0 * m * ep / (15.0 * q0))
    assert abs(j2 - mo.WGS84_J2) / mo.WGS84_J2 < 1e-9


def test_constantes_usno_fixas():
    """Constantes lidas na pagina oficial do USNO em 01/12/2026."""
    assert mo.SUN_MEAN_LON_RATE_DEG_DAY == 0.98564736
    s = mo.sun_usno(2451545.0)                                    # J2000: D = 0
    assert abs(s["q_deg"] - 280.459) < 1e-9


def test_periodo_kepler():
    a = mo.WGS84_A_M + ALT
    n = math.sqrt(mo.WGS84_GM / a ** 3)
    assert abs(mo.kepler_period_s(ALT) - 2 * math.pi / n) < 1e-9
    assert 5925.0 < mo.kepler_period_s(ALT) < 5928.0
    assert abs(mo.kepler_period_s(ALT) - 5926.379071134441) < 1e-6          # [REGRESSAO-CONTRATO] T_ORB do modelo_termico/LaTeX


def test_periodo_nodal_maior_que_kepler_em_sso_700km():
    tk, tn = mo.kepler_period_s(ALT), mo.nodal_period_s(ALT)
    assert 5.0 < tn - tk < 9.0, (tk, tn)                 # +7.19 s medido em 01/12/2026 (+0.12%)
    assert mo.orbit_period_s(ALT, periodo="kepler") == tk and mo.orbit_period_s(ALT, periodo="nodal") == tn
    assert mo.orbit_period_s(ALT) == (tn if mo.PERIODO_PADRAO == "nodal" else tk)
    with pytest.raises(ValueError):
        mo.orbit_period_s(ALT, periodo="xyz")


def test_periodo_nodal_equatorial_e_polar_sentido_fisico():
    """J2: fator = 1 + 3/4 J2 (Re/a)^2 (6 - 8 sin^2 i). i = 90: 6-8 < 0 => T maior; i = 0: 6 > 0 => T menor que o kepleriano."""
    assert mo.nodal_period_s(ALT, 90.0) > mo.kepler_period_s(ALT)
    assert mo.nodal_period_s(ALT, 0.0) < mo.kepler_period_s(ALT)
    assert abs(mo.nodal_period_s(ALT, math.degrees(math.asin(math.sqrt(0.75)))) - mo.kepler_period_s(ALT)) < 1e-9   # 6 - 8 sin^2 i = 0


def test_sol_equinocio_solsticio_equacao_do_tempo():
    d19 = mo.sun_usno(mo.jd_from_datetime(_utc(2026, 3, 19, 12)))["dec_deg"]
    d22 = mo.sun_usno(mo.jd_from_datetime(_utc(2026, 3, 22, 12)))["dec_deg"]
    ds = mo.sun_usno(mo.jd_from_datetime(_utc(2026, 6, 21, 12)))["dec_deg"]
    eq = [mo.sun_usno(mo.jd_from_datetime(_utc(2026, 1, 1) + timedelta(days=k)))["eqt_min"] for k in range(365)]
    assert d19 < 0.0 < d22
    assert 23.35 < ds < 23.50
    assert 16.0 < max(eq) < 17.0 and -15.0 < min(eq) < -13.5


def test_distancia_solar_perielio_afelio():
    r_jan = mo.sun_usno(mo.jd_from_datetime(_utc(2026, 1, 4)))["R_au"]
    r_jul = mo.sun_usno(mo.jd_from_datetime(_utc(2026, 7, 6)))["R_au"]
    assert r_jan < 0.985 and r_jul > 1.015


# ---------- SSO por J2 ----------
def test_sso_inclinacao_consistente_com_taxa_do_sol():
    i = mo.sso_inclination_deg(ALT)
    assert 98.0 < i < 98.4
    assert abs(i - 98.18796) < 1e-4                      # [REGRESSAO-CONTRATO] LaTeX: 98.188 deg
    assert abs(mo.secular_raan_rad_s(ALT, i) - mo.SUN_RATE_RAD_S) < 1e-15


def test_sso_inclinacao_cresce_com_altitude():
    assert mo.sso_inclination_deg(500e3) < mo.sso_inclination_deg(700e3) < mo.sso_inclination_deg(1000e3)


def test_sso_inexistente_em_altitude_extrema():
    with pytest.raises(ValueError, match="heliossincrona"):
        mo.sso_inclination_deg(10000e3)


def test_j2_taxa_secular_vs_propagador():
    pytest.importorskip("scipy")
    g = mo.orbit_geometry(_utc(2026, 3, 1), 18.0, ALT)
    ts, R, V = mo.propagate_j2(g["raan_deg"], g["inc_deg"], ALT, 86400.0, 20.0)
    num = mo.j2_drift_deg_day(ts, R, V)
    ana = mo.secular_raan_deg_day(ALT, g["inc_deg"])
    assert abs(num - ana) / abs(ana) < 0.02, (num, ana)


# ---------- LTAN, beta ----------
def test_beta_por_ltan_em_2026():
    d0 = _utc(2026, 1, 1)
    res = {}
    for L in (18.0, 6.0, 10.5):
        b = [abs(mo.orbit_geometry(d0 + timedelta(days=k), L, ALT)["beta_deg"]) for k in range(365)]
        res[L] = (min(b), max(b))
    assert 57.0 < res[18.0][0] < 60.0 and res[18.0][1] > 85.0
    assert 57.0 < res[6.0][0] < 60.0 and res[6.0][1] > 85.0
    assert res[10.5][0] > 10.0 and res[10.5][1] < 30.0


def test_beta_minimo_ltan18_regressao_contrato():
    """[REGRESSAO-CONTRATO] beta_min = 58.37416 deg em 21/06/2026 (LaTeX Cap. 3)."""
    d0 = _utc(2026, 1, 1)
    b = [(abs(mo.orbit_geometry(d0 + timedelta(days=k), 18.0, ALT, periodo="kepler")["beta_deg"]), k) for k in range(365)]
    bmin, k = min(b)
    assert abs(bmin - 58.37416) < 1e-4, bmin
    assert (d0 + timedelta(days=k)).date().isoformat() == "2026-06-21"


def test_ltan_convencao_media_vs_aparente():
    d = _utc(2026, 2, 11)
    gm = mo.orbit_geometry(d, 18.0, ALT, convention="mean")
    ga = mo.orbit_geometry(d, 18.0, ALT, convention="apparent")
    dra = abs((gm["raan_deg"] - ga["raan_deg"] + 180.0) % 360.0 - 180.0)
    assert abs(dra - abs(gm["eqt_min"]) * 0.25) < 0.05


def test_beta_normal_do_plano_ortogonal():
    P, Q, h = mo.orbit_frame(math.radians(70.0), math.radians(98.19))
    assert abs(P @ Q) < 1e-12 and abs(np.linalg.norm(h) - 1.0) < 1e-12


# ---------- eclipse ----------
def test_lente_vs_integracao_esferica_e_defeito_do_legado():
    rs = math.asin(mo.R_SUN_M / mo.AU_M)
    re = math.asin(mo.WGS84_A_M / (mo.WGS84_A_M + ALT))
    xs = np.linspace(-rs, rs, 301)
    X, Y = np.meshgrid(xs, xs)
    r = np.hypot(X, Y)
    m = r <= rs
    ph = np.arctan2(Y, X)
    vx, vz = np.sin(r) * np.cos(ph), np.cos(r)
    worst = 0.0
    for k in (-0.9, -0.5, 0.0, 0.5, 0.9):
        g = re + k * rs
        ex = float(((np.arccos(np.clip(vx * math.sin(g) + vz * math.cos(g), -1, 1)) > re) & m).sum() / m.sum())
        worst = max(worst, abs(float(mo.sunlit_fraction(g, rs, re)[0]) - ex))
    assert worst < 4e-3
    assert float(mo.sunlit_fraction(re, rs, re, legacy=True, clip=False)[0]) < -10.0


def test_cone_tende_ao_cilindro_quando_rsol_tende_a_zero():
    assert abs(mo.eclipse_cone_beta_s(30.0, ALT, 1e-7, n=200000) - mo.eclipse_cyl_beta_s(30.0, ALT)) < 0.5


def test_operacional_esfera_cilindrica_igual_analitico():
    g = mo.orbit_geometry(_utc(2026, 6, 1), 10.5, ALT)
    t_op = mo.eclipse_equivalent_s(g["raan_deg"], g["inc_deg"], g["sun"], ALT, 1e-9, b=mo.WGS84_A_M, n=200000, mode="cyl")
    assert t_op > 1000.0
    assert abs(t_op - mo.eclipse_cyl_beta_s(g["beta_deg"], ALT, g["inc_deg"])) < 0.3


@pytest.mark.parametrize("ltan,data", [(10.5, (2026, 6, 1)), (14.0, (2026, 9, 1)), (18.0, (2026, 11, 20))])
def test_elipsoide_operacional_vs_raycast_independente(ltan, data):
    g = mo.orbit_geometry(_utc(*data), ltan, ALT)
    t_op = mo.eclipse_equivalent_s(g["raan_deg"], g["inc_deg"], g["sun"], ALT, 1e-9, n=200000, mode="cyl")
    t_ray = mo.eclipse_ray_s(g["raan_deg"], g["inc_deg"], g["sun"], ALT, n=200000)
    assert abs(t_op - t_ray) < 0.3, (t_op, t_ray)


def test_cone_elipsoide_vs_cilindro_elipsoide_diferenca_pequena():
    """mode='cone' (penumbra do elipsoide via esfera de raio efetivo) deve ficar a < 1 s do cilindro no dia de beta minimo (0.09 s medido em 01/12/2026)."""
    g = mo.orbit_geometry(_utc(2026, 6, 21), 18.0, ALT)
    cone = mo.eclipse_equivalent_s(g["raan_deg"], g["inc_deg"], g["sun"], ALT, g["rs_rad"], n=100000, mode="cone")
    cyl = mo.eclipse_equivalent_s(g["raan_deg"], g["inc_deg"], g["sun"], ALT, 1e-9, n=100000, mode="cyl")
    assert abs(cone - cyl) < 1.0, (cone, cyl)


def test_convergencia_em_n():
    rs = math.asin(mo.R_SUN_M / mo.AU_M)
    ref = mo.eclipse_cone_beta_s(63.8, ALT, rs, n=640000)
    err = {n: abs(mo.eclipse_cone_beta_s(63.8, ALT, rs, n=n) - ref) for n in (5000, 10000, 20000, 40000)}
    assert err[40000] < 0.5
    assert err[40000] <= err[5000] + 1e-9


def test_eclipse_monotono_em_beta_e_limites():
    rs = math.asin(mo.R_SUN_M / mo.AU_M)
    v = [mo.eclipse_cone_beta_s(b, ALT, rs, n=40000) for b in np.arange(0.0, 64.6, 0.5)]
    assert all(v[i + 1] <= v[i] + 0.05 for i in range(len(v) - 1))
    assert v[0] < mo.orbit_period_s(ALT) / 2.0 and min(v) >= 0.0


def test_fracao_solar_em_0_1():
    rs = math.asin(mo.R_SUN_M / mo.AU_M)
    g = np.linspace(0.0, 3.1, 4000)
    f = mo.sunlit_fraction(g, rs, math.asin(mo.WGS84_A_M / (mo.WGS84_A_M + ALT)))
    assert f.min() >= 0.0 and f.max() <= 1.0


def test_eclipse_maximo_anual_ltan18_regressao_contrato():
    """[REGRESSAO-CONTRATO] T_ECL = 1105.3908 s (contrato/LaTeX), periodo kepleriano, cone, elipsoide, n = 20000. Tolerancia 0.01 s."""
    sc = mo.scan_year(18.0, ALT, n=20000, periodo="kepler")
    assert abs(float(sc["ecl_s"].max()) - 1105.3908) < 0.01, float(sc["ecl_s"].max())


def test_eclipse_maximo_nodal_maior_que_kepler():
    g = mo.orbit_geometry(_utc(2026, 6, 21), 18.0, ALT)
    a = (g["raan_deg"], g["inc_deg"], g["sun"], ALT, g["rs_rad"])
    tk = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler")
    tn = mo.eclipse_equivalent_s(*a, n=40000, periodo="nodal")
    assert 0.5 < tn - tk < 2.5, (tk, tn)                  # +1.34 s medido em 01/12/2026


def test_dr_sombra_aumenta_eclipse_quase_linearmente():
    g = mo.orbit_geometry(_utc(2026, 6, 21), 18.0, ALT)
    a = (g["raan_deg"], g["inc_deg"], g["sun"], ALT, g["rs_rad"])
    t0 = mo.eclipse_equivalent_s(*a, n=40000)
    t10 = mo.eclipse_equivalent_s(*a, n=40000, dr_sombra_m=10e3)
    t30 = mo.eclipse_equivalent_s(*a, n=40000, dr_sombra_m=30e3)
    assert t0 < t10 < t30
    assert abs((t30 - t0) / 3.0 - (t10 - t0)) < 0.1 * (t10 - t0)       # ~ +19 s por 10 km medido
    cyl0 = mo.eclipse_equivalent_s(*a, n=100000, mode="cyl")
    ray = mo.eclipse_ray_s(a[0], a[1], a[2], ALT, n=100000, dr_sombra_m=0.0)
    assert abs(cyl0 - ray) < 0.3
    cyl = mo.eclipse_equivalent_s(*a, n=100000, mode="cyl", dr_sombra_m=30e3)
    ray = mo.eclipse_ray_s(a[0], a[1], a[2], ALT, n=100000, dr_sombra_m=30e3)
    assert abs(cyl - ray) < 0.3, (cyl, ray)


# ---------- fator de visao ----------
def test_fator_de_visao_vs_quadratura():
    worst = max(abs(mo.view_factor_closed(ALT, p) - mo.view_factor_quad(ALT, p)) for p in (10, 26, 30, 45, 60, 90, 120, 150, 154))
    assert worst < 5e-4, worst
    assert abs(mo.view_factor_closed(ALT, 30, legacy=True) - mo.view_factor_quad(ALT, 30)) > 0.3


def test_fator_de_visao_vs_quadratura_fonte_toa():
    rs = mo.WGS84_A_M + mo.TOA_ALT_M
    worst = max(abs(mo.view_factor_closed(ALT, p, r_fonte_m=rs) - mo.view_factor_quad(ALT, p, r_fonte_m=rs)) for p in (10, 45, 90, 120, 150))
    assert worst < 5e-4, worst


def test_fator_de_visao_limites_e_continuidade():
    H = (mo.WGS84_A_M + ALT) / mo.WGS84_A_M
    thm = math.degrees(math.asin(1 / H))
    assert abs(mo.view_factor_closed(ALT, 0.0) - 1 / H ** 2) < 1e-12
    assert mo.view_factor_closed(ALT, 170.0) == 0.0
    assert abs(mo.view_factor_closed(ALT, 90 - thm - 1e-6) - mo.view_factor_closed(ALT, 90 - thm + 1e-6)) < 1e-4
    assert abs(mo.view_factor_closed(ALT, 90 + thm - 1e-6) - mo.view_factor_closed(ALT, 90 + thm + 1e-6)) < 1e-4
    assert all(0.0 <= mo.view_factor_closed(ALT, p) <= 1.0 for p in np.linspace(0, 180, 361))


def test_F90_igual_a_equacao_do_latex_e_regressao():
    """[REGRESSAO-CONTRATO] F(90 deg) = 0.232871441130663 (contrato F_VIEW_90) = (asin(1/H) - sqrt(H^2-1)/H^2)/pi."""
    H = (mo.WGS84_A_M + ALT) / mo.WGS84_A_M
    eq = (math.asin(1 / H) - math.sqrt(H * H - 1.0) / H ** 2) / math.pi
    f = mo.view_factor_closed(ALT, 90.0)
    assert abs(f - eq) < 1e-12 and abs(f - 0.232871441130663) < 1e-12


def test_F90_toa_maior_que_superficie_em_cerca_de_2_porcento():
    f0 = mo.view_factor_closed(ALT, 90.0)
    f1 = mo.view_factor_closed(ALT, 90.0, r_fonte_m=mo.WGS84_A_M + mo.TOA_ALT_M)
    assert 1.015 < f1 / f0 < 1.03                         # +2.2% medido em 01/12/2026


# ---------- radiador / ambiente ----------
def test_radiador_opcao1_phi90_sem_sol_direto_faces_iguais():
    for th in np.linspace(0.0, 2 * math.pi, 37):
        e = mo.radiator_env(th, 58.4, ALT, law="s_cross_r", **Z93_EOL, caso_ambiente="legado_sp8067")
        assert abs(e["phi_deg"] - 90.0) < 1e-6 and abs(e["q_sol"]) < 1e-9
        assert abs(e["F"] - e["F_back"]) < 1e-9


def test_radiador_exige_eps_e_alpha():
    with pytest.raises(TypeError, match="eps e alpha"):
        mo.radiator_env(0.0, 58.4, ALT)
    with pytest.raises(TypeError):
        mo.radiator_env(0.0, 58.4, ALT, eps=0.9)


def test_q_ir_legado_regressao_latex():
    """[REGRESSAO-CONTRATO] q_IR = eps OLR F(90) = 0.90 * 237 * 0.232871 = 49.67 W/m2 (LaTeX Cap. 3)."""
    e = mo.radiator_env(0.0, 58.37416, ALT, **Z93_EOL, caso_ambiente="legado_sp8067")
    assert abs(e["q_ir"] - 49.67) < 0.01, e["q_ir"]
    assert abs(e["albedo_eff"] - 0.30) < 1e-12            # sem correcao SZA no legado


def test_ambientes_estrutura_e_ambiente_de_projeto():
    assert mo.AMBIENTE_PROJETO in mo.AMBIENTES
    for nome, a in mo.AMBIENTES.items():
        assert 150.0 < a["olr"] < 350.0 and 0.1 < a["albedo"] < 0.4, nome
        assert isinstance(a["corr_sza"], bool) and a["fonte"], nome
    assert mo.AMBIENTES["legado_sp8067"]["olr"] == mo.Q_IR and mo.AMBIENTES["legado_sp8067"]["albedo"] == mo.ALBEDO


def test_correcao_sza_anderson():
    assert mo.albedo_sza_correction(0.0) == 0.0
    assert abs(mo.albedo_sza_correction(30.0) - 0.027389) < 1e-5        # eq. p.6 de Anderson 2001 (coeficientes conferidos no PDF em 01/12/2026)
    assert abs(mo.albedo_sza_correction(58.37416) - 0.075322) < 1e-5
    assert mo.albedo_sza_correction(80.0) == mo.albedo_sza_correction(65.0)   # saturacao em 65 deg
    z = np.linspace(0.0, 65.0, 66)
    assert np.all(np.diff(mo.albedo_sza_correction(z)) > 0.0)


def test_ambiente_quente_maior_que_legado_no_radiador():
    base = mo.radiator_env(0.0, 58.37416, ALT, **Z93_EOL, caso_ambiente="legado_sp8067")
    quente = mo.radiator_env(0.0, 58.37416, ALT, **Z93_EOL, caso_ambiente="anderson_quente_896s_olrmax")
    assert quente["q_ir"] > base["q_ir"]
    projeto = mo.radiator_env(0.0, 58.37416, ALT, **Z93_EOL)
    assert projeto["caso_ambiente"] == mo.AMBIENTE_PROJETO


def test_r_fonte_toa_aumenta_q_ir():
    a = mo.radiator_env(0.0, 58.37416, ALT, **Z93_EOL, caso_ambiente="legado_sp8067")
    b = mo.radiator_env(0.0, 58.37416, ALT, **Z93_EOL, caso_ambiente="legado_sp8067", r_fonte_m=mo.WGS84_A_M + mo.TOA_ALT_M)
    assert 1.015 < b["q_ir"] / a["q_ir"] < 1.03


def test_albedo_subsatelite_vs_integral_de_calota():
    """Albedo no ponto subsatelite (hipotese do legado) vs integral lambertiana de calota: media dentro de 3%, pico dentro de 5% (medido +0.4% / -1.6%)."""
    beta, F = 58.37416, mo.view_factor_closed(ALT, 90.0)
    Re, r = mo.WGS84_A_M, mo.WGS84_A_M + ALT
    gmax = math.acos(Re / r)
    ng = nz = 160
    gam = (np.arange(ng) + 0.5) * gmax / ng
    zet = (np.arange(nz) + 0.5) * 2.0 * math.pi / nz
    Gm, Zm = np.meshgrid(gam, zet, indexing="ij")
    code, exact = [], []
    b = math.radians(beta)
    s = np.array([math.cos(b), 0.0, math.sin(b)])
    for th in np.linspace(0.0, 2.0 * math.pi, 37)[:-1]:
        rh = np.array([math.cos(th), math.sin(th), 0.0])
        n = np.cross(s, rh)
        n = n / np.linalg.norm(n)
        t = np.cross(n, rh)
        ph = np.cos(Gm)[..., None] * rh + np.sin(Gm)[..., None] * (np.cos(Zm)[..., None] * n + np.sin(Zm)[..., None] * t)
        d = Re * ph - r * rh
        dist = np.linalg.norm(d, axis=-1)
        u = d / dist[..., None]
        integ = (np.maximum(0.0, (ph * s).sum(-1)) * np.maximum(0.0, (u * n).sum(-1)) * np.maximum(0.0, -(u * ph).sum(-1))
                 / dist ** 2 * Re ** 2 * np.sin(Gm) * (gmax / ng) * (2 * math.pi / nz)).sum() / math.pi
        exact.append(integ)
        code.append(F * max(0.0, float(rh @ s)))
    code, exact = np.array(code), np.array(exact)
    assert abs(exact.mean() / code.mean() - 1.0) < 0.03
    assert abs(exact.max() / code.max() - 1.0) < 0.05


# ---------- resumo e reprodutibilidade ----------
def test_design_summary_sem_radiador_por_padrao():
    out = mo.design_summary(_utc(2026, 6, 21), 18.0, ALT, n=20000)
    assert "radiador_opcao1" not in out and out["ecl_elipsoide_cone_s"] > 1000.0
    out2 = mo.design_summary(_utc(2026, 6, 21), 18.0, ALT, n=20000, eps=0.90, alpha=0.36, dr_sens_m=[0.0, 30e3])
    assert out2["radiador_opcao1"]["caso"] == mo.AMBIENTE_PROJETO
    assert out2["ecl_vs_dr_sombra_s"]["30000.0"] > out2["ecl_vs_dr_sombra_s"]["0.0"]


def test_reprodutibilidade():
    rs = math.asin(mo.R_SUN_M / mo.AU_M)
    assert mo.eclipse_cone_beta_s(60.0, ALT, rs) == mo.eclipse_cone_beta_s(60.0, ALT, rs)


# ---------- revisao 2 (01/12/2026): limitacoes L-1..L-5 ----------
def _geom_21jun():
    g = mo.orbit_geometry(_utc(2026, 6, 21), 18.0, ALT, periodo="kepler")
    return g, (g["raan_deg"], g["inc_deg"], g["sun"], ALT, g["rs_rad"])


def test_L4_disco_vs_cone_elipsoide():
    """penumbra por integracao do disco x aproximacao de esfera de raio efetivo: 0.0056 s medido em 01/12/2026."""
    _, a = _geom_21jun()
    cone = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="cone")
    disk = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="disk")
    assert abs(disk - cone) < 0.05, (disk, cone)


def test_L4_disco_com_sol_pontual_igual_raycast():
    g, a = _geom_21jun()
    disk = mo.eclipse_equivalent_s(a[0], a[1], a[2], ALT, 1e-9, n=100000, periodo="kepler", mode="disk")
    ray = mo.eclipse_ray_s(a[0], a[1], a[2], ALT, n=100000, periodo="kepler")
    assert abs(disk - ray) < 0.3, (disk, ray)


def test_L4_disco_convergencia_na_malha_do_disco():
    _, a = _geom_21jun()
    g1 = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="disk", n_disco=(10, 40))
    g2 = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="disk", n_disco=(16, 64))
    assert abs(g1 - g2) < 0.1, (g1, g2)


def test_L4_paralaxe_do_sol_e_limb_darkening_pequenos():
    """Sol a distancia finita: +0.25 s medido. limb_u = 0.6 e VALOR DE TESTE (dado ausente): +0.007 s medido. Default = disco uniforme."""
    g, a = _geom_21jun()
    base = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="disk")
    par = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="disk", sun_dist_m=g["R_au"] * mo.AU_M)
    limb = mo.eclipse_equivalent_s(*a, n=40000, periodo="kepler", mode="disk", limb_u=0.6)
    assert abs(par - base) < 1.0 and abs(limb - base) < 0.1
    assert mo.LIMB_U_DEFAULT == 0.0


def test_L1_zonal_com_J2_igual_forma_classica():
    rng = np.random.default_rng(1)
    for _ in range(20):
        v = rng.normal(size=3)
        v = v / np.linalg.norm(v) * (mo.WGS84_A_M + rng.uniform(300e3, 1200e3))
        a1 = mo.acc_zonal(v, {2: mo.WGS84_J2})
        a2 = mo._acc_j2(0.0, np.concatenate([v, np.zeros(3)]))[3:]
        assert np.linalg.norm(a1 - a2) / np.linalg.norm(a2) < 1e-12


def test_L1_zonal_conserva_energia_com_J_sinteticos():
    """J3 e J4 SINTETICOS (so para o teste; os reais sao [DADO AUSENTE], ver ZONAIS_J_ONDE_ACHAR). Medido: 2.9e-11."""
    pytest.importorskip("scipy")
    jn = {2: mo.WGS84_J2, 3: 1.0e-6, 4: 5.0e-7}
    ts, R, V = mo.propagate_zonal(10.0, 98.19, ALT, 5 * 5926.0, 30.0, jn)
    E = 0.5 * (V * V).sum(1) - mo.potential_zonal(R, jn)
    assert (E.max() - E.min()) / abs(E.mean()) < 1e-9


def test_L1_J_reais_ausentes_nao_preenchidos():
    assert set(mo.ZONAIS_J) == {2} and "EGM2008" in mo.ZONAIS_J_ONDE_ACHAR


def test_L2_albedo_cap_vs_subsat_e_modelo_invalido():
    ths = np.linspace(0.0, 2 * math.pi, 37)[:-1]
    sub = np.array([mo.radiator_env(t, 58.37416, ALT, **Z93_EOL, caso_ambiente="legado_sp8067")["q_alb"] for t in ths])
    cap = np.array([mo.radiator_env(t, 58.37416, ALT, **Z93_EOL, caso_ambiente="legado_sp8067", albedo_model="cap")["q_alb"] for t in ths])
    assert abs(cap.mean() / sub.mean() - 1.0) < 0.03 and abs(cap.max() / sub.max() - 1.0) < 0.05   # +0.6% / -1.6% medido
    with pytest.raises(ValueError):
        mo.radiator_env(0.0, 58.4, ALT, **Z93_EOL, albedo_model="xyz")


def test_L5_sensibilidade_ao_tempo_desprezivel():
    st = mo.sensibilidade_tempo(_utc(2026, 6, 21), 18.0, ALT, shifts_s=(0.0, 70.0), n=20000, periodo="kepler")
    assert abs(st[1]["ecl_s"] - st[0]["ecl_s"]) < 0.05 and abs(st[1]["beta_deg"] - st[0]["beta_deg"]) < 1e-3   # 2e-4 s e 2.5e-6 deg medidos


def test_ambientes_todos_conferidos_contra_o_pdf():
    assert all(not a["conferir"] for a in mo.AMBIENTES.values())
