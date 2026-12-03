"""test_modelo_pinn.py -- testes pytest do modelo_pinn (Marco 4), revisao do Modulo #8 (02/12/2026). Arquivo NOVO: reune os 14 testes que estavam embutidos
em modelo_pinn.py (sem alteracao de logica) e acrescenta os de dominio (P-01), metadados/verificacao de checkpoint (P-02), dt_obs (P-04), ordem de calculo da
impressao digital (P-05) e consistencia com o contrato.
Rodar:  pytest -q test_modelo_pinn.py     (exige PyTorch; sem ele o arquivo inteiro e pulado)
STATUS DE EXECUCAO: NENHUM destes testes foi executado pelo assistente (o sandbox nao tem PyTorch). Os valores de _verifica_ckpt, _valida_obs, in_domain e das faixas dos
dominios foram conferidos numa replica em texto das funcoes puras (sem torch), nao no modulo real. As tolerancias dos 14 testes herdados sao as do autor
(o proprio arquivo original diz que algumas foram escolhidas sem calibracao por execucao).
"""
import math
import types
import warnings

import numpy as np
import pytest

torch = pytest.importorskip("torch")
import modelo_pinn as mp                      # noqa: E402
import modelo_termico as mt                   # noqa: E402

try:
    import contrato_parametros as cp
except Exception:                             # pragma: no cover
    cp = None

SHA = "A" * 64


# ================= os 14 testes herdados (logica inalterada; prefixo mp.) =================
def test_p_torch_igual_numpy():
    f = torch.linspace(300.0, 1410.0, 25, dtype=torch.float64)
    for tj in (40.0, 80.0, 100.0):
        a = mp.p_mod_t(f, torch.full_like(f, tj)).numpy()
        b = np.array([mt.ia_p(float(x), tj)[0] for x in f])
        assert np.max(np.abs(a - b) / b) < 1e-9


def test_ic_inclinacao_nula_na_ponta():
    xi = torch.ones(5, 1, dtype=torch.float64, requires_grad=True)
    P = torch.tensor([[1000.0, 120.0, 4000.0, 330.0, 310.0, 8.0]], dtype=torch.float64).repeat(5, 1)
    assert float(mp.grad(mp.ic_T(xi, P), xi).abs().max()) < 1e-12


def test_amostragem_de_treino_respeita_faixas_e_correlacao():
    P = mp.sample_P(2000, torch.Generator().manual_seed(0))
    d = P[:, 3] - P[:, 4]
    assert float(d.min()) >= mp.DJR[0] - 1e-4 and float(d.max()) <= mp.DJR[1] + 1e-4
    for c, k in ((0, "f"), (1, "q_abs"), (2, "q_rest"), (4, "tr0"), (5, "dtip")):
        assert float(P[:, c].min()) >= mp.RNG_[k][0] - 1e-4 and float(P[:, c].max()) <= mp.RNG_[k][1] + 1e-4
    assert mp.make_batch(4, torch.Generator().manual_seed(1), sampling="indep")["P"].shape == (4, 6)


def test_residuo_pde_esta_em_kelvin_equivalente():
    ph = mp.Phys()
    q = ph.es * (320.0 ** 4 - ph.ts ** 4) + ph.h * 2.0
    P = torch.tensor([[1000.0, q, 4000.0, 330.0, 310.0, 8.0]], dtype=torch.float64).repeat(7, 1)
    xi, tau = torch.rand(7, 1, dtype=torch.float64), torch.rand(7, 1, dtype=torch.float64)

    def field(x, t, p):
        return torch.zeros_like(x) + 320.0 + 0.0 * t + 0.0 * x ** 2
    r = mp.res_pde(field, ph, xi, tau, P)
    assert float((r + 2.0).abs().max()) < 1e-6          # radiacao em excesso de 2 K-equivalente -> residuo = -2


def test_residuo_continuo_em_perfil_estacionario_do_solver():
    # tolerancias escolhidas pelo autor (nao calibradas por execucao): diagnostico, nao prova.
    ph, case = mp.Phys(), (1353.752, 135.2, 5551.99)
    y = mt.Plant(mp.A_PL, {"n_nodes": 160}, mt.static_drive(*case)).steady()
    assert y is not None
    c = np.polynomial.polynomial.polyfit(np.linspace(0.0, 1.0, 161), y[1:] - mp.T_REF, 12)
    tj_s = float(y[0])

    def field(xi, tau, P):
        out = torch.zeros_like(xi) + mp.T_REF
        for k, ck in enumerate(c):
            out = out + float(ck) * xi ** k
        return out + 0.0 * tau

    def tjf(tau, P):
        return torch.zeros_like(tau) + tj_s + 0.0 * tau
    g, n = torch.Generator().manual_seed(5), 200
    P = torch.tensor([case[0], case[1], case[2], 0.0, 0.0, 0.0], dtype=torch.float64).repeat(n, 1)
    xi = (0.02 + 0.96 * torch.rand(n, 1, generator=g)).double()
    tau = torch.rand(n, 1, generator=g).double()
    r_root, r_mod = mp.res_root_mod(field, tjf, ph, tau, P)
    assert float(mp.res_pde(field, ph, xi, tau, P).abs().max()) < 0.75
    assert float(mp.res_tip(field, ph, tau, P).abs().max()) < 0.5
    assert float(r_root.abs().max()) < 5.9 and float(r_mod.abs().max()) < 0.32


def test_solver_window_conserva_energia():
    ph, case = mp.Phys(), (1353.752, 135.2, 5551.99, 351.0, 321.0, 6.0)
    t, Y = mp.solver_window(case, N=80)
    assert abs(mp.energy_resid(ph, case, t, Y[:, 0], Y[:, 1:])) < 1e-5


def test_forward_formas_e_finitude():
    m, P = mp.PINN(), mp.sample_P(7, torch.Generator().manual_seed(1))
    xi, ta = torch.rand(7, 1), torch.rand(7, 1)
    assert m.field(xi, ta, P).shape == (7, 1) and m.tj(ta, P).shape == (7, 1)
    assert bool(torch.isfinite(m.field(xi, ta, P)).all()) and bool(torch.isfinite(m.tj(ta, P)).all())
    z = torch.zeros(7, 1)
    assert float((m.field(xi, z, P) - mp.ic_T(xi, P)).abs().max()) < 1e-5 and float((m.tj(z, P) - P[:, 3:4]).abs().max()) < 1e-5   # hard_ic


def test_perdas_finitas_e_gradientes():
    m, ph = mp.PINN(width=16, depth=2), mp.Phys()
    parts = mp.losses(m, ph, 8, torch.Generator().manual_seed(2), nint=8, nbc=4, nic=4)
    assert all(bool(torch.isfinite(x)) for x in parts)
    mp.total(parts).backward()
    assert all(bool(torch.isfinite(p.grad).all()) for p in m.parameters() if p.grad is not None)


def test_treino_curto_reduz_perda():
    _, hist = mp.train(epochs=150, ns=16, seed=3, out=None, log_every=75)
    assert hist[-1]["loss"] < hist[0]["loss"]


def test_reprodutibilidade_semente():
    a, _ = mp.train(epochs=3, ns=8, seed=7, out=None, log_every=100)
    b, _ = mp.train(epochs=3, ns=8, seed=7, out=None, log_every=100)
    assert all(torch.allclose(x, y, atol=1e-7) for x, y in zip(a.parameters(), b.parameters()))


def test_lbfgs_nao_aumenta_a_perda():
    torch.manual_seed(0)
    m, ph = mp.PINN(width=16, depth=2), mp.Phys()
    fixed = mp.make_batch(8, torch.Generator().manual_seed(4), nint=8, nbc=4, nic=4)
    before = mp.total(mp.losses_from_batch(m, ph, fixed)).item()
    h = mp.lbfgs_phase(m, ph, fixed, 2, log_every=1)
    assert h[-1]["loss"] <= before + 1e-9, (before, h[-1]["loss"])


def test_pipeline_de_avaliacao_roda():
    r = mp.compare(mp.PINN(width=16, depth=2), (1000.0, 120.0, 4000.0, 330.0, 310.0, 8.0), mp.Phys(), N=40)
    assert all(math.isfinite(float(v)) for v in r.values())


def test_estimador_recupera_dtip_com_modelo_direto_conhecido():
    class Fake:
        def tj(self, tau, P):
            return P[:, 3:4] + tau * (2.0 - 0.1 * P[:, 5:6])

        def field(self, xi, tau, P):
            return P[:, 4:5] - tau * 0.4 * P[:, 5:6]
    taus = np.linspace(0.0, 0.2, 16)
    tj_obs = 330.0 + taus * (2.0 - 0.1 * 6.0)
    tr_obs = 310.0 - taus * 0.4 * 6.0
    est = mp.estimate_dtip(Fake(), (1000.0, 120.0, 4000.0, 330.0, 310.0), taus, tj_obs, tr_obs, grid=np.linspace(0.0, 15.0, 31))
    assert abs(est["dtip"] - 6.0) < 1e-9 and abs(est["tj_end_K"] - (330.0 + (2.0 - 0.6))) < 1e-4, est


def test_latencia_cpu_menor_que_5ms():
    lat = mp.measure_latency(mp.PINN(), n=300)          # depende do hardware (limite do autor)
    assert lat["mean_ms"] < 5.0 and lat["p99_ms"] < 5.0, lat


# ================= P-01: dominios =================
def test_dominio_padrao_v2c_e_identico_ao_da_v2():
    d = mp.DOMINIOS["v2c"]
    assert d["RNG_"] is mp.RNG_ and d["LO"] is mp.LO and d["HI"] is mp.HI and d["DJR"] is mp.DJR
    assert mp.RNG_ == {"f": (300.0, 1410.0), "q_abs": (90.0, 145.0), "q_rest": (800.0, 7500.0), "tr0": (265.0, 330.0), "dtip": (0.0, 15.0)} and mp.DJR == (5.0, 40.0)
    assert mp.LO.tolist() == [300.0, 90.0, 800.0, 280.0, 265.0, 0.0] and mp.HI.tolist() == [1410.0, 145.0, 7500.0, 360.0, 330.0, 15.0]
    assert mp.PINN().dominio == "v2c" and torch.equal(mp.PINN().lo, mp.LO) and torch.equal(mp.PINN().hi, mp.HI)


def test_dominio_ampliado_so_muda_q_abs():
    a, b = mp.DOMINIOS["ampliado"], mp.DOMINIOS["v2c"]
    assert a["RNG_"]["q_abs"] == (80.0, 180.0) and a["DJR"] == b["DJR"]
    for k in ("f", "q_rest", "tr0", "dtip"):
        assert a["RNG_"][k] == b["RNG_"][k]
    assert a["LO"][1] == 80.0 and a["HI"][1] == 180.0 and [float(x) for i, x in enumerate(a["LO"]) if i != 1] == [float(x) for i, x in enumerate(b["LO"]) if i != 1]


def test_dominio_normalizacao_coerente_com_as_faixas():
    assert mp.verifica_consistencia_pinn() == []


def test_sample_P_v2c_reproduz_a_v2_e_ampliado_estende_q_abs():
    a = mp.sample_P(64, torch.Generator().manual_seed(11))
    b = mp.sample_P(64, torch.Generator().manual_seed(11), "v2c")
    assert torch.equal(a, b)
    P = mp.sample_P(4000, torch.Generator().manual_seed(12), "ampliado")
    assert float(P[:, 1].min()) >= 80.0 - 1e-4 and float(P[:, 1].max()) <= 180.0 + 1e-4
    assert float(P[:, 1].max()) > 150.0 and float(P[:, 1].min()) < 88.0            # cobre alem de [90, 145]


@pytest.mark.parametrize("case,v2c,amp", [((1353.752, 156.2, 5552.0, 351.0, 321.0, 6.0), False, True),    # pico de sol do ambiente de projeto (Modulo #2)
                                          ((508.07, 88.4, 1510.72, 351.0, 321.0, 6.0), False, True),      # eclipse da media em alta inclinacao
                                          ((1353.752, 174.5, 5552.0, 351.0, 321.0, 6.0), False, True),    # caso de 16 s
                                          ((1353.752, 181.0, 5552.0, 351.0, 321.0, 6.0), False, False),   # acima do ampliado
                                          ((1353.752, 120.0, 5552.0, 351.0, 300.0, 6.0), False, False),   # T_j0 - T_raiz0 = 51 K > 40 K
                                          ((1353.752, 135.2, 5551.99, 351.0, 321.0, 6.0), True, True)])
def test_in_domain_por_dominio(case, v2c, amp):
    assert mp.in_domain(case) is v2c and mp.in_domain(case, "v2c") is v2c and mp.in_domain(case, "ampliado") is amp


def test_dominio_invalido():
    for bad in (lambda: mp.in_domain((1, 2, 3, 4, 5, 6), "x"), lambda: mp.sample_P(2, torch.Generator(), "x"), lambda: mp.PINN(dominio="x")):
        with pytest.raises(ValueError):
            bad()


def test_pinn_ampliada_normaliza_q_abs_no_intervalo():
    m = mp.PINN(dominio="ampliado")
    assert float(m.lo[1]) == 80.0 and float(m.hi[1]) == 180.0
    for q in (80.0, 180.0):
        P = torch.tensor([[1000.0, q, 4000.0, 330.0, 310.0, 8.0]])
        assert abs(float(mp.norm_p(P, m.lo, m.hi)[0, 1]) - (-1.0 if q == 80.0 else 1.0)) < 1e-6


def test_treino_curto_no_dominio_ampliado_roda():
    m, hist = mp.train(epochs=3, ns=4, seed=1, out=None, log_every=1, dominio="ampliado")
    assert m.dominio == "ampliado" and math.isfinite(hist[-1]["loss"])


# ================= P-02: checkpoint =================
def _grava_antigo(path, **extra):
    m = mp.PINN(width=8, depth=2)
    ck = {"state": m.state_dict(), "width": 8, "depth": 2, "hard_ic": True, "seed": 0, "version": 2, "hist": []}
    ck.update(extra)
    torch.save(ck, path)


def test_verifica_ckpt_funcao_pura():
    e, a = mp._verifica_ckpt({"planta_sha256": SHA, "a_pl": mp.A_PL, "w_s": 300.0}, SHA)
    assert e == [] and a == []
    e, a = mp._verifica_ckpt({}, SHA)
    assert e == [] and len(a) == 2                                           # antigo: so avisos
    assert len(mp._verifica_ckpt({"planta_sha256": "B" * 64, "a_pl": mp.A_PL}, SHA)[0]) == 1
    assert len(mp._verifica_ckpt({"planta_sha256": SHA, "a_pl": 51.0}, SHA)[0]) == 1
    assert len(mp._verifica_ckpt({"planta_sha256": SHA, "a_pl": mp.A_PL, "w_s": 600.0}, SHA)[0]) == 1
    assert mp._verifica_ckpt({"planta_sha256": SHA, "a_pl": 51.00007}, SHA, 51.00007) == ([], [])


def test_load_checkpoint_antigo_sem_metadados_carrega(tmp_path, monkeypatch):
    p = str(tmp_path / "v2c_like.pt")
    _grava_antigo(p, planta_sha256=SHA)
    monkeypatch.setattr(mp, "_planta_sha", lambda: SHA)
    m = mp.load(p)                                                           # sem verificar: nenhum aviso, nenhum erro
    assert m.dominio == "v2c" and m.meta["a_pl"] is None and m.meta["planta_sha256"] == SHA
    monkeypatch.setenv("M5_STRICT", "1")
    with pytest.warns(UserWarning):
        assert mp.load(p, verificar=True).dominio == "v2c"                   # so avisos (sem a_pl): mesmo em modo estrito nao levanta


def test_load_verificar_planta_diferente(tmp_path, monkeypatch):
    p = str(tmp_path / "x.pt")
    _grava_antigo(p, planta_sha256="B" * 64, a_pl=mp.A_PL, w_s=300.0)
    monkeypatch.setattr(mp, "_planta_sha", lambda: SHA)
    monkeypatch.delenv("M5_STRICT", raising=False)
    with pytest.warns(UserWarning, match="planta_sha256"):
        mp.load(p, verificar=True)
    monkeypatch.setenv("M5_STRICT", "1")
    with pytest.raises(RuntimeError, match="planta_sha256"):
        mp.load(p, verificar=True)
    mp.load(p)                                                               # sem verificar: sempre carrega


def test_train_grava_metadados_e_load_verifica(tmp_path, monkeypatch):
    monkeypatch.setattr(mp, "_planta_sha", lambda: SHA)
    p = str(tmp_path / "novo.pt")
    mp.train(epochs=2, ns=4, seed=2, out=p, log_every=1, dominio="ampliado")
    ck = mp._torch_load(p)
    for k in ("version", "planta_sha256", "a_pl", "w_s", "t_ref", "dtk", "dominio", "sampling", "lo", "hi", "rng", "djr", "pnames"):
        assert k in ck, k
    assert ck["version"] == 3 and ck["planta_sha256"] == SHA and ck["dominio"] == "ampliado" and ck["a_pl"] == mp.A_PL and ck["w_s"] == 300.0
    assert ck["lo"][1] == 80.0 and ck["hi"][1] == 180.0 and ck["rng"]["q_abs"] == [80.0, 180.0] and ck["pnames"] == list(mp.PNAMES)
    monkeypatch.setattr(mp, "_a_pl_contrato", lambda: mp.A_PL)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = mp.load(p, verificar=True)                                       # nenhum aviso
    assert m.dominio == "ampliado" and float(m.lo[1]) == 80.0


def test_p05_impressao_digital_e_calculada_antes_do_treino(monkeypatch, tmp_path):
    def boom():
        raise RuntimeError("contrato_parametros ausente")
    monkeypatch.setattr(mp, "_planta_sha", boom)
    with pytest.raises(RuntimeError, match="contrato_parametros ausente"):
        mp.train(epochs=10 ** 9, ns=4, out=str(tmp_path / "n.pt"))           # falha na hora: nao treina 10^9 passos
    mp.train(epochs=1, ns=4, out=None, log_every=1)                          # out=None nao exige o contrato


def test_p05_lbfgs_respeita_sampling():
    for s in ("corr", "indep"):
        m, h = mp.train(epochs=1, ns=4, seed=0, out=None, log_every=1, lbfgs_steps=1, ns_lbfgs=4, sampling=s)
        assert h[-1]["fase"] == "lbfgs" and math.isfinite(h[-1]["loss"])


# ================= P-04: dt_obs, vies =================
def test_valida_obs():
    assert mp._valida_obs(5.0, 60.0, None) == 13 and mp._valida_obs(2.0, 60.0, -1.0) == 31 and mp._valida_obs(1, 300.0, 1.0) == 301
    for bad in ((2.5, 60.0, None), (5.0, 0.0, None), (5.0, 301.0, None), (True, 60.0, None), (0.0, 60.0, None), (5.0, 60.0, 0.5)):
        with pytest.raises(ValueError):
            mp._valida_obs(*bad)


def test_estimador_usa_dt_obs_5s_por_padrao():
    assert mp.DT_OBS_DEF == 5.0 and (mp.SJ_DEF, mp.SR_DEF, mp.BJ_DEF, mp.BR_DEF) == (0.5, 0.05, 1.5, 0.25) and mp.DTIP_PRIOR == 7.5

    class Fake:
        dominio = "v2c"

        def tj(self, tau, P):
            return P[:, 3:4] + tau * (2.0 - 0.1 * P[:, 5:6])

        def field(self, xi, tau, P):
            return P[:, 4:5] - tau * 0.4 * P[:, 5:6]
    r = mp.evaluate_estimator(Fake(), ncases=2, seed=3, grid=np.linspace(0.0, 15.0, 16))
    assert r["dt_obs_s"] == 5.0 and r["n_obs"] == 13 and r["vies_sinal"] is None
    r2 = mp.evaluate_estimator(Fake(), ncases=2, seed=3, dt_obs=2.0, vies_sinal=-1.0, grid=np.linspace(0.0, 15.0, 16))
    assert r2["n_obs"] == 31 and r2["vies_sinal"] == -1.0


# ================= consistencia =================
def _stubs():
    cp_s = types.SimpleNamespace(A_PL_PROJETO=49.89754, DTIP_RANGE=(0.0, 15.0), DTIP_PRIOR=7.5,
                                 sensor_cfg=lambda nome: dict(sigma_tj=0.5, sigma_rtd=0.05, bias_tj=1.5, bias_rtd=0.25))
    mt_s = types.SimpleNamespace(IA={"f_min": 300.0, "f_nom": 1410.0}, T0K=273.15)
    return {"w_s": 300.0, "f_min": 300.0, "f_max": 1410.0}, cp_s, mt_s


def test_consistencia_com_stubs_e_deteccao():
    c, cp_s, mt_s = _stubs()
    assert mp.verifica_consistencia_pinn(c, cp_s, mt_s) == []
    assert mp.verifica_consistencia_pinn(dict(c, w_s=600.0)) != []
    assert any("A_PL" in x for x in mp.verifica_consistencia_pinn(None, types.SimpleNamespace(A_PL_PROJETO=51.0, DTIP_RANGE=(0.0, 15.0), DTIP_PRIOR=7.5, sensor_cfg=cp_s.sensor_cfg)))
    assert any("DTIP_PRIOR" in x for x in mp.verifica_consistencia_pinn(None, types.SimpleNamespace(A_PL_PROJETO=49.89754, DTIP_RANGE=(0.0, 15.0), DTIP_PRIOR=5.0, sensor_cfg=cp_s.sensor_cfg)))
    assert any("BJ_DEF" in x for x in mp.verifica_consistencia_pinn(None, types.SimpleNamespace(A_PL_PROJETO=49.89754, DTIP_RANGE=(0.0, 15.0), DTIP_PRIOR=7.5,
                                                                                               sensor_cfg=lambda n: dict(sigma_tj=0.5, sigma_rtd=0.05, bias_tj=0.5, bias_rtd=0.25))))
    assert any("ausente" in x for x in mp.verifica_consistencia_pinn(None, types.SimpleNamespace()))
    assert any("IA" in x or "ausente" in x for x in mp.verifica_consistencia_pinn(None, None, types.SimpleNamespace()))
    assert any("f_min" in x for x in mp.verifica_consistencia_pinn(None, None, types.SimpleNamespace(IA={"f_min": 200.0, "f_nom": 1410.0}, T0K=273.15)))


@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_consistencia_com_o_contrato_e_o_modulo_termico_reais():
    assert mp.verifica_consistencia_pinn(cp.PROJETO_1P0, cp, mt) == []


@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_a_pl_do_modulo_igual_ao_do_contrato_e_a_planta_atual():
    assert mp.A_PL == cp.A_PL_PROJETO and mp._a_pl_contrato() == cp.A_PL_PROJETO and mp._planta_sha() == cp.plant_fingerprint()
    assert abs(mt.design_area(mt.analytic_orbit(mt.T_ECL, mt.T_ORB, 18000.0)["P_TI_sun_sust_W"])["a_pl"] - mp.A_PL) < 2e-4         # A_PL e a area de projeto do Modulo #7 (49,89754 m2)


def test_t0k_e_a_constante_do_modulo_termico():
    assert mt.T0K == 273.15 and mp.mt.T0K == 273.15
