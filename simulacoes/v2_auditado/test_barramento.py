"""test_barramento.py -- Testes de R_bus (Fase 3) em modelo_barramento e marco5_tems.bus_step."""
import pytest
import contrato_parametros as cp
import modelo_barramento as mb
import marco5_tems as m5


def test_r_bus_ohm_helper():
    assert mb.R_BUS_MOHM == 0.0
    assert mb.r_bus_ohm() == 0.0
    assert mb.r_bus_ohm(cp.PROJETO_1P0) == 0.0
    assert mb.r_bus_ohm({"r_bus_mohm": 100.0}) == pytest.approx(0.1)


def test_bus_step_neutralidade_r_bus_zero():
    c0 = dict(cp.PROJETO_1P0)
    c_zero = dict(cp.PROJETO_1P0, r_bus_mohm=0.0)
    ecap = 26593.92
    r0 = m5.bus_step(c0, 50000.0, 35000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    rz = m5.bus_step(c_zero, 50000.0, 35000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    assert r0["p_bus_loss_W"] == 0.0
    assert rz["p_bus_loss_W"] == 0.0
    for k in ("ti", "E", "q_rest", "used_out", "curtail", "resid"):
        assert r0[k] == pytest.approx(rz[k], abs=1e-12)


def test_bus_step_r_bus_100mohm_50kw():
    # l_req ~ 47_608 W => I = l_req / 400 => P_loss = 0.1 * I^2; resid == 0.0
    c = dict(cp.PROJETO_1P0, r_bus_mohm=100.0)
    ecap = 26593.92
    pv_out_50k_bus = 50000.0 / c["eta_buck"]
    r1 = m5.bus_step(c, pv_out_50k_bus, 45000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    l_req = 45000.0 / (c["eta_dab"] * c["eta_pol"]) + c["p_aux"]
    expected_loss = 0.1 * (l_req / 400.0) ** 2
    assert r1["p_bus_loss_W"] == pytest.approx(expected_loss, rel=1e-9)
    assert abs(r1["resid"]) <= 1e-9


def test_bus_step_energy_conservation_r_bus_zero():
    c = dict(cp.PROJETO_1P0, r_bus_mohm=0.0)
    ecap = 26593.92
    for pv, pti in ((50000.0, 35000.0), (0.0, 18000.0), (0.0, 40000.0)):
        r = m5.bus_step(c, pv, pti, 5.0, 0.85 * ecap, ecap, 0.70)
        assert r["p_bus_loss_W"] == 0.0
        assert abs(r["resid"]) <= 1e-11


def test_bus_step_energy_conservation_r_bus_nonzero():
    c = dict(cp.PROJETO_1P0, r_bus_mohm=100.0)
    ecap = 26593.92
    for pv, pti, soc in ((50000.0, 35000.0, 0.85), (0.0, 18000.0, 0.85), (0.0, 40000.0, 0.7001)):
        r = m5.bus_step(c, pv, pti, 5.0, soc * ecap, ecap, 0.70)
        assert r["p_bus_loss_W"] >= 0.0
        assert abs(r["resid"]) <= 1e-10


def test_bus_step_neutrality_r_bus():
    c0 = dict(cp.PROJETO_1P0)
    cz = dict(cp.PROJETO_1P0, r_bus_mohm=0.0)
    ecap = 26593.92
    r0 = m5.bus_step(c0, 0.0, 18000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    rz = m5.bus_step(cz, 0.0, 18000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    for k in ("ti", "E", "q_rest", "used_out", "curtail", "resid", "p_bus_loss_W"):
        assert r0[k] == pytest.approx(rz[k], abs=1e-12)


def test_fmeca_neutralidade_sem_fault_events():
    c = dict(cp.PROJETO_1P0)
    c_mod, b_mod, s_mod, e_mod = m5.apply_fault_events(120.0, c, {"fault_events": []})
    assert c_mod is None and b_mod is None and s_mod is None and e_mod is None
    c_mod2, _, _, _ = m5.apply_fault_events(120.0, c, {})
    assert c_mod2 is None


def test_fmeca_evento_r_bus_mohm():
    c = dict(cp.PROJETO_1P0, r_bus_mohm=10.0)
    cfg = {
        "fault_events": [
            {"id": "rbus_x10", "t_ini": 100.0, "dur": 100.0, "rampa": 0.0,
             "alvo": "r_bus_mohm", "modo": "scale", "valor": 10.0, "camada": "planta", "ativo": True}
        ]
    }
    ecap = 26593.92
    # Antes do evento (t=50): r_bus_mohm = 10.0
    c_before, _, _, _ = m5.apply_fault_events(50.0, c, cfg)
    assert c_before is None
    r_before = m5.bus_step(c, 50000.0, 35000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    # Durante o evento (t=150): r_bus_mohm = 100.0
    c_during, _, _, _ = m5.apply_fault_events(150.0, c, cfg)
    assert c_during["r_bus_mohm"] == pytest.approx(100.0)
    r_during = m5.bus_step(c_during, 50000.0, 35000.0, 5.0, 0.85 * ecap, ecap, 0.70)
    assert r_during["p_bus_loss_W"] == pytest.approx(10.0 * r_before["p_bus_loss_W"], rel=1e-6)


def test_fmeca_evento_albedo_q_abs():
    p_true = m5._merge(m5.plant_par(cp.PROJETO_1P0))
    cfg = {
        "fault_events": [
            {"id": "alb_x12", "t_ini": 50.0, "dur": 100.0, "rampa": 0.0,
             "alvo": "albedo", "modo": "scale", "valor": 1.2, "camada": "planta", "ativo": True}
        ]
    }
    q0 = m5.env_q_abs(100.0, p_true)
    c_t, _, _, _ = m5.apply_fault_events(100.0, cp.PROJETO_1P0, cfg, p_true=p_true)
    assert c_t["albedo"] == pytest.approx(1.2 * p_true["albedo"])
    p_step = dict(p_true, albedo=c_t["albedo"])
    q1 = m5.env_q_abs(100.0, p_step)
    assert q1 > q0


def test_fase7_bus_step_dynamic_and_middlebrook():
    from modelo_barramento import bus_step_dynamic
    from modelo_conversor import middlebrook_margin
    mb_ok = middlebrook_margin(1e-4, 5e-3, 0.01, 40000.0, 400.0, 6.0)
    assert mb_ok["estavel"] is True
    assert mb_ok["margin_dB"] > 6.0
    d_reg = bus_step_dynamic(400.0, 100.0, 45000.0, 0.0, 38000.0, 1000.0, 5.0, converter_mode="regulated")
    d_mppt = bus_step_dynamic(400.0, 100.0, 45000.0, 0.0, 38000.0, 1000.0, 5.0, converter_mode="mppt")
    assert 320.0 <= d_reg["v_bus"] <= 460.0
    assert 320.0 <= d_mppt["v_bus"] <= 460.0
    assert d_reg["middlebrook_estavel"] is True


def test_fase7_pinn_deepxde_interface_and_accuracy(tmp_path):
    import numpy as np
    from modelo_pinn_deepxde import PINNDeepXDE
    rng = np.random.default_rng(0)
    X = rng.uniform(-1.0, 1.0, size=(120, 6)).astype(np.float32)
    y = np.column_stack([2.0 * X[:, 0] - 0.5 * X[:, 1], 0.8 * X[:, 2] + 0.3 * X[:, 3]]).astype(np.float32)
    m = PINNDeepXDE(in_dim=6, out_dim=2, hidden=32, depth=2, seed=42)
    info = m.fit(X, y, epochs=300, lr=1e-2)
    pred = m.predict(X)
    rel_err = float(np.linalg.norm(pred - y) / np.linalg.norm(y))
    assert rel_err <= 0.05
    p = tmp_path / "pinn_dxde.pt"
    m.save(p)
    m2 = PINNDeepXDE.load(p)
    assert np.allclose(pred, m2.predict(X), atol=1e-5)
