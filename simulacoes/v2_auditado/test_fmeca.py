"""test_fmeca.py -- Testes da Fase 5 (cenarios FMECA, neutralidade e criterios)."""
import pytest
import contrato_parametros as cp
import marco5_tems as m5
import cenarios_fmeca as cf


def test_fmeca_neutralidade_sem_eventos():
    # FMECA_BASE com fault_events=[] e r_bus_mohm=0.0 deve bater com PROJETO_1P0 em malha fechada (curta)
    c_ref = dict(cp.PROJETO_1P0)
    c_fm = dict(cp.FMECA_BASE, r_bus_mohm=0.0, fault_events=[])
    r0 = m5.run_closed_loop({"contrato": c_ref, "ctrl": "R", "seed": 2000, "t_end": 300.0})
    r1 = m5.run_closed_loop({"contrato": c_fm, "ctrl": "R", "seed": 2000, "t_end": 300.0, "fault_events": []})
    assert r0["tj_max_C"] == pytest.approx(r1["tj_max_C"], abs=1e-9)
    assert r0["soc_min"] == pytest.approx(r1["soc_min"], abs=1e-9)


def test_fmeca_f5_rbus():
    r = cf.run_fmeca("F5", seeds=(2000,), n_orb=1)
    res = r["runs"][0]["res"]
    assert res["p_bus_loss_max_W"] > 0.0
    assert res["soc_min"] >= 0.70 - 1e-3


def test_fmeca_f3_radiador():
    r = cf.run_fmeca("F3", seeds=(2000,), n_orb=1)
    res = r["runs"][0]["res"]
    assert res["tj_max_C"] <= 80.0


def test_fmeca_f10_pv():
    r = cf.run_fmeca("F10", seeds=(2000,), n_orb=1)
    res = r["runs"][0]["res"]
    assert res["soc_min"] >= 0.70 - 1e-3


def test_fmeca_f7_stuck_tj_camada_sensor():
    c_t, b_t, s_t, e_t = m5.apply_fault_events(400.0, cp.FMECA_BASE, {"fault_events": cf.CENARIOS_FMECA["F7"]["events"]})
    assert c_t is None and b_t is None and e_t is None
    assert s_t["stuck_tj"] == 350.0


def test_exportar_markdown():
    r5 = cf.run_fmeca("F5", seeds=(2000,), n_orb=1)
    md = cf.exportar_fmeca_markdown([r5])
    assert "| F5 |" in md
