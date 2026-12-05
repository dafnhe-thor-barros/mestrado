"""test_constelacao.py -- Testes da constelacao 20+2 nos e fisica do OISL."""
import pytest
import modelo_constelacao as mc


def test_oisl_pointing_loss():
    assert mc.pointing_loss_db(0.0, 0.0) == 0.0
    l1 = mc.pointing_loss_db(5.0, 0.0, beam_divergence_urad=20.0)
    l2 = mc.pointing_loss_db(10.0, 0.0, beam_divergence_urad=20.0)
    assert l2 > l1 > 0.0


def test_oisl_atmospheric_loss():
    assert mc.atmospheric_loss_db(90.0) == 0.0
    assert mc.atmospheric_loss_db(30.0) == pytest.approx(0.6, rel=1e-6)


def test_oisl_handover_and_energy_per_bit():
    th = mc.handover_time_s(100.0, 5.0, distance_km=2000.0)
    assert th > 1000.0
    epb = mc.oisl_energy_per_bit_J(100e9, 2000.0, 440.0)
    assert epb == pytest.approx(4.4e-9, rel=1e-6)


def test_constellation_fault_mitigation_spare():
    net = mc.OISLNetwork()
    mit = mc.constellation_fault_mitigation(2, net.nodes)
    assert mit["activated_spare"] == 20
    assert mit["n_available_nodes"] == 21
