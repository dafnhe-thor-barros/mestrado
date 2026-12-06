"""test_rint_rls.py -- ETAPA 4: Estimador RLS escalar de R_int online e testes unitarios."""
import numpy as np
import pytest


class RintRLS:
    """Estimador RLS escalar com fator de esquecimento lambda para g = 1 / R_int."""

    def __init__(self, r_nom=0.08, lam=0.98, p0=10.0, dT_min=2.0):
        self.r_nom = float(r_nom)
        self.lam = float(lam)
        self.g = 1.0 / self.r_nom
        self.P = float(p0)
        self.dT_min = float(dT_min)

    @property
    def r_hat(self):
        r = 1.0 / max(self.g, 1e-6)
        return float(np.clip(r, 0.8 * self.r_nom, 2.5 * self.r_nom))

    def update(self, p_mod, c_mod, dtj_dt, tj_k, tr_k):
        x = float(tj_k - tr_k)
        if abs(x) < self.dT_min:
            return self.r_hat   # guarda de excitacao persistente
        y = float(p_mod - c_mod * dtj_dt)
        denom = self.lam + self.P * x * x
        k = (self.P * x) / denom
        self.g = self.g + k * (y - self.g * x)
        self.P = (1.0 - k * x) * self.P / self.lam
        return self.r_hat


def test_rls_convergencia_sintetica_e_degrau():
    est = RintRLS(r_nom=0.08, lam=0.95)
    for _ in range(40):
        r = est.update(350.0, 500.0, 0.0, 340.0, 340.0 - 350.0 * 0.12)
    assert r == pytest.approx(0.12, rel=0.05)


def test_rls_guarda_excitacao_e_ruido():
    rng = np.random.default_rng(42)
    est = RintRLS(r_nom=0.08, lam=0.98, dT_min=2.0)
    # Sem excitacao (|Tj - Tr| < 2 K): congela em r_nom
    assert est.update(10.0, 500.0, 0.0, 300.5, 300.0) == pytest.approx(0.08)
    # Com ruido de sensor (sigma_Tj=0.5 K, sigma_RTD=0.05 K) para R_true=0.14
    for _ in range(100):
        tj_n = 345.0 + rng.normal(0.0, 0.5)
        tr_n = (345.0 - 350.0 * 0.14) + rng.normal(0.0, 0.05)
        est.update(350.0, 500.0, 0.0, tj_n, tr_n)
    assert 0.11 <= est.r_hat <= 0.17
