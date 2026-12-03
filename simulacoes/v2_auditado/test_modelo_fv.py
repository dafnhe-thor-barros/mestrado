"""test_modelo_fv.py -- testes pytest do modelo_fv (Marco 2a), revisao do Modulo #3 (01/12/2026).
Rodar:  pytest -q test_modelo_fv.py
Verificacao = codigo implementa a equacao e reproduz os datasheets lidos; NAO e validacao experimental.
[REGRESSAO-CONTRATO]: fixa os valores do LaTeX/contrato (27.073 celulas; 161,49 m2; 179,43 m2; 309,62 W/m2). Quebra se o padrao mudar.
"""
import math
import numpy as np
import pytest
import modelo_fv as fv

try:
    import contrato_parametros as cp
except Exception:                      # pragma: no cover
    cp = None
try:
    import modelo_orbital as mo
except Exception:                      # pragma: no cover
    mo = None


# ---------- regressao do contrato / LaTeX ----------
def test_regressao_contrato_latex():
    d = fv.size_array()
    assert d["n_cells"] == 27073
    assert abs(d["A_cells_m2"] - 161.49) < 0.01
    assert abs(d["A_panel_m2"] - 179.43) < 0.01
    assert abs(d["p_cell_util_W_m2"] - 309.62) < 0.01
    assert d["celula"] == "XTJ_29p5" and d["formulacao"] == "datasheet_pmp"
    assert not d["extrapolado_T"]


def test_potencia_entregue_cobre_o_requisito():
    d = fv.size_array()
    p = d["n_cells"] * fv.CELL_DESIGN_CM2 * 1e-4 * d["p_cell_util_W_m2"]
    assert 50000.0 <= p < 50002.0                       # 50.001,25 W medido em 01/12/2026


def test_irradiancia_de_projeto_afelio():
    assert abs(fv.G_DESIGN - 1316.6305713201705) < 1e-9
    assert abs(fv.R_AU_APH - 1.01671) < 1e-12 and abs(fv.R_AU_PER - 0.98329) < 1e-12


def test_sigma_stefan_boltzmann():
    assert abs(fv.SIGMA / 5.670374419e-8 - 1.0) < 1e-8


# ---------- XTJ 29,5% contra o datasheet ----------
def test_xtj_eficiencia_de_referencia():
    assert abs(fv.cell_mpp(28.0, fv.G_REF)["eff"] - fv.EFF_MP) < 0.002          # 29,54% medido


def test_xtj_fill_factor_e_carga():
    assert abs(fv.JMP * fv.VMP / (fv.JSC * fv.VOC) - fv.CFF) < 0.01
    assert abs(17.14e-3 * 2.310 * 1e4 / fv.G_REF - fv.EFF_LOAD) < 0.002


def test_xtj_limite_1e14_vale_095():
    r = fv.cell_mpp(28.0, fv.G_REF, 1e14)["pmp_W_m2"] / fv.cell_mpp(28.0, fv.G_REF, 0.0)["pmp_W_m2"]
    assert abs(r - 0.95) < 1e-9


def test_monotonia_temperatura_e_fluencia():
    p = [fv.cell_mpp(t, fv.G_DESIGN, fv.FLUENCE_EOL)["pmp_W_m2"] for t in np.arange(15.0, 90.0, 5.0)]
    assert all(p[i + 1] < p[i] for i in range(len(p) - 1))
    q = [fv.cell_mpp(65.0, fv.G_DESIGN, f)["pmp_W_m2"] for f in (1e14, 2e14, 5e14, 1e15)]
    assert all(q[i + 1] < q[i] for i in range(len(q) - 1))


def test_linearidade_da_area_com_potencia():
    assert abs(fv.size_array(p_req_w=1e5)["A_cells_m2"] / fv.size_array()["A_cells_m2"] - 2.0) < 1e-12


def test_dominio_de_fluencia_xtj():
    with pytest.raises(ValueError):
        fv.cell_mpp(65.0, fv.G_DESIGN, 5e13)
    with pytest.raises(ValueError):
        fv.cell_mpp(65.0, fv.G_DESIGN, 2e15)


# ---------- sensibilidades medidas em 01/12/2026 ----------
@pytest.mark.parametrize("kw,lo,hi", [
    (dict(uv=0.0), -5.3, -5.1), (dict(uv=0.10), 5.2, 5.5), (dict(f_other=0.97), 3.0, 3.2),
    (dict(T_c=45.0), -5.2, -4.9), (dict(T_c=85.0), 5.6, 5.9),
    (dict(fluence=1e14), -3.1, -2.8), (dict(fluence=5e14), 2.2, 2.4),
    (dict(pointing_deg=2.0), 0.05, 0.07),
])
def test_sensibilidade_oat_em_area_de_celulas(kw, lo, hi):
    base = fv.size_array()["A_cells_m2"]
    d = 100.0 * (fv.size_array(**kw)["A_cells_m2"] / base - 1.0)
    assert lo < d < hi, d


def test_85C_sinaliza_extrapolacao_da_faixa_do_datasheet_xtj():
    assert fv.size_array(T_c=85.0)["extrapolado_T"] is True
    assert fv.size_array(T_c=65.0)["extrapolado_T"] is False


def test_rastreamento_de_1_eixo_cos_beta():
    assert abs(fv.fator_incidencia_1_eixo(58.37416) - 0.5245) < 1e-3
    a2 = fv.size_array()["A_cells_m2"]
    a1 = fv.size_array(pointing_deg=58.37416)["A_cells_m2"]
    assert abs(a1 / a2 - 1.0 / fv.fator_incidencia_1_eixo(58.37416)) < 1e-9       # +90,7% medido


def test_padrao_da_atitude_declarado():
    assert fv.POINTING_DEG == 0.0 and "2 graus de liberdade" in fv.ATITUDE_HIPOTESE


# ---------- F-01: formulacao consistente ----------
def test_f01_formulacao_consistente_aumenta_a_area_em_1_a_3_por_cento():
    a0 = fv.size_array(formulacao="datasheet_pmp")["A_cells_m2"]
    a1 = fv.size_array(formulacao="consistente")["A_cells_m2"]
    assert 1.0 < 100.0 * (a1 / a0 - 1.0) < 2.0                                    # +1,40% medido
    assert fv.size_array(formulacao="consistente")["n_cells"] == 27453


def test_f01_padrao_nao_muda():
    assert fv.size_array()["n_cells"] == fv.size_array(formulacao="datasheet_pmp")["n_cells"]


def test_formulacao_invalida():
    with pytest.raises(ValueError):
        fv.cell_mpp(65.0, fv.G_DESIGN, 1e14, formulacao="x")


# ---------- XTJ Prime ----------
@pytest.mark.parametrize("nome", ["XTJ_PRIME_US", "XTJ_PRIME_ECSS"])
def test_prime_retencao_1e14_vale_094(nome):
    r = fv.cell_mpp(28.0, 1353.0, 1e14, nome)["pmp_W_m2"] / fv.cell_mpp(28.0, 1353.0, 0.0, nome)["pmp_W_m2"]
    assert abs(r - 0.94) < 1e-9


def test_prime_inconsistencia_jmp_vmp_vs_eficiencia_declarada():
    """Jmp x Vmp / G = 31,12% contra 30,7% declarado (+1,37%). Registrada, nao corrigida."""
    e = 17.5e-3 * 2.406 * 1e4 / 1353.0
    assert abs(e - 0.3112) < 5e-4 and 1.0 < 100.0 * (e / 0.307 - 1.0) < 1.7


def test_prime_dominio_e_area_dado_ausente():
    with pytest.raises(ValueError):
        fv.cell_mpp(65.0, fv.G_DESIGN, 5e13, "XTJ_PRIME_US")
    assert fv.CELULAS["XTJ_PRIME_US"]["area_cm2"] is None                          # [DADO AUSENTE]
    assert fv.size_array(celula="XTJ_PRIME_US", fluence=2.5e14)["cell_cm2"] == fv.CELL_DESIGN_CM2


def test_prime_area_menor_que_xtj_no_mesmo_criterio():
    a = fv.size_array(celula="XTJ_PRIME_US", fluence=2.5e14, formulacao="consistente")["A_cells_m2"]
    b = fv.size_array(celula="XTJ_29p5", fluence=2.5e14, formulacao="consistente")["A_cells_m2"]
    assert 0.94 < a / b < 0.97                                                    # -4,2% medido


# ---------- AZUR 3G30 ----------
@pytest.mark.parametrize("nome,bol,eol", [("AZUR_3G30C_CELL", 0.293, 0.277), ("AZUR_3G30A_CIC", 0.290, 0.274)])
def test_azur_eficiencia_contra_datasheet_1367(nome, bol, eol):
    """Datasheet DB 00010892-01: 29,3 / 27,7 % (celula) e 29,0 / 27,4 % (CIC) a 1367 W/m2, 28 C, BOL e 2,5E14."""
    assert abs(fv.cell_mpp(28.0, 1367.0, 0.0, nome)["eff"] - bol) < 1e-3
    assert abs(fv.cell_mpp(28.0, 1367.0, 2.5e14, nome)["eff"] - eol) < 1e-3


def test_azur_so_aceita_formulacao_consistente():
    with pytest.raises(ValueError):
        fv.cell_mpp(65.0, fv.G_DESIGN, 1e14, "AZUR_3G30C_CELL", "datasheet_pmp")


def test_azur_dominio_e_numeros_de_celulas():
    with pytest.raises(ValueError):
        fv.cell_mpp(65.0, fv.G_DESIGN, 5e15, "AZUR_3G30C_CELL")
    assert fv.size_array(celula="AZUR_3G30C_CELL")["n_cells"] == 26512            # 60,35 cm2 medido
    d = fv.size_array(celula="AZUR_3G30A_CIC")
    assert d["n_cells"] == 26776 and abs(d["A_montagem_m2"] - 26776 * 61.46e-4) < 1e-9


def test_azur_emitancia_dado_ausente_exige_argumento():
    with pytest.raises(ValueError, match="DADO AUSENTE"):
        fv.t_eq_c(fv.G_DESIGN, 2.5e14, 0.5, celula="AZUR_3G30C_CELL")
    t, r = fv.t_eq_c(fv.G_DESIGN, 2.5e14, 0.5, celula="AZUR_3G30C_CELL", eps_front=0.85)
    assert abs(r) < 1e-6 and 20.0 < t < 90.0


def test_celula_inexistente():
    with pytest.raises(ValueError, match="desconhecida"):
        fv.cell_mpp(65.0, fv.G_DESIGN, 1e14, "ZTJ")                                # SolAero ZTJ descartada


# ---------- termico ----------
@pytest.mark.parametrize("eb,lo,hi", [(0.30, 65.0, 66.3), (0.50, 50.5, 51.7), (0.85, 31.0, 31.8)])
def test_t_equilibrio_xtj(eb, lo, hi):
    t, r = fv.t_eq_c(fv.G_DESIGN, fv.FLUENCE_EOL, eb)
    assert abs(r) < 1e-6 and lo < t < hi


# ---------- interface com o Marco 2b ----------
def test_pv_power_w_consistente_com_size_array():
    d = fv.size_array()
    p = fv.pv_power_w(d["A_cells_m2"], fv.T_ARRAY_HOT, fv.G_DESIGN)
    assert abs(p - 50000.0) < 1e-6
    assert fv.pv_power_w(d["A_cells_m2"], fv.T_ARRAY_HOT, fv.G_DESIGN, sunlit_fraction=0.0) == 0.0
    assert abs(fv.pv_power_w(d["A_cells_m2"], fv.T_ARRAY_HOT, fv.G_DESIGN, sunlit_fraction=0.5) - 25000.0) < 1e-6


# ---------- consistencia com contrato e modulo orbital ----------
@pytest.mark.skipif(cp is None, reason="contrato_parametros nao importavel")
def test_p_req_igual_a_p_pv_do_contrato():
    assert fv.verifica_consistencia_fv(cp.PROJETO_1P0) == []
    assert fv.verifica_consistencia_fv({"p_pv": 49000.0}) != []


@pytest.mark.skipif(mo is None, reason="modelo_orbital nao importavel")
def test_s_nom_igual_ao_modulo_orbital():
    assert fv.verifica_consistencia_fv(None, mo) == []


# ---------- autotestes e reprodutibilidade ----------
def test_selftests_internos_passam():
    res, _ = fv.run_selftests()
    assert all(v == "PASS" for v in res.values()), {k: v for k, v in res.items() if v != "PASS"}
    assert len(res) == 18


def test_reprodutibilidade():
    assert fv.size_array() == fv.size_array()
