"""test_auditoria_marco4.py -- testes pytest do auditoria_marco4_robusta (v2), Modulo #9 (02/12/2026). Arquivo NOVO.
Rodar:  pytest -q test_auditoria_marco4.py
STATUS DE EXECUCAO: este arquivo NAO foi executado pelo assistente. O sandbox nao tem PyTorch e recusa __file__, entao as funcoes puras do modulo foram verificadas numa COPIA
do modulo (com __file__ trocado por "." e um bloco de checks no fim), com 33 checks: 33/33 OK depois de duas correcoes (o caso dist_dois_eixos tinha um valor de teste errado, e
compara_relatorios imprimia o caminho com um ponto sobrando; a segunda correcao foi aplicada no modulo real e a copia foi reverificada). Os checks da copia NAO sao os testes deste arquivo:
este arquivo tem mais asserts (por exemplo o formato exato das diferencas em compara_relatorios). Ficaram SEM execucao: main(), _figura(), benchmarks, rc2/rc3 e janelas_orbita.
Os testes que dependem de PyTorch, do checkpoint v2c.pt ou do modelo_termico sao pulados se o recurso faltar.
Valores 'medidos em 02/12/2026' vieram de scripts do assistente em NumPy/SciPy (modelo_termico revisado), nao da PINN.
"""
import json
import math
import os
import types

import numpy as np
import pytest

import auditoria_marco4_robusta as am

# dominio v2c replicado aqui (para os testes puros nao exigirem torch); a igualdade com modelo_pinn.DOMINIOS["v2c"] e testada mais abaixo
RNG_V = {"f": (300.0, 1410.0), "q_abs": (90.0, 145.0), "q_rest": (800.0, 7500.0), "tr0": (265.0, 330.0), "dtip": (0.0, 15.0)}
LO_V = [300.0, 90.0, 800.0, 280.0, 265.0, 0.0]
HI_V = [1410.0, 145.0, 7500.0, 360.0, 330.0, 15.0]
DOM = {"RNG_": RNG_V, "DJR": (5.0, 40.0), "LO": LO_V, "HI": HI_V}
DOM_A = {"RNG_": dict(RNG_V, q_abs=(80.0, 180.0)), "DJR": (5.0, 40.0), "LO": [300.0, 80.0, 800.0, 280.0, 265.0, 0.0], "HI": [1410.0, 180.0, 7500.0, 360.0, 330.0, 15.0]}
Q0 = (1353.752, 135.2, 5552.0, 351.0, 321.0, 6.0)


def _com_q(q):
    return (Q0[0], q, Q0[2], Q0[3], Q0[4], Q0[5])


# ---------------------------------------------------------------- distancia a caixa de treino
@pytest.mark.parametrize("q,d", [(135.2, 0.0), (88.4, 1.6 / 55.0), (151.1, 6.1 / 55.0), (156.2, 11.2 / 55.0), (159.6, 14.6 / 55.0), (174.5, 29.5 / 55.0)])
def test_distancia_por_q_abs_no_dominio_v2c(q, d):
    assert abs(am.box_distance(_com_q(q), DOM) - d) < 1e-12


def test_distancia_dominio_ampliado():
    for q in (156.2, 174.5, 88.4, 180.0, 80.0):
        assert am.box_distance(_com_q(q), DOM_A) == 0.0
    assert abs(am.box_distance(_com_q(181.0), DOM_A) - 1.0 / 100.0) < 1e-12


def test_distancia_combina_eixos_por_norma_l2():
    c = (Q0[0], 156.2, Q0[2], 323.0, 321.0, Q0[5])                      # q_abs excede 11,2; T_j0 - T_raiz0 = 2 K (abaixo de 5)
    assert abs(am.box_distance(c, DOM) - math.sqrt((11.2 / 55.0) ** 2 + (3.0 / 35.0) ** 2)) < 1e-12


def test_distancia_do_caso_R04_do_eval_do_modulo_8():
    c = am.R04_EVAL_MODULO8["caso"]
    d = am.box_distance(c, DOM)
    assert abs(d - (5.0 - (318.058 - 315.973)) / 35.0) < 1e-12 and 0.083 < d < 0.084
    assert d <= 0.15                                                       # faixa em que o contrato usa M_PRED_K sem alargamento (A VERIFICAR no Modulo #10)
    assert am.R04_EVAL_MODULO8["tj_peak_err_C"] < -1.09                    # subestima o pico por mais que M_PRED_K = 1,09 K (dado do usuario, eval do Modulo #8)


def test_box_distance_v2_e_alias_do_dominio_padrao():
    mp = pytest.importorskip("modelo_pinn")
    for c in (Q0, am.R04_EVAL_MODULO8["caso"], _com_q(174.5)):
        assert am.box_distance_v2(c) == am.box_distance(c, mp.DOMINIOS["v2c"])
    assert mp.DOMINIOS["v2c"]["RNG_"] == RNG_V and tuple(mp.DOMINIOS["v2c"]["DJR"]) == (5.0, 40.0)
    assert [float(x) for x in mp.DOMINIOS["v2c"]["LO"]] == LO_V and [float(x) for x in mp.DOMINIOS["v2c"]["HI"]] == HI_V


# ---------------------------------------------------------------- amostragem (reproduz a auditoria anterior)
def _old_in(n, seed):
    from scipy.stats.qmc import LatinHypercube
    out = []
    for row in LatinHypercube(d=6, seed=seed).random(n):
        f = RNG_V["f"][0] + row[0] * (RNG_V["f"][1] - RNG_V["f"][0])
        qa = RNG_V["q_abs"][0] + row[1] * (RNG_V["q_abs"][1] - RNG_V["q_abs"][0])
        qr = RNG_V["q_rest"][0] + row[2] * (RNG_V["q_rest"][1] - RNG_V["q_rest"][0])
        djr = 5.0 + row[3] * (40.0 - 5.0)
        tr0 = RNG_V["tr0"][0] + row[4] * (RNG_V["tr0"][1] - RNG_V["tr0"][0])
        dtip = RNG_V["dtip"][0] + row[5] * (RNG_V["dtip"][1] - RNG_V["dtip"][0])
        out.append((float(f), float(qa), float(qr), float(tr0 + djr), float(tr0), float(dtip)))
    return out


def _old_ood(n, seed):
    from scipy.stats.qmc import LatinHypercube
    lo, hi = np.array(LO_V), np.array(HI_V)
    cases = []
    for row in LatinHypercube(d=6, seed=seed).random(n):
        c = tuple(float(x) for x in (lo + row * (hi - lo)))
        if am.box_distance(c, DOM) > 0.0:
            cases.append(c)
    n_lhs = len(cases)
    rng = np.random.default_rng(seed + 1)
    while len(cases) < n:
        c = tuple(float(x) for x in (lo + rng.random(6) * (hi - lo)))
        if am.box_distance(c, DOM) > 0.0:
            cases.append(c)
    return cases[:n], n_lhs


def test_amostra_no_dominio_igual_ao_original_e_toda_dentro():
    pytest.importorskip("scipy.stats.qmc")
    c = am.sample_lhs_in_domain(300, 42, DOM)
    assert c == _old_in(300, 42) and all(am.box_distance(x, DOM) == 0.0 for x in c)
    assert am.sample_lhs_in_domain(300, 42, DOM) == c and am.sample_lhs_in_domain(300, 43, DOM) != c


def test_ood_misto_igual_ao_original_e_composicao():
    pytest.importorskip("scipy.stats.qmc")
    cases, n_lhs = am._sample_ood(200, 99, DOM, "misto")
    ref, ref_lhs = _old_ood(200, 99)
    assert cases == ref and n_lhs == ref_lhs and 0 < n_lhs < 200                    # 114 LHS + 86 sorteio uniforme medido em 02/12/2026 (depende da versao do SciPy)
    assert all(am.box_distance(x, DOM) > 0.0 for x in cases) and am.sample_lhs_ood(200, 99, DOM) == cases


def test_ood_extrapola_so_em_delta_Tjr_e_nas_demais_dimensoes_fica_na_caixa():
    pytest.importorskip("scipy.stats.qmc")
    cases = am.sample_lhs_ood(200, 99, DOM)
    for c in cases:
        assert RNG_V["f"][0] <= c[0] <= RNG_V["f"][1] and RNG_V["q_abs"][0] <= c[1] <= RNG_V["q_abs"][1] and RNG_V["q_rest"][0] <= c[2] <= RNG_V["q_rest"][1]
        assert RNG_V["tr0"][0] <= c[4] <= RNG_V["tr0"][1] and RNG_V["dtip"][0] <= c[5] <= RNG_V["dtip"][1]
        assert not (5.0 <= c[3] - c[4] <= 40.0)


def test_ood_lhs_rejeicao_e_opt_in():
    pytest.importorskip("scipy.stats.qmc")
    cr, n_lhs = am._sample_ood(200, 99, DOM, "lhs_rejeicao")
    assert len(cr) == 200 and n_lhs == 200 and all(am.box_distance(x, DOM) > 0.0 for x in cr)
    assert cr != am._sample_ood(200, 99, DOM, "misto")[0]
    with pytest.raises(ValueError):
        am._sample_ood(10, 1, DOM, "lhs_puro")


# ---------------------------------------------------------------- solvers de referencia
def test_valida_solver():
    assert am.valida_solver(80, 2.0) == 150 and am.valida_solver(160, 1.0) == 300 and am.valida_solver(40, 5) == 60
    for bad in ((True, 2.0), (80.0, 2.0), (1, 2.0), (80, True), (80, 0.0), (80, -1.0), (80, 7.0), (80, float("nan"))):
        with pytest.raises(ValueError):
            am.valida_solver(*bad)


def test_parse_solvers_e_rotulos():
    assert am.parse_solvers("40:5,40:10") == [("N40_dt5", 40, 5.0), ("N40_dt10", 40, 10.0)] and am.parse_solvers("") == []
    assert am.label_solver(80, 2.0) == "N80_dt2" and am.label_solver(160, 1.0) == "N160_dt1"
    for bad in ("40", "40:7", "1:5", "a:b"):
        with pytest.raises(ValueError):
            am.parse_solvers(bad)


def test_max_dtj_e_erro_solver():
    Yq = np.array([[300.0, 0.0], [301.0, 0.0], [302.0, 0.0]])
    Yr = np.array([[300.0, 0.0], [300.5, 0.0], [301.0, 0.0], [301.5, 0.0], [302.2, 0.0]])
    assert abs(am.max_dtj(Yq, 2.0, Yr, 1.0) - 0.2) < 1e-12
    with pytest.raises(ValueError):
        am.max_dtj(Yq, 1.5, Yr, 1.0)
    e = am.erro_solver([(1,), (2,)], lambda c, N, dt: np.array([[300.0 + c[0] * (0.1 if N == 160 else 0.2) * k * dt, 0.0] for k in range(int(round(300.0 / dt)) + 1)]), 80, 2.0)
    assert e["n_casos"] == 2 and e["N_ref"] == 160 and e["max_dTj_K"] > 0.0


def test_solver_de_referencia_N80_dt2_proximo_do_N160_dt1():
    """Medido em 02/12/2026 (6 casos, modelo_termico, NumPy): N80/dt2 0,015 K; N40/dt5 0,080 K; N40/dt10 0,208 K contra N160/dt1. Aqui: so a ordem e a meta de 0,5 K."""
    mt = pytest.importorskip("modelo_termico")
    mp = pytest.importorskip("modelo_pinn")

    def solver_fn(c, N, dt):
        return mp.solver_window(c, mp.A_PL, N=N, dt=dt)[1]
    cases = [(1353.752, 135.2, 5551.99, 351.0, 321.0, 6.0), (508.07, 99.3, 1510.72, 351.0, 321.0, 6.0), (1000.0, 120.0, 4000.0, 330.0, 310.0, 8.0)]
    e80, e40a, e40b = (am.erro_solver(cases, solver_fn, N, dt)["max_dTj_K"] for N, dt in ((80, 2.0), (40, 5.0), (40, 10.0)))
    assert e80 < e40a < e40b and e80 < 0.05 and e40a < 0.2 and e40b < 0.5 and mt is not None


# ---------------------------------------------------------------- margem, contrato, metricas
ROWS = [{"dist": 0.0, "tj_peak_err_C": -1.0866, "tj_max_abs_C": 1.0, "tj_rms_K": 0.3, "tj_final_err_C": -0.2, "pico_em_t0": True},
        {"dist": 0.0833, "tj_peak_err_C": -1.1097, "tj_max_abs_C": 1.11, "tj_rms_K": 0.3, "tj_final_err_C": 0.1, "pico_em_t0": False},
        {"dist": 0.30, "tj_peak_err_C": -2.0, "tj_max_abs_C": 2.0, "tj_rms_K": 0.5, "tj_final_err_C": 0.4, "pico_em_t0": False},
        {"dist": 0.60, "tj_peak_err_C": 3.0, "tj_max_abs_C": 5.0, "tj_rms_K": 1.0, "tj_final_err_C": -1.0, "pico_em_t0": True}]


def test_cobertura_da_margem_com_o_caso_R04():
    cm = am.cobertura_margem(ROWS, 1.09, 0.15)
    assert cm["n_casos"] == 2 and cm["n_dentro_dominio"] == 1 and cm["n_fora_perto"] == 1 and cm["n_excedem_margem"] == 1
    assert abs(cm["excesso_max_K"] - (1.1097 - 1.09)) < 1e-9 and cm["pior_subestimacao_C"] == -1.1097
    assert am.cobertura_margem([{"dist": 0.5, "tj_peak_err_C": 0.0}], 1.09)["n_casos"] == 0


def test_ceil2():
    assert am._ceil2(-1.08662) == 1.09 and am._ceil2(-0.3246) == 0.33 and am._ceil2(-1.09) == 1.09 and am._ceil2(-0.33) == 0.33
    assert am._ceil2(-1.1097) == 1.11 and am._ceil2(0.0) == 0.0


def test_verifica_contrato_vs_auditoria():
    rep = {"pinn_in_domain_LHS300": {"pico_Tj_pior_subestimacao_C": -1.08662}, "rc3_in_domain_LHS300": {"pico_Tj_pior_subestimacao_C": -0.3246}}
    ok = types.SimpleNamespace(M_PRED_K=1.09, M_PRED_K_RC3=0.33, OOD_CORTES=(0.15, 0.35))
    assert am.verifica_contrato_vs_auditoria(rep, ok) == []
    ruim = types.SimpleNamespace(M_PRED_K=1.00, M_PRED_K_RC3=0.33, OOD_CORTES=(0.10, 0.35))
    v = am.verifica_contrato_vs_auditoria(rep, ruim)
    assert len(v) == 2 and v[0].startswith("M_PRED_K") and v[1].startswith("OOD_CORTES")
    assert am.verifica_contrato_vs_auditoria(rep, None) == ["contrato_parametros ausente"] and len(am.verifica_contrato_vs_auditoria(rep, types.SimpleNamespace())) == 2


def test_contrato_real_bate_com_o_json_de_referencia_se_existir():
    cp = pytest.importorskip("contrato_parametros")
    ref = os.path.join(os.path.dirname(os.path.abspath(am.__file__)), am.JSON_PADRAO)
    if not os.path.exists(ref):
        pytest.skip("JSON de referencia ausente")
    with open(ref, encoding="utf-8") as fh:
        rep = json.load(fh)
    assert am.verifica_contrato_vs_auditoria(rep, cp) == []                         # M_PRED_K = 1,09 e M_PRED_K_RC3 = 0,33 (conferido a mao em 02/12/2026)
    assert rep["pinn_in_domain_LHS300"]["n"] == 300 and rep["pinn_ood_LHS200"]["n"] == 200


def test_metricas_resumos_e_curva():
    me = am.metricas_extra(ROWS)
    assert me["n"] == 4 and me["frac_pico_em_t0"] == 0.5 and me["erro_final_Tj_pior_subestimacao_C"] == -1.0 and me["erro_final_Tj_max_abs_C"] == 1.0
    cv = am.curva_ood(ROWS)
    assert [x["n"] for x in cv] == [1, 1, 1, 1] and cv[0]["faixa"] == "d=0 (in-domain)" and cv[3]["pior_C"] == 5.0
    sp = am.summarize_pinn(ROWS)
    assert sp["n"] == 4 and sp["n_le_0p5C"] == 0 and sp["pico_Tj_pior_subestimacao_C"] == -2.0
    rr = [{"rc3_max_abs_C": 0.1, "rc3_peak_err_C": -0.3}, {"rc3_max_abs_C": 0.7, "rc3_peak_err_C": 0.1}]
    assert am.summarize_rc(rr, "rc3_max_abs_C", "rc3_peak_err_C")["frac_le_0p5C"] == 0.5


# ---------------------------------------------------------------- comparacao de relatorios e saidas
def test_compara_relatorios():
    ref = {"a": 1.0, "b": {"c": [1.0, 2.0], "tempo_auditoria_s": 9.0}, "speedup_vs_N80_dt2": 96.0}
    assert am.compara_relatorios({"a": 1.0 + 1e-9, "b": {"c": [1.0, 2.0], "tempo_auditoria_s": 1.0}, "speedup_vs_N80_dt2": 50.0, "chave_nova": 5}, ref) == []
    d = am.compara_relatorios({"a": 1.1, "b": {"c": [1.0, 2.5]}}, ref)
    assert d == ["a: 1.1 != 1.0", "b.c[1]: 2.5 != 2.0"], d
    assert am.compara_relatorios({"b": {"c": [1.0]}}, ref) != [] and am.compara_relatorios({}, {"z": 1.0}) == ["z: ausente no relatorio novo"]
    assert am.compara_relatorios({"a": True}, {"a": 1.0}) != [] and am.compara_relatorios([1], {"a": 1}) == ["raiz: tipo diferente"]


def test_verifica_saidas_nao_sobrescreve_sem_permissao(tmp_path):
    j, f = str(tmp_path / "s.json"), str(tmp_path / "f.png")
    am.verifica_saidas(j, f, False, False)                                           # nada existe: ok
    open(j, "w").write("{}")
    with pytest.raises(FileExistsError):
        am.verifica_saidas(j, f, False, False)
    am.verifica_saidas(j, f, True, False)                                            # --sobrescrever
    open(f, "w").write("x")
    with pytest.raises(FileExistsError):
        am.verifica_saidas(str(tmp_path / "outro.json"), f, False, False)            # a figura ja existe
    am.verifica_saidas(str(tmp_path / "outro.json"), f, False, True)                 # --sem-figura ignora a figura


def test_argumentos_padrao_usam_a_referencia_fina_160_1():
    a = am._parse([])
    assert (a.ood_amostragem, a.ref_N, a.ref_dt, a.n_in, a.n_ood, a.seed_in, a.seed_ood) == ("misto", 160, 1.0, 300, 200, 42, 99)
    assert a.janelas_orbita is False and a.sobrescrever is False and a.sem_figura is False and a.dominio == "auto" and a.solver_extra == ""
    assert am._parse(["--ood-amostragem", "lhs_rejeicao", "--ref-N", "160", "--ref-dt", "1"]).ref_dt == 1.0
    with pytest.raises(SystemExit):
        am._parse(["--ood-amostragem", "lhs_puro"])


# ---------------------------------------------------------------- RC2/RC3 (exige torch + modelo_termico)
def test_rc3_no_dominio_fica_dentro_de_0p5C():
    mp = pytest.importorskip("modelo_pinn")
    pytest.importorskip("scipy.integrate")
    ph = mp.Phys()
    t_eval = np.linspace(0.0, mp.W_S, 151)
    for c in am.sample_lhs_in_domain(8, 42, mp.DOMINIOS["v2c"]):
        ref = mp.solver_window(c, mp.A_PL, N=80, dt=2.0)[1][:, 0]
        assert np.abs(am.rc3_window(c, ph, t_eval) - ref).max() < 0.5, c            # JSON de referencia: pior 0,409 C em 300 casos; medido em 100 casos meus: 0,405
        assert np.isfinite(am.rc2_window(c, ph, t_eval)).all()


# ---------------------------------------------------------------- A-01: janelas da orbita (nao executado pelo assistente)
def test_resumo_das_janelas():
    jr = [{"classe": "sol", "cong_max_abs_K": 0.1, "cong_final_err_K": 0.1, "cong_pico_err_K": 0.0, "pinn_max_abs_C": 0.3, "pinn_final_err_C": 0.2, "pinn_pico_err_C": -0.1},
          {"classe": "cruza", "cong_max_abs_K": 3.0, "cong_final_err_K": 3.0, "cong_pico_err_K": 0.0, "pinn_max_abs_C": 3.2, "pinn_final_err_C": 3.1, "pinn_pico_err_C": -0.2},
          {"classe": "cruza", "cong_max_abs_K": 1.0, "cong_final_err_K": -2.0, "cong_pico_err_K": -0.3, "pinn_max_abs_C": 2.0, "pinn_final_err_C": -1.5, "pinn_pico_err_C": -0.4}]
    r = am.resumo_janelas(jr)
    assert r["sol"]["n"] == 1 and r["eclipse"]["n"] == 0 and r["cruza"]["n"] == 2 and r["cruza"]["congelado_max_abs_pior_K"] == 3.0
    assert r["cruza"]["congelado_final_err_min_max_K"] == [-2.0, 3.0] and r["cruza"]["pinn_pico_pior_subestimacao_C"] == -0.4


def test_janelas_orbita_com_o_modelo_termico():
    """Medido em 02/12/2026 por um script INDEPENDENTE do assistente (mesma logica, ambiente legado, N = 40, passo 5 s): 47 janelas = 35 sol + 6 eclipse + 6 cruzam;
    erro de congelar a forcante: sol mediana 0,08 e pior 0,17 K; eclipse 0,00 K; cruzam mediana 1,65 e pior 3,08 K. A funcao janelas_orbita NAO foi executada pelo assistente:
    se este teste falhar, o defeito pode estar na funcao. predict falso devolve T_j0 constante (so exercita a estrutura)."""
    mt = pytest.importorskip("modelo_termico")
    r = am.janelas_orbita(lambda c6, tau: np.full(len(tau), c6[3]), mt, passo_s=120.0, n_orb=4, dt=5.0)
    s = r["resumo"]
    assert r["n_janelas"] == 47 and (s["sol"]["n"], s["eclipse"]["n"], s["cruza"]["n"]) == (35, 6, 6)
    assert s["sol"]["congelado_max_abs_pior_K"] < 0.3 and s["eclipse"]["congelado_max_abs_pior_K"] < 0.05
    assert 2.5 < s["cruza"]["congelado_max_abs_pior_K"] < 3.7 and 1.2 < s["cruza"]["congelado_max_abs_mediana_K"] < 2.2
    assert abs(r["a_pl_m2"] - 49.89754) < 2e-4
    for bad in (dict(n_orb=1), dict(passo_s=0.0), dict(passo_s=6000.0), dict(dt=7.0)):
        with pytest.raises(ValueError):
            am.janelas_orbita(lambda c6, tau: np.zeros(len(tau)), mt, **bad)


# ---------------------------------------------------------------- integracao (exige torch, v2c.pt e contrato; nao executada pelo assistente)
def test_main_curto_grava_json_com_proveniencia_e_nao_sobrescreve(tmp_path):
    pytest.importorskip("torch")
    pytest.importorskip("scipy.stats.qmc")
    ck = os.path.join(os.path.dirname(os.path.abspath(am.__file__)), "v2c.pt")
    if not os.path.exists(ck):
        pytest.skip("v2c.pt ausente")
    saida = str(tmp_path / "s.json")
    args = ["--ckpt", ck, "--saida", saida, "--sem-figura", "--n-in", "4", "--n-ood", "4", "--n-ref-solver", "2", "--solver-extra", "40:5"]
    rep = am.main(args)
    for k in ("proveniencia", "ood_composicao", "metricas_extra", "erro_solver_referencia", "solver_extra", "benchmark_rc_cpu_ms", "speedup_rc3_vs_pinn", "verificacao_contrato",
              "pinn_in_domain_LHS300", "pinn_ood_LHS200", "rc3_in_domain_LHS300", "curva_ood_por_distancia", "speedup_vs_N160_dt1"):
        assert k in rep, k
    assert rep["versao_auditoria"] == am.VERSAO_AUDITORIA and rep["pinn_in_domain_LHS300"]["n"] == 4 and isinstance(rep["verificacao_contrato"], list)
    assert os.path.exists(saida) and json.load(open(saida, encoding="utf-8"))["versao_auditoria"] == am.VERSAO_AUDITORIA
    with pytest.raises(SystemExit):
        am.main(args)                                                                # segunda vez: recusa sobrescrever


def test_reproduz_o_json_de_referencia_com_os_padroes():
    """Roda a auditoria COMPLETA (300 + 200 casos, varios minutos) e compara com o JSON atual. Exige a variavel de ambiente M9_FULL=1."""
    if os.environ.get("M9_FULL") != "1":
        pytest.skip("defina M9_FULL=1 para rodar a auditoria completa")
    pytest.importorskip("torch")
    pasta = os.path.dirname(os.path.abspath(am.__file__))
    ref = os.path.join(pasta, am.JSON_PADRAO)
    if not (os.path.exists(ref) and os.path.exists(os.path.join(pasta, "v2c.pt"))):
        pytest.skip("JSON de referencia ou v2c.pt ausente")
    rep = am.main(["--saida", os.path.join(pasta, "saida_m9_v2_teste.json"), "--sem-figura", "--comparar-com", ref, "--sobrescrever"])
    assert rep["comparacao_com_referencia"]["diferencas"] == [], rep["comparacao_com_referencia"]["diferencas"]


def test_referencia_antiga_80_2_continua_acessivel_por_argumento():
    a = am._parse(["--ref-N", "80", "--ref-dt", "2.0"])
    assert (a.ref_N, a.ref_dt) == (80, 2.0)
