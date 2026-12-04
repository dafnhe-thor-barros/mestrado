"""test_modulo11.py -- testes do Modulo #11 (sintonia_reativo.py v8, marco5_orbitas.py, janela_pue.py). NAO substitui test_janela_pue.py (continua valido).
Rodar na pasta dos tres arquivos:  pytest -q test_modulo11.py
Os testes de janela_pue sao Python puro + numpy. Os de sintonia_reativo e do wrapper trocam run_scenario por uma funcao sintetica (sem simulacao, sem torch em execucao),
mas importam marco5_tems / contrato_parametros do repositorio; sem eles, esses testes sao pulados (importorskip).
"""
import importlib
import json
import math
import sys

import numpy as np
import pytest

import janela_pue as jp


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# series sinteticas
# ----------------------------------------------------------------------------------------------------------------------------------------------------
def _serie(n_orb=5, T=100.0, passo=1.0, t0k=273.15):
    """Serie com passo fixo: soc = 1 - t/1000; f = 500 MHz; p_ti = 3600 W (=> 100 Wh por orbita de 100 s); pv_used = 7200 W; T_j = 50 C + t/10."""
    t = np.arange(1.0, n_orb * T / passo + 1.0) * passo
    return {"t": t.tolist(), "h": [passo] * len(t), "tj": (t0k + 50.0 + t / 10.0).tolist(), "soc": (1.0 - t / 1000.0).tolist(),
            "f": [500.0] * len(t), "p_ti": [3600.0] * len(t), "pv_used": [7200.0] * len(t)}


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# janela_pue
# ----------------------------------------------------------------------------------------------------------------------------------------------------
def test_por_orbita_valores_e_fronteira():
    o = jp.por_orbita(_serie(3), 100.0, 1000.0, 1.0, 3)
    assert o["orb_ti_Wh"] == pytest.approx([100.0] * 3)
    assert o["orb_pv_Wh"] == pytest.approx([200.0] * 3)
    assert o["orb_tops"] == pytest.approx([0.5] * 3)
    assert o["orb_soc_end"] == pytest.approx([0.9, 0.8, 0.7])      # t = 100, 200, 300 pertencem a orbita que TERMINA neles
    assert o["orb_tj_max_C"] == pytest.approx([60.0, 70.0, 80.0])


def test_por_orbita_sem_pv_nao_cria_chave():
    s = _serie(2)
    s.pop("pv_used")
    assert "orb_pv_Wh" not in jp.por_orbita(s, 100.0, 1000.0, 1.0, 2)


def test_rel_ponta():
    soc, ti = [0.9, 0.8, 0.7], [100.0] * 3
    assert jp.rel_ponta(soc, ti, 1000.0, 1, 2) == pytest.approx(1.0)
    assert jp.rel_ponta(soc, ti, 1000.0, 2, 3) == pytest.approx(1.0)
    assert jp.rel_ponta(soc, ti, 1000.0, 3, 3) is None      # n < k+1
    assert jp.rel_ponta(soc, [0.0] * 3, 1000.0, 1, 2) is None


def test_avalia_run_contagem_e_horizonte_curto():
    r = {"orb_soc_end": [0.95, 0.9, 0.9, 0.9, 0.9], "orb_ti_Wh": [100.0] * 5, "ecap_Wh": 1000.0}
    a = jp.avalia_run(r, 1)
    assert a["n_tot"] == 4 and a["n_pass"] == 3 and a["final_ok"] is True and a["max_rel"] == pytest.approx(0.5)
    c = jp.avalia_run(r, 9)       # k=9 exige n >= 10
    assert c["n_tot"] == 0 and c["final"] is None and c["final_ok"] is None
    assert jp.avalia_run({}, 1) is None


def test_pue_ponta_e_avalia_pue():
    assert jp.pue_ponta([200.0] * 3, [100.0] * 3, 2, 3) == pytest.approx(2.0)
    assert jp.pue_ponta([200.0] * 3, [100.0] * 3, 3, 3) is None
    assert jp.avalia_pue({"orb_pv_Wh": [200.0] * 4, "orb_ti_Wh": [100.0] * 4}, 3) == pytest.approx(2.0)
    assert jp.avalia_pue({"orb_ti_Wh": [100.0] * 4}, 3) is None      # resultado anterior ao Modulo #11


def test_confere_last3_cruza_com_summarize():
    r = {"series": _serie(5), "ecap_Wh": 1000.0}
    jp.enriquece(r, 100.0, 1000.0, 1.0, 5)
    # referencia na definicao do summarize.janela(3): |soc(fim) - soc(fim da orbita 2)| * ecap / E_TI(orbitas 3..5) = |0.5-0.8|*1000/300 = 1.0 ; PUE = 600/300 = 2
    r["dE_over_ti_last3"], r["pue_last3"] = 1.0, 2.0
    c = jp.confere_last3(r)
    assert c["ok"] is True and c["dif"] < 1e-6 and c["pue_dif"] < 1e-6
    r["dE_over_ti_last3"] = 1.5
    assert jp.confere_last3(r)["ok"] is False
    assert jp.confere_last3({"orb_soc_end": [0.9, 0.8], "orb_ti_Wh": [1.0, 1.0], "ecap_Wh": 1.0, "dE_over_ti_last3": 0.1}) is None      # menos de 4 orbitas


def test_deriva_tj_e_criterio_opcional():
    r = {"orb_tj_max_C": [60.0, 70.0, 80.0, 80.2, 80.3]}
    assert jp.deriva_tj_ponta(r["orb_tj_max_C"], 1, 2) == pytest.approx(10.0)
    assert jp.deriva_tj_ponta(r["orb_tj_max_C"], 1, 1) is None
    a = jp.avalia_run_tj(r, 1, 0.5)
    assert a["n_tot"] == 4 and a["n_pass"] == 2 and a["final_ok"] is True and a["max_deriva_K"] == pytest.approx(10.0)
    assert jp.avalia_run_tj({}, 1, 0.5) is None
    for ruim in (None, 0.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            jp.avalia_run_tj(r, 1, ruim)


def test_resume_agrega_por_controlador():
    ok = {"ctrl": "TEMS_RC3", "cenario": "nominal", "sensor": "ideal", "orb_soc_end": [0.9, 0.9, 0.9], "orb_ti_Wh": [100.0] * 3, "ecap_Wh": 1000.0}
    sem = {"ctrl": "TEMS_RC3", "cenario": "nominal", "sensor": "ideal"}
    s = jp.resume([ok, sem], 1)
    e = s["por_ctrl"]["TEMS_RC3"]
    assert e["n_exec"] == 2 and e["sem_orb"] == 1 and e["final_ok"] == 1 and e["final_tot"] == 1
    assert jp.linha_csv("TEMS_RC3", e).startswith("TEMS_RC3,2,1,0,")


def test_tb_igual_ao_do_marco5_tems():
    m = pytest.importorskip("marco5_tems")
    assert jp.TB == m._TB


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# sintonia_reativo (v8) com run_scenario sintetico
# ----------------------------------------------------------------------------------------------------------------------------------------------------
@pytest.fixture
def sr():
    return pytest.importorskip("sintonia_reativo")


def _fake_run_scenario(calls):
    """Viavel se margem >= 1 K com norb < 10 e margem >= 2 K com norb >= 10; vazao cai 0,05 por K de margem; T_j cresce levemente com kp (desempate)."""
    def fake(sc, ctrl, seed, n_orb=3, sensor="ideal", cfg_over=None, **qkw):
        calls.append(int(n_orb))
        mg, kp = cfg_over["r_margin"], cfg_over["r_kp"]
        viol = 0.0 if mg >= (2.0 if n_orb >= 10 else 1.0) else 1.0
        return {"viol_int_Ks": viol, "t_above_80_s": 10.0 * viol, "t_soc_below_min_s": 0.0, "soc_min": 0.5, "tops_frac_last": 0.9 - 0.05 * mg,
                "tj_max_C": 79.0 + 0.001 * kp, "tj_max_last_C": 79.0, "dE_bess_last_Wh": 1.0, "energy_resid_rel": 0.0}
    return fake


def _linha(kp, ki, mg, viavel, tops, tj):
    return {"kp": kp, "ki": ki, "margem": mg, "viavel": viavel, "tops_last_medio": tops, "tj_max_pior_C": tj}


def test_escolhe_prefere_viavel_e_desempata_por_tj(sr):
    linhas = [_linha(2, 0.1, 0.0, False, 0.99, 79.0), _linha(5, 0.5, 1.0, True, 0.80, 79.5), _linha(20, 0.5, 2.0, True, 0.80, 79.0), _linha(60, 0.5, 3.0, True, 0.70, 78.0)]
    best, av = sr.escolhe(linhas)
    assert (best["kp"], best["margem"]) == (20, 2.0)      # mesma vazao -> menor T_j maximo; o inviavel de maior vazao e ignorado
    assert isinstance(av, list)


def test_escolhe_sem_viavel(sr):
    best, av = sr.escolhe([_linha(2, 0.1, 0.0, False, 0.9, 80.5)])
    assert best is None and len(av) == 1


def test_sintoniza_sem_verificacao_mantem_formato(sr, monkeypatch):
    calls = []
    monkeypatch.setattr(sr, "run_scenario", _fake_run_scenario(calls))
    out = sr.sintoniza(["ideal"], ["none"], [1, 2], 6, sr.GRADE)
    e = next(iter(out["sensores"].values()))
    assert e["viavel"] is True and e["margem"] == 1.0 and e["kp"] == min(sr.GRADE["kp"]) and e["ki"] == min(sr.GRADE["ki"])
    assert "verificacao_norb" not in e
    assert any("kp" in a for a in e["avisos"]) and not any(a.startswith("melhor margem") for a in e["avisos"])      # kp e ki na borda da grade; margem no interior
    assert out["avisos_globais"] == []      # norb = 6 >= 4
    assert set(calls) == {6}
    assert len(e["grade_completa"]) == len(sr.GRADE["kp"]) * len(sr.GRADE["ki"]) * len(sr.GRADE["margem"])


def test_norb_curto_gera_aviso_global(sr, monkeypatch):
    monkeypatch.setattr(sr, "run_scenario", _fake_run_scenario([]))
    out = sr.sintoniza(["ideal"], ["none"], [1], 3, sr.GRADE_QUICK)
    assert len(out["avisos_globais"]) == 1 and "norb=3" in out["avisos_globais"][0]


def test_verificacao_norb_detecta_perda_de_viabilidade(sr, monkeypatch):
    calls = []
    monkeypatch.setattr(sr, "run_scenario", _fake_run_scenario(calls))
    out = sr.sintoniza(["ideal"], ["none"], [1, 2], 3, sr.GRADE_QUICK, norb_verif=10)
    e = next(iter(out["sensores"].values()))
    assert e["viavel"] is True and e["margem"] == 1.0      # a ESCOLHA nao mudou
    v = e["verificacao_norb"]
    assert v["norb_verif"] == 10 and v["viavel"] is False and v["viol_int_pior_Ks"] == 1.0
    assert abs(v["delta_tops_vs_sintonia"]) < 1e-12
    assert any("NAO e viavel" in a for a in e["avisos"])
    assert calls.count(10) == 2 * 2      # so o ponto escolhido: 2 cenarios x 2 sementes


def test_verificacao_norb_ponto_que_continua_viavel(sr, monkeypatch):
    monkeypatch.setattr(sr, "run_scenario", _fake_run_scenario([]))
    out = sr.sintoniza(["ideal"], ["none"], [1], 3, sr.GRADE_QUICK, norb_verif=4)      # 4 < 10: o ponto escolhido continua viavel
    e = next(iter(out["sensores"].values()))
    assert e["verificacao_norb"]["viavel"] is True and not any("NAO e viavel" in a for a in e["avisos"])


def test_sintoniza_inviavel(sr, monkeypatch):
    def sempre_viola(sc, ctrl, seed, n_orb=3, sensor="ideal", cfg_over=None, **qkw):
        r = _fake_run_scenario([])(sc, ctrl, seed, n_orb, sensor, cfg_over)
        r["viol_int_Ks"] = 1.0
        return r
    monkeypatch.setattr(sr, "run_scenario", sempre_viola)
    out = sr.sintoniza(["ideal"], ["none"], [1], 6, sr.GRADE_QUICK, norb_verif=10)
    e = next(iter(out["sensores"].values()))
    assert e["viavel"] is False and "verificacao_norb" not in e and "kp" not in e


def test_json_com_proveniencia_e_compativel_com_valida_sintonia(sr, monkeypatch, tmp_path):
    m = pytest.importorskip("marco5_tems")
    monkeypatch.setattr(sr, "run_scenario", _fake_run_scenario([]))
    p = tmp_path / "sint.json"
    res = sr.main(["--sensors", "ideal", "--quick", "--seeds-cal", "1", "2", "--norb", "6", "--norb-verif", "20", "--out", str(p)])
    t = json.loads(p.read_text(encoding="utf-8"))
    pv = t["proveniencia"]
    assert t["versao_sintonia"] == sr.VERSAO_SINTONIA == pv["versao_sintonia"] == 9
    assert pv["norb"] == 6 and pv["norb_verif"] == 20 and pv["quick"] is True and pv["seeds_cal"] == [1, 2]
    assert isinstance(pv["script_sha256"], str) and len(pv["script_sha256"]) == 64
    assert pv["data_utc"].endswith("+00:00")
    assert res["contrato_sha256"] == t["contrato_sha256"]
    # o consumidor existente (marco5_tems.valida_sintonia) ignora as chaves novas e continua aceitando o JSON
    over = m.valida_sintonia(t, str(p), [9], "ideal", "none")
    assert over["r_margin"] == 1.0 and set(over) == {"r_kp", "r_ki", "r_margin"}
    with pytest.raises(RuntimeError):
        m.valida_sintonia(t, str(p), [1], "ideal", "none")      # sementes de teste coincidentes com as de calibracao continuam recusadas


def test_argumentos_invalidos_da_cli(sr):
    with pytest.raises(SystemExit):
        sr.main(["--norb", "0"])
    with pytest.raises(SystemExit):
        sr.main(["--norb-verif", "0"])


# ----------------------------------------------------------------------------------------------------------------------------------------------------
# marco5_orbitas (wrapper): argumentos posicionais
# ----------------------------------------------------------------------------------------------------------------------------------------------------
def _fake_marco5(m):
    def fake(nome, ctrl_label, seed, c=m.PROJETO_1P0, n_orb=3, sensor="ideal", ckpt=None, m_total=None, blocks_boost=False, cfg_over=None,
             burst_per_orbit=4, series=False, **kw):
        T, passo = m.T_ORB, m.T_ORB / 10.0
        n = 10 * int(n_orb)
        t = passo * np.arange(1, n + 1)
        ser = {"t": t.tolist(), "h": [passo] * n, "tj": (m.T0K + 50.0 + 0.0 * t).tolist(), "soc": (1.0 - 0.001 * np.arange(1, n + 1)).tolist(),
               "f": [0.5 * c["f_max"]] * n, "p_ti": [3600.0] * n, "pv_used": [7200.0] * n}
        r = {"tj_max_C": 50.0, "ecap_Wh": 1000.0}
        if series:
            r["series"] = ser
        else:
            r["series"] = ser      # o original SEMPRE devolve a serie quando o wrapper pede; aqui o wrapper sempre pede series=True
        return r
    return fake


@pytest.fixture
def orb(monkeypatch):
    m = pytest.importorskip("marco5_tems")
    monkeypatch.setattr(m, "run_scenario", _fake_marco5(m))
    monkeypatch.delitem(sys.modules, "marco5_orbitas", raising=False)
    mod = importlib.import_module("marco5_orbitas")
    yield mod
    sys.modules.pop("marco5_orbitas", None)


def test_wrapper_resolve_argumentos_posicionais(orb):
    m = orb.m
    r = m.run_scenario("nominal", "R", 1, m.PROJETO_1P0, 5)      # c e n_orb POSICIONAIS (4o e 5o parametros)
    assert len(r["orb_soc_end"]) == 5 and "series" not in r
    assert r["orb_T_s"] == pytest.approx(m.T_ORB) and r["orb_soc0"] == pytest.approx(m.PROJETO_1P0["soc_max"])
    assert len(r["orb_pv_Wh"]) == 5 and len(r["orb_tj_max_C"]) == 5


def test_wrapper_palavra_chave_serie_e_soc0(orb):
    m = orb.m
    r = m.run_scenario("nominal", "R", 1, n_orb=4, series=True, cfg_over={"soc0": 0.5})
    assert len(r["orb_soc_end"]) == 4 and "series" in r and r["orb_soc0"] == pytest.approx(0.5)


def test_wrapper_padrao_sem_argumentos_opcionais(orb):
    r = orb.m.run_scenario("nominal", "R", 1)      # n_orb = 3 (padrao do original)
    assert len(r["orb_soc_end"]) == 3


def test_wrapper_recusa_tb_divergente(monkeypatch):
    m = pytest.importorskip("marco5_tems")
    monkeypatch.setattr(m, "run_scenario", _fake_marco5(m))
    monkeypatch.delitem(sys.modules, "marco5_orbitas", raising=False)
    monkeypatch.setattr(jp, "TB", 1e-9)
    with pytest.raises(RuntimeError):
        importlib.import_module("marco5_orbitas")


def test_gate_final_s01_valida_sintonia_norb(monkeypatch):
    mt = pytest.importorskip("marco5_tems")
    cp = pytest.importorskip("contrato_parametros")
    base = {
        "contrato_sha256": cp.contract_hash(cp.PROJETO_1P0),
        "seeds_cal": [500, 501, 502, 503, 504],
        "sensores": {"sem_calibracao|none": {"viavel": True, "kp": 20.0, "ki": 0.5, "margem": 2.0}},
    }
    monkeypatch.delenv("M5_STRICT_SINTONIA_NORB", raising=False)
    # norb=6 (v2_dev) deve passar
    assert mt.valida_sintonia(dict(base, norb=6), "fake.json", [10, 11], "sem_calibracao")["r_kp"] == 20.0
    # norb=3 (< 4) deve ser recusado
    with pytest.raises(RuntimeError, match="S-01"):
        mt.valida_sintonia(dict(base, norb=3), "fake.json", [10, 11], "sem_calibracao")
    # opt-in estrito: norb=4 recusado, norb=6 aceito
    monkeypatch.setenv("M5_STRICT_SINTONIA_NORB", "1")
    with pytest.raises(RuntimeError, match="S-01"):
        mt.valida_sintonia(dict(base, norb=4), "fake.json", [10, 11], "sem_calibracao")
    assert mt.valida_sintonia(dict(base, norb=6), "fake.json", [10, 11], "sem_calibracao")["r_kp"] == 20.0
