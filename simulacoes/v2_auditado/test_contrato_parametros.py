"""test_contrato_parametros.py -- testes do Modulo #1 (contrato). Rodar: pytest -q test_contrato_parametros.py
Complementa (nao substitui) test_correcoes_auditoria.py. O teste tautologico de OOD fica para o Modulo #10 (precisa da funcao de producao).
"""
import os
import re
import warnings

import pytest

import contrato_parametros as cp
import gerar_checksums as gc
import modelo_termico as mt

CONTRATOS = {"PROJETO_1P0": cp.PROJETO_1P0, "LEGADO_2B_0P90": cp.LEGADO_2B_0P90}
PASTA = os.path.dirname(os.path.abspath(__file__))


def _com(c, **kw):
    d = dict(c)
    d.update(kw)
    return d


# ---------------------------------------------------------------- validacao
@pytest.mark.parametrize("nome", list(CONTRATOS))
def test_validate_contract_aceita_contratos_oficiais(nome):
    assert cp.validate_contract(CONTRATOS[nome]) is True


@pytest.mark.parametrize("kw", [dict(eta_buck=1.01), dict(eta_dab=0.0), dict(fade=1.0), dict(soc_min=0.96), dict(f_min=1500.0),
                                dict(dt_ctrl=61.0), dict(w_s=290.0), dict(tj_lim_c=353.15), dict(q_aux=1100.0), dict(n_ser=0)])
def test_validate_contract_rejeita_valores_invalidos(kw):
    with pytest.raises(ValueError):
        cp.validate_contract(_com(cp.PROJETO_1P0, **kw))


def test_validate_contract_rejeita_chave_ausente():
    c = dict(cp.PROJETO_1P0)
    del c["eta_pol"]
    with pytest.raises(ValueError, match="eta_pol"):
        cp.validate_contract(c)


def test_validate_controle_ok():
    assert cp.validate_controle() is True


# ---------------------------------------------------------------- consistencia contrato x modelo_termico
def test_projeto_consistente_com_modelo_termico():
    assert cp.verifica_consistencia_contrato(cp.PROJETO_1P0) == []


def test_legado_diverge_apenas_em_eta_pol():
    div = cp.verifica_consistencia_contrato(cp.LEGADO_2B_0P90)
    assert len(div) == 1 and div[0].startswith("eta_pol"), div


def test_consistencia_detecta_divergencia():
    assert cp.verifica_consistencia_contrato(_com(cp.PROJETO_1P0, eta_dab=0.95))   # nao vazio


# ---------------------------------------------------------------- hash
def test_hash_deterministico_e_distingue_contratos():
    a = cp.contract_hash(cp.PROJETO_1P0)
    assert a == cp.contract_hash(cp.PROJETO_1P0)
    assert a != cp.contract_hash(cp.LEGADO_2B_0P90)
    assert re.fullmatch(r"[0-9A-F]{64}", a)


def test_hash_schema_2_e_entra_no_hash(monkeypatch):
    assert cp.HASH_SCHEMA == 2
    h0 = cp.contract_hash(cp.PROJETO_1P0)
    monkeypatch.setattr(cp, "HASH_SCHEMA", 3)
    assert cp.contract_hash(cp.PROJETO_1P0) != h0


def test_hash_cobre_planta(monkeypatch):
    h0 = cp.contract_hash(cp.PROJETO_1P0)
    monkeypatch.setitem(mt.PAR, "c_area", 4050.0)
    assert cp.contract_hash(cp.PROJETO_1P0) != h0


def test_hash_cobre_A_PL_PROJETO(monkeypatch):
    h0 = cp.contract_hash(cp.PROJETO_1P0)
    monkeypatch.setattr(cp, "A_PL_PROJETO", cp.A_PL_PROJETO + 0.01)
    assert cp.contract_hash(cp.PROJETO_1P0) != h0


def test_hash_cobre_ckpt_planta(monkeypatch):
    h0 = cp.contract_hash(cp.PROJETO_1P0)
    monkeypatch.setitem(cp.CKPT_PLANTA_SHA256, "v2a.pt", "A" * 64)
    assert cp.contract_hash(cp.PROJETO_1P0) != h0


def test_hash_cobre_sensor_cfg(monkeypatch):
    h0 = cp.contract_hash(cp.PROJETO_1P0)
    orig = cp.sensor_cfg
    monkeypatch.setattr(cp, "sensor_cfg", lambda nome, **over: orig(nome, **dict(dict(sigma_rtd=0.99), **over)))
    assert cp.contract_hash(cp.PROJETO_1P0) != h0


@pytest.mark.parametrize("nome", ["T0K", "_EPS"])
def test_hash_cobre_constantes_numericas_quando_existem(monkeypatch, nome):
    if not hasattr(mt, nome):
        pytest.skip("modelo_termico nao define %s (nome a confirmar no Modulo #7)" % nome)
    h0 = cp.contract_hash(cp.PROJETO_1P0)
    monkeypatch.setattr(mt, nome, getattr(mt, nome) * 1.5 + 1.0)
    assert cp.contract_hash(cp.PROJETO_1P0) != h0


def test_serializacao_estrita():
    with pytest.raises(TypeError):
        cp._dumps_estrito({"x": object()})
    with pytest.raises(ValueError):
        cp._dumps_estrito({"x": float("nan")})
    np = pytest.importorskip("numpy")
    assert cp._dumps_estrito({"x": np.int64(3)}) == cp._dumps_estrito({"x": 3})


def test_plant_fingerprint_sem_tipos_nao_nativos_aviso():
    """plant_fingerprint ainda usa default=str (compat. com CKPT_PLANTA_SHA256). Avisa se algum valor da planta depende de str()."""
    def walk(o, caminho):
        if isinstance(o, dict):
            for k, v in o.items():
                yield from walk(v, "%s.%s" % (caminho, k))
        elif isinstance(o, (list, tuple)):
            for i, v in enumerate(o):
                yield from walk(v, "%s[%d]" % (caminho, i))
        elif not (o is None or isinstance(o, (bool, int, float, str))):
            yield caminho, type(o).__name__
    achados = [a for k in cp._PLANTA_CHAVES for a in walk(getattr(mt, k), k)]
    if achados:
        warnings.warn("valores nao nativos na planta (hash depende de str()): %s" % achados)


# ---------------------------------------------------------------- sensores, checkpoints
@pytest.mark.parametrize("nome", cp.SENSOR_NOMES)
def test_sensor_cfg_bias_tj_vem_da_margem(nome):
    assert cp.sensor_cfg(nome)["bias_tj"] == cp.SENSOR_MARGEM_K[nome]
    assert cp.sensor_cfg(nome)["bias_sign_tj"] == -1.0   # sinal inseguro preservado


def test_sensor_cfg_valores_historicos_preservados():
    assert cp.sensor_cfg("calibrado") == dict(sigma_tj=0.5, sigma_rtd=0.05, bias_tj=0.5, bias_rtd=0.25, bias_sign_tj=-1.0,
                                              bias_sign_rtd=-1.0, quant_mode=None, quant_step=1.0, nome="calibrado")
    assert cp.sensor_cfg("sem_calibracao")["bias_tj"] == 1.5 and cp.sensor_cfg("ideal")["bias_tj"] == 0.0


def test_ckpt_v2c_registra_a_planta_atual():
    assert cp.CKPT_PLANTA_SHA256["v2c.pt"] == cp.plant_fingerprint()   # quebra se a planta mudar sem retreino (comportamento desejado)


def test_ckpt_nomes_coerentes():
    assert set(cp.CHECKPOINTS_SHA256) == set(cp.CKPT_PLANTA_SHA256)


@pytest.mark.parametrize("nome", ["v2a.pt", "v2b.pt"])
def test_checksums_txt_bate_com_contrato(nome):
    lido = gc.ler_checksums(os.path.join(PASTA, gc.ARQ))
    if nome not in lido:
        pytest.skip("%s ausente de CHECKSUMS.txt (checkpoint fora do disco; sera regravado no Gate Final)" % nome)
    assert lido[nome] == cp.CHECKPOINTS_SHA256[nome].upper()


@pytest.mark.xfail(reason="[PENDENTE Gate Final] v2c.pt sera retreinado; CHECKSUMS.txt diverge do contrato (achado C-02)", strict=False)
def test_checksums_txt_v2c_bate_com_contrato():
    lido = gc.ler_checksums(os.path.join(PASTA, gc.ARQ))
    assert lido["v2c.pt"] == cp.CHECKPOINTS_SHA256["v2c.pt"].upper()


def test_trava_cofre_final_3000_6000(monkeypatch):
    import pytest
    import contrato_parametros as cp
    monkeypatch.delenv("COFRE_FINAL_AUTORIZADO", raising=False)
    with pytest.raises(PermissionError):
        cp.check_seed_allowed(3000)
    with pytest.raises(PermissionError):
        cp.check_seed_allowed(6000)
    assert cp.check_seed_allowed(1000) is True
    monkeypatch.setenv("COFRE_FINAL_AUTORIZADO", "1")
    assert cp.check_seed_allowed(3000) is True
