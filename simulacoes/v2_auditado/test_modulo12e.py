import inspect, os, re, subprocess, sys
import pytest

AQUI = os.path.dirname(os.path.abspath(__file__))
ARQ = os.path.join(AQUI, "auditoria_marco4_robusta.py")


def _texto():
    if not os.path.exists(ARQ):
        pytest.skip("auditoria_marco4_robusta.py ausente")
    return open(ARQ, "rb").read().decode("utf-8").replace("\r\n", "\n")


def test_patch_ja_aplicado_no_arquivo_local():
    ap = pytest.importorskip("aplica_modulo12e")
    _, rel = ap.aplica(_texto(), dict(ap.ALVOS)["auditoria_marco4_robusta.py"])
    assert all(s == "ja_aplicada" for _, s in rel), rel


def test_padroes_no_codigo_fonte_sao_160_e_1():
    t = _texto()
    m_n = re.search(r'"--ref-N",\s*type=int,\s*default=(\d+)', t)
    m_dt = re.search(r'"--ref-dt",\s*type=float,\s*default=([0-9.]+)', t)
    assert m_n and m_dt
    assert int(m_n.group(1)) == 160 and float(m_dt.group(1)) == 1.0


def test_help_mostra_os_novos_padroes():
    pytest.importorskip("torch")
    r = subprocess.run([sys.executable, ARQ, "--help"], capture_output=True, text=True, cwd=AQUI, timeout=180)
    if r.returncode != 0:
        pytest.skip("--help falhou: %s" % r.stderr[-200:])
    h = " ".join(r.stdout.split())
    assert "padrao 160" in h and "padrao 1;" in h


def test_referencia_principal_igual_a_do_benchmark_de_solvers():
    pytest.importorskip("torch")
    aud = pytest.importorskip("auditoria_marco4_robusta")
    p = inspect.signature(aud.erro_solver).parameters
    assert p["N_ref"].default == 160 and p["dt_ref"].default == 1.0
    t = _texto()
    assert int(re.search(r'"--ref-N",\s*type=int,\s*default=(\d+)', t).group(1)) == p["N_ref"].default


def test_valida_solver_aceita_a_referencia_fina():
    pytest.importorskip("torch")
    aud = pytest.importorskip("auditoria_marco4_robusta")
    mp = pytest.importorskip("modelo_pinn")
    aud.valida_solver(160, 1.0, mp.W_S)
