"""auditoria_marco4_robusta.py (v2) -- Auditoria robusta do Marco 4 (sem alterar modelo_pinn.py):
  1. 500 casos Latin Hypercube (300 no dominio v2 + 200 fora/fronteira por distancia normalizada a caixa de treino)
  2. Metricas oficiais com sinal (pior subestimacao do pico de Tj, p05, p95, mediana, fracao <= 0.5 C)
  3. Curva OOD: erro vs. distancia normalizada a caixa de treino
  4. Concorrentes naturais: modelos concentrados RC de 2 nos e 3 nos (mesmas constantes fisicas, sem dados)
  5. Benchmark de tempo do solver EDP (N=80 e N=160) vs. PINN v2c.pt (fator de aceleracao real)

REVISAO MODULO #9 (02/12/2026) -- achados A-01..A-08, decisoes do usuario. PRINCIPIO: os PADROES reproduzem a auditoria anterior (mesmas sementes, mesmas formulas,
mesmas chaves do JSON); tudo novo e opt-in ou entra em CHAVES NOVAS do JSON. `--comparar-com saida_marco4_auditoria_500_rc.json` confere a reproducao.
 A-01  --janelas-orbita (opt-in): janelas de 300 s tiradas da orbita S1 do modelo_termico (inclusive as que CRUZAM a borda do eclipse), com f constante na janela e a forcante
       variando no tempo. Mede o erro de CONGELAR a forcante (que M_PRED_K nao cobre) e o erro da PINN contra essa referencia. Nao foi executado com PyTorch pelo assistente.
 A-02  box_distance(case, dom) aceita o dominio ("v2c" ou "ampliado"). O conjunto OOD continua extrapolando so em T_j0 - T_raiz0 (LO/HI = faixas de treino nas outras
       dimensoes): LIMITACAO declarada, nao corrigida (o conjunto multidimensional era opcional e nao foi aprovado). distancia de q_abs: ver docstring de box_distance.
 A-03  verifica_contrato_vs_auditoria(report, cp); JSON ganha 'proveniencia' (hash da planta, do contrato e do checkpoint, a_pl, c_area, sementes) e 'margem_vs_distancia'
       (quantos casos com d <= 0.15 subestimam o pico mais que M_PRED_K). M_PRED_K = maximo de amostra (n = 300), nao limite garantido.
       FATO NOVO (usuario, caso R04 do eval do Modulo #8): d = 0,083 e subestimacao de 1,1097 C > 1,09 K. Ver cobertura_margem e R04_EVAL_MODULO8.
 A-04  metricas_extra: erro no valor FINAL de T_j e fracao de janelas com pico em t = 0 (onde o erro de pico e nulo por construcao com hard_ic).
 A-05  --ref-N/--ref-dt (solver de referencia; padrao 160 e 1 s desde o Modulo #12, antes 80 e 2 s), erro_solver_referencia no JSON, --solver-extra "40:5,40:10" (benchmark e erro de solvers mais baratos).
 A-06  benchmark_rc_cpu_ms (tempo do RC2/RC3 no mesmo hardware) e speedup_rc3_vs_pinn.
 A-07  --ood-amostragem {misto (padrao, = auditoria anterior), lhs_rejeicao}; ood_composicao no JSON (quantos casos vieram do LHS e quantos do sorteio uniforme);
       load(..., verificar=True); pasta da figura criada; imports pesados (torch, matplotlib, scipy.qmc) so dentro das funcoes; --ckpt/--saida/--figura.
       NOME: a opcao se chama lhs_rejeicao (nao lhs_puro): um LHS restrito a uma regiao nao convexa nao e mais um LHS puro.
 A-08  test_auditoria_marco4.py (arquivo novo).
 MUDANCA DE COMPORTAMENTO: o script NAO sobrescreve mais o JSON nem a figura existentes sem --sobrescrever (a auditoria anterior sobrescrevia em silencio o JSON citado
 no texto). Use --saida/--figura novos ou --sobrescrever.
 NAO FEITO: retreino, mudanca de M_PRED_K/M_PRED_K_RC3 (Gate Final), conjunto OOD multidimensional.
"""
import json
import math

import numpy as np

VERSAO_AUDITORIA = 2
JSON_PADRAO = "saida_marco4_auditoria_500_rc.json"
FIG_PADRAO = "fig_4_2_pinn_500casos_ood_rc.png"
BINS_OOD = ((0.0, 0.0, "d=0 (in-domain)"), (1e-9, 0.15, "0 < d <= 0.15"), (0.15, 0.35, "0.15 < d <= 0.35"), (0.35, 10.0, "d > 0.35"))
SOLVERS_PADRAO = (("N80_dt2", 80, 2.0), ("N160_dt1", 160, 1.0))
CHAVES_IGNORADAS = frozenset({"tempo_auditoria_s", "benchmark_solver_cpu_ms", "benchmark_pinn_cpu_ms", "speedup_vs_N80_dt2", "speedup_vs_N160_dt1"})
# Caso R04 do eval do Modulo #8 (informado pelo usuario em 02/12/2026): fora da caixa so por T_j0 - T_raiz0 = 2,086 K < DJR[0] = 5 K.
R04_EVAL_MODULO8 = {"nome": "R04", "caso": (1372.827, 130.697, 3826.510, 318.058, 315.973, 2.287), "tj_peak_err_C": -1.1097334383715065, "max_abs_C": 1.1097334383715065}


# ---------------------------------------------------------------- imports preguicosos (nada pesado no import do modulo)
def _dir():
    import os
    return os.path.dirname(os.path.abspath(__file__))


def _garante_path():
    import sys
    d = _dir()
    if d not in sys.path:
        sys.path.insert(0, d)


def _mp():
    _garante_path()
    import modelo_pinn as mp
    return mp


def _mt():
    _garante_path()
    import modelo_termico as mt
    return mt


def _cp():
    """contrato_parametros ou None (se nao estiver na pasta)."""
    try:
        _garante_path()
        import contrato_parametros as cp
        return cp
    except ImportError:
        return None


def dominio_v2c():
    return _mp().DOMINIOS["v2c"]


def _dom(dom):
    return dominio_v2c() if dom is None else dom


# ---------------------------------------------------------------- distancia e amostragem
def box_distance(case, dom=None):
    """Distancia euclidiana normalizada a caixa de treino do dominio dom (0 se dentro). case = (f, q_abs, q_rest, tj0, tr0, dtip). Cada dimensao fora da faixa contribui
    ((excesso)/(largura da faixa))^2; T_j0 entra como T_j0 - T_raiz0 com a faixa DJR. Ex.: q_abs = 156,2 W/m2 no dominio v2c: (156,2 - 145)/55 = 0,20."""
    d = _dom(dom)
    rng_, djr_ = d["RNG_"], d["DJR"]
    f, qa, qr, tj0, tr0, dtip = case
    djr = tj0 - tr0
    bounds = [(f, rng_["f"][0], rng_["f"][1]), (qa, rng_["q_abs"][0], rng_["q_abs"][1]), (qr, rng_["q_rest"][0], rng_["q_rest"][1]),
              (djr, djr_[0], djr_[1]), (tr0, rng_["tr0"][0], rng_["tr0"][1]), (dtip, rng_["dtip"][0], rng_["dtip"][1])]
    sq = 0.0
    for v, lo, hi in bounds:
        span = hi - lo
        if v < lo:
            sq += ((lo - v) / span) ** 2
        elif v > hi:
            sq += ((v - hi) / span) ** 2
    return float(np.sqrt(sq))


def box_distance_v2(case):
    """Nome da auditoria anterior: dominio v2c."""
    return box_distance(case, None)


def _qmc_lhs(d, n, seed):
    from scipy.stats.qmc import LatinHypercube
    return LatinHypercube(d=d, seed=seed).random(n)


def sample_lhs_in_domain(n=300, seed=42, dom=None):
    d = _dom(dom)
    rng_, djr_ = d["RNG_"], d["DJR"]
    u = _qmc_lhs(6, n, seed)
    cases = []
    for row in u:
        f = rng_["f"][0] + row[0] * (rng_["f"][1] - rng_["f"][0])
        qa = rng_["q_abs"][0] + row[1] * (rng_["q_abs"][1] - rng_["q_abs"][0])
        qr = rng_["q_rest"][0] + row[2] * (rng_["q_rest"][1] - rng_["q_rest"][0])
        djr = djr_[0] + row[3] * (djr_[1] - djr_[0])
        tr0 = rng_["tr0"][0] + row[4] * (rng_["tr0"][1] - rng_["tr0"][0])
        dtip = rng_["dtip"][0] + row[5] * (rng_["dtip"][1] - rng_["dtip"][0])
        cases.append((float(f), float(qa), float(qr), float(tr0 + djr), float(tr0), float(dtip)))
    return cases


def _lohi(d):
    return np.array([float(x) for x in d["LO"]]), np.array([float(x) for x in d["HI"]])


def _sample_ood(n, seed, dom, metodo):
    """Retorna (casos, n_lhs): n_lhs = quantos vieram de linhas do LHS (os demais, do sorteio uniforme de preenchimento)."""
    if metodo not in ("misto", "lhs_rejeicao"):
        raise ValueError("metodo deve ser 'misto' ou 'lhs_rejeicao'")
    d = _dom(dom)
    lo, hi = _lohi(d)
    cases = []
    if metodo == "misto":      # = auditoria anterior: LHS na caixa LO..HI, ficam so as linhas com distancia > 0; o resto vem de sorteio uniforme
        u = _qmc_lhs(6, n, seed)
        for row in u:
            c = tuple(float(x) for x in (lo + row * (hi - lo)))
            if box_distance(c, d) > 0.0:
                cases.append(c)
        n_lhs = len(cases)
        rng = np.random.default_rng(seed + 1)
        while len(cases) < n:
            c = tuple(float(x) for x in (lo + rng.random(6) * (hi - lo)))
            if box_distance(c, d) > 0.0:
                cases.append(c)
        return cases[:n], min(n_lhs, n)
    m = 2 * n                   # lhs_rejeicao: LHS maior, descarta o que esta dentro da caixa, ate juntar n casos; dobra m se faltar
    while m <= 64 * n:
        cases = []
        for row in _qmc_lhs(6, m, seed):
            c = tuple(float(x) for x in (lo + row * (hi - lo)))
            if box_distance(c, d) > 0.0:
                cases.append(c)
                if len(cases) == n:
                    return cases, n
        m *= 2
    raise RuntimeError("lhs_rejeicao nao juntou %d casos fora da caixa" % n)


def sample_lhs_ood(n=200, seed=99, dom=None, metodo="misto"):
    """Amostragem LHS na caixa LO..HI do dominio, ficando so com os casos fora da caixa de treino. metodo='misto' (padrao) reproduz a auditoria anterior."""
    return _sample_ood(n, seed, dom, metodo)[0]


# ---------------------------------------------------------------- concorrentes RC (fisica pura)
def rc2_window(case, ph, t_eval, w_s=None):
    """Concorrente natural 1: modelo RC concentrado de 2 nos (Tj + no unico radiador/coletor), fisica pura."""
    from scipy.integrate import solve_ivp
    mt = _mt()
    w_s = _mp().W_S if w_s is None else w_s
    f, qa, qr, tj0, tr0, dtip = case
    t_fin0 = tr0 - (2.0 / 3.0) * dtip
    c_fin = ph.a_pl * ph.ca
    c_tot = ph.cfl + c_fin
    t_rad0 = (ph.cfl * tr0 + c_fin * t_fin0) / c_tot
    n_mod = ph.p["n_mod"]

    def rhs(t, y):
        tj, trad = y
        pm = mt.ia_p(f, tj - 273.15)[0]
        q_jm = (tj - trad) / ph.R
        dtj = (pm - q_jm) / ph.cmod
        q_in = n_mod * (q_jm + ph.kap * pm) + qr + ph.a_pl * qa
        q_out = ph.a_pl * ph.es * (trad ** 4 - ph.ts ** 4)
        return [dtj, (q_in - q_out) / c_tot]
    return solve_ivp(rhs, (0.0, w_s), [tj0, t_rad0], t_eval=t_eval, method="Radau", rtol=1e-6, atol=1e-8).y[0]


def rc3_window(case, ph, t_eval, w_s=None):
    """Concorrente natural 2: modelo RC concentrado de 3 nos (Tj + raiz/coletor + aleta media), fisica pura."""
    from scipy.integrate import solve_ivp
    mt = _mt()
    w_s = _mp().W_S if w_s is None else w_s
    f, qa, qr, tj0, tr0, dtip = case
    t_fin0 = tr0 - (2.0 / 3.0) * dtip
    c_fin = ph.a_pl * ph.ca
    g_fin = ph.ell * ph.kd / (ph.L / 3.0)          # condutancia efetiva raiz -> centroide da aleta (distancia L/3)
    n_mod = ph.p["n_mod"]

    def rhs(t, y):
        tj, tr, tf = y
        pm = mt.ia_p(f, tj - 273.15)[0]
        q_jm = (tj - tr) / ph.R
        q_rf = g_fin * (tr - tf)
        q_rad = ph.a_pl * ph.es * (tf ** 4 - ph.ts ** 4)
        return [(pm - q_jm) / ph.cmod, (n_mod * (q_jm + ph.kap * pm) + qr - q_rf) / ph.cfl, (q_rf + ph.a_pl * qa - q_rad) / c_fin]
    return solve_ivp(rhs, (0.0, w_s), [tj0, tr0, t_fin0], t_eval=t_eval, method="Radau", rtol=1e-6, atol=1e-8).y[0]


# ---------------------------------------------------------------- validacao e solvers de referencia
def valida_solver(N, dt, w_s=300.0):
    """N inteiro >= 2 (sem bool); dt > 0 que divide a janela w_s. Retorna o numero de passos."""
    if isinstance(N, bool) or not isinstance(N, int) or N < 2:
        raise ValueError("N deve ser inteiro >= 2 (recebido %r)" % (N,))
    if isinstance(dt, bool) or not isinstance(dt, (int, float)) or not (dt > 0.0) or not math.isfinite(dt):
        raise ValueError("dt deve ser numero finito > 0 (recebido %r)" % (dt,))
    r = w_s / dt
    if abs(r - round(r)) > 1e-9:
        raise ValueError("dt=%r nao divide a janela de %g s" % (dt, w_s))
    return int(round(r))


def label_solver(N, dt):
    return "N%d_dt%g" % (N, dt)


def parse_solvers(txt, w_s=300.0):
    """'40:5,40:10' -> [('N40_dt5', 40, 5.0), ('N40_dt10', 40, 10.0)]. Vazio -> []."""
    out = []
    for item in [x.strip() for x in str(txt).split(",") if x.strip()]:
        try:
            a, b = item.split(":")
            N, dt = int(a), float(b)
        except ValueError:
            raise ValueError("solver-extra invalido: %r (formato N:dt, ex.: 40:5)" % item)
        valida_solver(N, dt, w_s)
        out.append((label_solver(N, dt), N, dt))
    return out


def max_dtj(Y, dt, Yref, dt_ref):
    """max |Tj(Y) - Tj(Yref)| na grade comum; exige dt multiplo de dt_ref."""
    r = dt / dt_ref
    if abs(r - round(r)) > 1e-9:
        raise ValueError("dt deve ser multiplo de dt_ref")
    idx = np.rint(np.arange(len(Y)) * r).astype(int)
    return float(np.abs(np.asarray(Y)[:, 0] - np.asarray(Yref)[idx, 0]).max())


def erro_solver(cases, solver_fn, N, dt, N_ref=160, dt_ref=1.0):
    """Erro de T_j de (N, dt) contra (N_ref, dt_ref) nos casos dados. solver_fn(case, N, dt) -> Y (n_passos+1, N+2)."""
    v = []
    for c in cases:
        v.append(max_dtj(solver_fn(c, N, dt), dt, solver_fn(c, N_ref, dt_ref), dt_ref))
    return {"N": N, "dt": dt, "N_ref": N_ref, "dt_ref": dt_ref, "n_casos": len(v), "max_dTj_K": float(max(v)), "mediana_dTj_K": float(np.median(v))}


# ---------------------------------------------------------------- avaliacao e resumos
def avaliar_conjunto(cases, solver, predict, ph, t_eval, run_rc=False, dom=None):
    """solver(case) -> Y (T_j em Y[:, 0]); predict(case) -> T_j da PINN na mesma grade (np.ndarray)."""
    out = []
    for c in cases:
        Y = solver(c)
        tjr = Y[:, 0]
        tjp = predict(c)
        dj = tjp - tjr
        rec = {"dist": box_distance(c, dom), "tj_max_abs_C": float(np.abs(dj).max()), "tj_rms_K": float(np.sqrt(np.mean(dj ** 2))),
               "tj_peak_err_C": float(tjp.max() - tjr.max()), "tj_final_err_C": float(dj[-1]), "tj_peak_ref_C": float(tjr.max() - 273.15),
               "pico_em_t0": bool(int(np.argmax(tjr)) == 0)}
        if run_rc:
            tj_rc2, tj_rc3 = rc2_window(c, ph, t_eval), rc3_window(c, ph, t_eval)
            rec["rc2_max_abs_C"] = float(np.abs(tj_rc2 - tjr).max())
            rec["rc2_peak_err_C"] = float(tj_rc2.max() - tjr.max())
            rec["rc3_max_abs_C"] = float(np.abs(tj_rc3 - tjr).max())
            rec["rc3_peak_err_C"] = float(tj_rc3.max() - tjr.max())
        out.append(rec)
    return out


def summarize_pinn(rows):
    ma = np.array([r["tj_max_abs_C"] for r in rows])
    pk = np.array([r["tj_peak_err_C"] for r in rows])
    rm = np.array([r["tj_rms_K"] for r in rows])
    return {"n": len(rows), "tj_max_abs_mediana_C": float(np.median(ma)), "tj_max_abs_p95_C": float(np.percentile(ma, 95)), "tj_max_abs_pior_C": float(ma.max()),
            "tj_rms_mediana_K": float(np.median(rm)), "frac_le_0p5C": float(np.mean(ma <= 0.5)), "n_le_0p5C": int(np.sum(ma <= 0.5)),
            "pico_Tj_subestimacao_p05_C": float(np.percentile(pk, 5)), "pico_Tj_pior_subestimacao_C": float(pk.min()), "pico_Tj_vies_medio_C": float(pk.mean())}


def summarize_rc(rows, key_ma, key_pk):
    ma = np.array([r[key_ma] for r in rows])
    pk = np.array([r[key_pk] for r in rows])
    return {"tj_max_abs_mediana_C": float(np.median(ma)), "tj_max_abs_p95_C": float(np.percentile(ma, 95)), "tj_max_abs_pior_C": float(ma.max()),
            "frac_le_0p5C": float(np.mean(ma <= 0.5)), "pico_Tj_pior_subestimacao_C": float(pk.min())}


def curva_ood(rows, bins=BINS_OOD):
    out = []
    for lo_d, hi_d, lbl in bins:
        sub = [r for r in rows if r["dist"] == 0.0] if (lo_d == 0.0 and hi_d == 0.0) else [r for r in rows if lo_d <= r["dist"] <= hi_d]
        if sub:
            ma = np.array([r["tj_max_abs_C"] for r in sub])
            pk = np.array([r["tj_peak_err_C"] for r in sub])
            out.append({"faixa": lbl, "n": len(sub), "mediana_C": float(np.median(ma)), "p95_C": float(np.percentile(ma, 95)), "pior_C": float(ma.max()),
                        "pior_subestimacao_pico_C": float(pk.min())})
    return out


def metricas_extra(rows):
    """A-04: erro no valor FINAL de T_j e fracao de janelas com o pico de T_j em t = 0 (erro de pico nulo por construcao com hard_ic)."""
    fe = np.array([r["tj_final_err_C"] for r in rows])
    return {"n": len(rows), "erro_final_Tj_mediana_C": float(np.median(fe)), "erro_final_Tj_p05_C": float(np.percentile(fe, 5)), "erro_final_Tj_p95_C": float(np.percentile(fe, 95)),
            "erro_final_Tj_pior_subestimacao_C": float(fe.min()), "erro_final_Tj_max_abs_C": float(np.abs(fe).max()),
            "frac_pico_em_t0": float(np.mean([bool(r["pico_em_t0"]) for r in rows]))}


def cobertura_margem(rows, m_pred, d_corte=0.15):
    """A-03: dos casos com distancia <= d_corte (faixa em que o contrato usa a margem M_PRED_K pura; [A VERIFICAR no Modulo #10]), quantos subestimam o pico de T_j
    por mais que m_pred [K]. tj_peak_err_C < 0 = subestima (lado inseguro)."""
    sel = [r for r in rows if r["dist"] <= d_corte]
    if not sel:
        return {"d_corte": d_corte, "m_pred_K": m_pred, "n_casos": 0}
    sub = np.array([-r["tj_peak_err_C"] for r in sel])
    exc = int(np.sum(sub > m_pred + 1e-12))
    return {"d_corte": d_corte, "m_pred_K": m_pred, "n_casos": len(sel), "n_dentro_dominio": int(sum(1 for r in sel if r["dist"] == 0.0)),
            "n_fora_perto": int(sum(1 for r in sel if r["dist"] > 0.0)), "n_excedem_margem": exc, "pior_subestimacao_C": float(-sub.max()),
            "excesso_max_K": float(max(0.0, sub.max() - m_pred))}


def _ceil2(x):
    """Arredonda para cima em duas casas o valor absoluto (uso: M_PRED_K = ceil2(|pior subestimacao|))."""
    return math.ceil(abs(float(x)) * 100.0 - 1e-9) / 100.0


def verifica_contrato_vs_auditoria(report, cp):
    """Compara M_PRED_K e M_PRED_K_RC3 do contrato com a pior subestimacao do pico no relatorio (regra: arredondar para cima em 2 casas) e os cortes de OOD com os bins.
    Lista vazia = consistente. cp = modulo contrato_parametros (ou objeto com os mesmos atributos)."""
    if cp is None:
        return ["contrato_parametros ausente"]
    div = []
    for nome, bloco in (("M_PRED_K", "pinn_in_domain_LHS300"), ("M_PRED_K_RC3", "rc3_in_domain_LHS300")):
        if not hasattr(cp, nome):
            div.append("contrato sem %s" % nome)
            continue
        pior = report[bloco]["pico_Tj_pior_subestimacao_C"]
        esperado = _ceil2(max(0.0, -pior))
        if not math.isclose(float(getattr(cp, nome)), esperado, rel_tol=0.0, abs_tol=1e-9):
            div.append("%s=%r != ceil2(|pior subestimacao|)=%r (pior=%r em %s)" % (nome, getattr(cp, nome), esperado, pior, bloco))
    if hasattr(cp, "OOD_CORTES") and tuple(cp.OOD_CORTES) != (BINS_OOD[2][0], BINS_OOD[3][0]):
        div.append("OOD_CORTES do contrato %r != cortes dos bins da auditoria %r" % (tuple(cp.OOD_CORTES), (BINS_OOD[2][0], BINS_OOD[3][0])))
    return div


def compara_relatorios(novo, ref, rtol=1e-6, atol=1e-9, ignorar=CHAVES_IGNORADAS, _p=""):
    """Compara so as chaves que existem em ref (chaves novas do relatorio sao ignoradas) e ignora as medidas de tempo. Retorna a lista de diferencas."""
    dif = []
    nome = _p or "raiz"
    if isinstance(ref, dict):
        if not isinstance(novo, dict):
            return ["%s: tipo diferente" % nome]
        for k, v in ref.items():
            if k in ignorar:
                continue
            sub = k if not _p else _p + "." + k
            if k not in novo:
                dif.append("%s: ausente no relatorio novo" % sub)
            else:
                dif += compara_relatorios(novo[k], v, rtol, atol, ignorar, sub)
    elif isinstance(ref, list):
        if not isinstance(novo, list) or len(novo) != len(ref):
            dif.append("%s: lista de tamanho diferente" % nome)
        else:
            for i, (a, b) in enumerate(zip(novo, ref)):
                dif += compara_relatorios(a, b, rtol, atol, ignorar, "%s[%d]" % (_p, i))
    elif isinstance(ref, (bool, str)) or ref is None:
        if novo != ref:
            dif.append("%s: %r != %r" % (nome, novo, ref))
    else:
        if isinstance(novo, bool) or not isinstance(novo, (int, float)) or not math.isclose(float(novo), float(ref), rel_tol=rtol, abs_tol=atol):
            dif.append("%s: %r != %r" % (nome, novo, ref))
    return dif


def verifica_saidas(saida, figura, sobrescrever, sem_figura):
    """Recusa sobrescrever o JSON/figura existentes sem --sobrescrever (a versao anterior sobrescrevia em silencio)."""
    import os
    p = []
    if not sobrescrever:
        if os.path.exists(saida):
            p.append("ja existe %s" % saida)
        if (not sem_figura) and os.path.exists(figura):
            p.append("ja existe %s" % figura)
    if p:
        raise FileExistsError("; ".join(p) + " (use --sobrescrever, outro --saida/--figura ou --sem-figura)")


# ---------------------------------------------------------------- benchmark
def benchmark_solver(case, solver_fn, solvers=SOLVERS_PADRAO, n_runs=20):
    import time
    res = {}
    for label, N, dt in solvers:
        ts = []
        for _ in range(n_runs):
            t0 = time.perf_counter()
            solver_fn(case, N, dt)
            ts.append((time.perf_counter() - t0) * 1e3)
        ts = np.array(ts)
        res[label] = {"mean_ms": float(ts.mean()), "p50_ms": float(np.percentile(ts, 50)), "p99_ms": float(np.percentile(ts, 99))}
    return res


def benchmark_rc(case, ph, t_eval, n_runs=20):
    """A-06: tempo do RC2 e do RC3 (Radau, 151 pontos) no mesmo hardware."""
    import time
    out = {}
    for nome, fn in (("rc2", rc2_window), ("rc3", rc3_window)):
        ts = []
        for _ in range(n_runs):
            t0 = time.perf_counter()
            fn(case, ph, t_eval)
            ts.append((time.perf_counter() - t0) * 1e3)
        ts = np.array(ts)
        out[nome] = {"mean_ms": float(ts.mean()), "p50_ms": float(np.percentile(ts, 50)), "p99_ms": float(np.percentile(ts, 99))}
    return out


# ---------------------------------------------------------------- A-01: janelas da orbita (opt-in)
def janelas_orbita(predict, mt, par=None, corr_sza=False, passo_s=120.0, n_orb=4, dt=5.0, w_s=300.0, a_pl=None, dom=None):
    """P-03/A-01. Simula a orbita S1 do modelo_termico (TI sustentavel no sol, 18 kW no eclipse, area de projeto) por n_orb orbitas e, na ULTIMA orbita, abre janelas de w_s
    a cada passo_s. Para cada janela: (i) referencia = solver com a forcante VARIANDO e f CONSTANTE (como o controlador escolhe), a partir do estado completo;
    (ii) 'congelado' = solver com (f, q_abs, q_rest) constantes da janela (o que a rede assume); (iii) PINN: predict(case6, taus) -> T_j (K) em taus = t/w_s, com
    case6 = (f, q_abs, q_rest, T_j0, T_raiz0, Delta_ponta) lidos do estado de referencia. dom (opcional) so serve para a distancia a caixa de treino.
    Classe: 'sol' (janela inteira iluminada), 'eclipse' (inteira no eclipse), 'cruza' (cruza uma borda do eclipse).
    Medido pelo assistente em 02/12/2026 (ambiente legado, N = 40, passo 5 s, n = 47 janelas, SEM PINN): erro do 'congelado': sol mediana 0,08 e pior 0,17 K; eclipse 0,00 K;
    cruza (n = 6) mediana 1,65 e pior 3,08 K."""
    if isinstance(n_orb, bool) or not isinstance(n_orb, int) or n_orb < 2:
        raise ValueError("n_orb deve ser inteiro >= 2")
    valida_solver(2, dt, w_s)
    p = mt._merge(par)
    n = p["n_mod"]
    T, te = p["t_orb"], p["t_ecl"]
    if passo_s <= 0.0 or passo_s > T - w_s:
        raise ValueError("passo_s deve estar em (0, T - w_s]")
    P = mt.analytic_orbit(te, T, 18000.0)["P_TI_sun_sust_W"]
    if a_pl is None:
        a_pl = mt.design_area(P, par, corr_sza=corr_sza)["a_pl"]
    hs, he = mt.bus_heat(50000.0, P), mt.bus_heat(0.0, 18000.0)
    qs, qe = hs["heat_aux"] + hs["q_buck"] + hs["q_bd"], he["heat_aux"] + he["q_buck"] + he["q_bd"]
    fs, fe = mt.ia_f_for_power(P / n, 80.0)[0], mt.ia_f_for_power(18000.0 / n, 80.0)[0]
    base = mt.orbit_drive(p, fs, fe, qs, qe, corr_sza=corr_sza)
    brk = mt.orbit_breaks(p, n_orb)
    gs = [k * passo_s for k in range(int((T - w_s) // passo_s) + 1)]
    starts = [(n_orb - 1) * T + g for g in gs]
    pl = mt.Plant(a_pl, p, base)
    y0 = np.concatenate(([320.0], np.full(pl.N + 1, 300.0)))
    allb = sorted(set(brk + starts))
    t_end = n_orb * T
    r = pl.simulate(y0, t_end, dt, 0.5, allb)
    edges = [0.0]
    for b in allb:
        if 1e-6 < b < t_end - 1e-6 and b - edges[-1] > 1e-6:
            edges.append(float(b))
    edges.append(t_end)
    if len(r["edge_y"]) != len(edges) - 1:
        raise RuntimeError("estados nas quebras (%d) != segmentos (%d)" % (len(r["edge_y"]), len(edges) - 1))
    ea = np.array(edges)
    e1, e2 = 0.5 * T - 0.5 * te, 0.5 * T + 0.5 * te
    tg = np.arange(0.0, w_s + 1e-9, dt)
    rows = []
    for g, s in zip(gs, starts):
        i = int(np.argmin(np.abs(ea - s)))
        if abs(edges[i] - s) > 1e-6 or i == 0:
            continue
        ys = r["edge_y"][i - 1]
        d0 = base(s + 1e-3)
        shifted = (lambda t, s=s, f0=d0["f"]: dict(base(t + s), f=f0))
        lb = [b - s for b in brk if s + 1e-6 < b < s + w_s - 1e-6]
        rt = mt.Plant(a_pl, p, shifted).simulate(ys, w_s, dt, 0.5, lb)
        rf = mt.Plant(a_pl, p, mt.static_drive(d0["f"], d0["q_abs"], d0["q_rest"], d0["util"])).simulate(ys, w_s, dt, 0.5, [])
        tjt, tjf = np.interp(tg, rt["t"], rt["tj"]), np.interp(tg, rf["t"], rf["tj"])
        case6 = (float(d0["f"]), float(d0["q_abs"]), float(d0["q_rest"]), float(ys[0]), float(ys[1]), float(ys[1] - ys[-1]))
        tjp = np.asarray(predict(case6, tg / w_s), dtype=float)
        dc, dp = tjf - tjt, tjp - tjt
        classe = "sol" if (g + w_s <= e1 or g >= e2) else ("eclipse" if (g >= e1 and g + w_s <= e2) else "cruza")
        rows.append({"g_s": float(g), "classe": classe, "dist": None if dom is None else box_distance(case6, dom),
                     "cong_max_abs_K": float(np.abs(dc).max()), "cong_final_err_K": float(dc[-1]), "cong_pico_err_K": float(tjf.max() - tjt.max()),
                     "pinn_max_abs_C": float(np.abs(dp).max()), "pinn_final_err_C": float(dp[-1]), "pinn_pico_err_C": float(tjp.max() - tjt.max())})
    return {"a_pl_m2": float(a_pl), "t_orb_s": float(T), "t_ecl_s": float(te), "passo_s": passo_s, "dt_s": dt, "n_janelas": len(rows), "janelas": rows,
            "resumo": resumo_janelas(rows)}


def resumo_janelas(rows):
    out = {}
    for k in ("sol", "eclipse", "cruza"):
        rr = [x for x in rows if x["classe"] == k]
        if not rr:
            out[k] = {"n": 0}
            continue
        out[k] = {"n": len(rr),
                  "congelado_max_abs_mediana_K": float(np.median([x["cong_max_abs_K"] for x in rr])), "congelado_max_abs_pior_K": float(max(x["cong_max_abs_K"] for x in rr)),
                  "congelado_final_err_min_max_K": [float(min(x["cong_final_err_K"] for x in rr)), float(max(x["cong_final_err_K"] for x in rr))],
                  "congelado_pico_err_min_K": float(min(x["cong_pico_err_K"] for x in rr)),
                  "pinn_max_abs_mediana_C": float(np.median([x["pinn_max_abs_C"] for x in rr])), "pinn_max_abs_pior_C": float(max(x["pinn_max_abs_C"] for x in rr)),
                  "pinn_final_err_min_max_C": [float(min(x["pinn_final_err_C"] for x in rr)), float(max(x["pinn_final_err_C"] for x in rr))],
                  "pinn_pico_pior_subestimacao_C": float(min(x["pinn_pico_err_C"] for x in rr))}
    return out


# ---------------------------------------------------------------- execucao (exige PyTorch)
def _figura(report, res_in, res_ood, out_fig):
    import os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(os.path.dirname(os.path.abspath(out_fig)), exist_ok=True)
    all_rows = res_in + res_ood
    plt.rcParams.update({"font.family": "serif", "font.size": 9.5, "axes.grid": True, "grid.alpha": 0.3, "grid.linestyle": "--"})
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.5, 3.8))
    pk_in = np.array([r["tj_peak_err_C"] for r in res_in])
    ax1.hist(pk_in, bins=25, color="#1f77b4", alpha=0.85, edgecolor="white")
    ax1.axvline(0.0, color="black", lw=1.0)
    ax1.axvline(pk_in.min(), color="#d62728", ls="--", lw=1.3, label=rf"Pior subest.: {pk_in.min():.2f}$^\circ$C")
    ax1.axvline(np.percentile(pk_in, 5), color="#ff7f0e", ls=":", lw=1.3, label=rf"p05: {np.percentile(pk_in, 5):.2f}$^\circ$C")
    ax1.set_xlabel(r"Erro no pico de $T_j$ ($\hat{T}_j - T_{j,\mathrm{ref}}$) [$^\circ$C]")
    ax1.set_ylabel("Número de casos (LHS, n = %d)" % len(res_in))
    ax1.set_title("(a) Distribuição do erro com sinal")
    ax1.legend(fontsize=7.8, loc="upper left")
    ds = np.array([r["dist"] for r in all_rows])
    ms = np.array([r["tj_max_abs_C"] for r in all_rows])
    ax2.scatter(ds[ds == 0], ms[ds == 0], s=10, alpha=0.5, color="#2ca02c", label="In-domain (d = 0)")
    ax2.scatter(ds[ds > 0], ms[ds > 0], s=12, alpha=0.6, color="#d62728", label="OOD (d > 0)")
    ax2.axhline(0.5, color="black", ls="--", lw=1.0, label=r"Meta $0{,}5^\circ$C")
    ax2.set_xlabel("Distância normalizada à caixa de treino ($d_{\\mathrm{box}}$)")
    ax2.set_ylabel(r"Erro máximo absoluto em $T_j$ ($^\circ$C)")
    ax2.set_title("(b) Degradação fora do domínio (n = %d)" % len(all_rows))
    ax2.legend(fontsize=7.8, loc="upper left")
    models = ["PINN v2c\n(física pura)", "RC 3 nós\n(física pura)", "RC 2 nós\n(física pura)"]
    meds = [report[k]["tj_max_abs_mediana_C"] for k in ("pinn_in_domain_LHS300", "rc3_in_domain_LHS300", "rc2_in_domain_LHS300")]
    p95s = [report[k]["tj_max_abs_p95_C"] for k in ("pinn_in_domain_LHS300", "rc3_in_domain_LHS300", "rc2_in_domain_LHS300")]
    x = np.arange(3)
    ax3.bar(x - 0.18, meds, width=0.35, color="#1f77b4", label="Mediana")
    ax3.bar(x + 0.18, p95s, width=0.35, color="#ff7f0e", label="Percentil 95%")
    ax3.axhline(0.5, color="#2ca02c", ls="--", lw=1.1, label=r"Meta $0{,}5^\circ$C")
    ax3.set_xticks(x)
    ax3.set_xticklabels(models, fontsize=8.5)
    ax3.set_ylabel(r"Erro máximo em $T_j$ ($^\circ$C)")
    ax3.set_title("(c) PINN vs. modelos RC reduzidos")
    ax3.legend(fontsize=7.8, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_fig, dpi=300)
    plt.close(fig)


def _parse(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Auditoria robusta do Marco 4 (v2). Padroes reproduzem a v1; veja o docstring do modulo.")
    ap.add_argument("--ckpt", default=None, help="checkpoint (padrao: v2c.pt na pasta do script)")
    ap.add_argument("--saida", default=None, help="JSON de saida (padrao: %s na pasta do script)" % JSON_PADRAO)
    ap.add_argument("--figura", default=None, help="PNG de saida (padrao: figuras/%s na raiz do projeto)" % FIG_PADRAO)
    ap.add_argument("--sem-figura", action="store_true")
    ap.add_argument("--sobrescrever", action="store_true", help="permite sobrescrever JSON e figura existentes")
    ap.add_argument("--dominio", choices=("auto", "v2c", "ampliado"), default="auto")
    ap.add_argument("--n-in", type=int, default=300)
    ap.add_argument("--n-ood", type=int, default=200)
    ap.add_argument("--seed-in", type=int, default=42)
    ap.add_argument("--seed-ood", type=int, default=99)
    ap.add_argument("--ood-amostragem", choices=("misto", "lhs_rejeicao"), default="misto")
    ap.add_argument("--ref-N", type=int, default=160, help="nos do solver de referencia (padrao 160; ate o Modulo #12 era 80)")
    ap.add_argument("--ref-dt", type=float, default=1.0, help="passo do solver de referencia em s (padrao 1; ate o Modulo #12 era 2)")
    ap.add_argument("--solver-extra", default="", help="solvers extras para benchmark/erro, ex.: 40:5,40:10")
    ap.add_argument("--n-ref-solver", type=int, default=6)
    ap.add_argument("--janelas-orbita", action="store_true")
    ap.add_argument("--janela-passo", type=float, default=120.0)
    ap.add_argument("--janela-ambiente", default=None, help="chave de modelo_termico.AMBIENTES_OPT (padrao: legado SP-8067)")
    ap.add_argument("--comparar-com", default=None, help="JSON de referencia: lista as diferencas numericas (ignora tempos e chaves novas)")
    return ap.parse_args(argv)


def _proveniencia(a, model, ckpt, mp, mt, cp, dom_nome):
    out = {"versao_auditoria": VERSAO_AUDITORIA, "dominio": dom_nome, "a_pl_m2": float(mp.A_PL), "w_s": float(mp.W_S), "c_area_J_m2K": float(mt.PAR["c_area"]),
           "sementes": {"in": a.seed_in, "ood": a.seed_ood}, "solver_referencia": {"N": a.ref_N, "dt": a.ref_dt}, "ood_amostragem": a.ood_amostragem,
           "checkpoint": {"arquivo": ckpt.replace("\\", "/").split("/")[-1], "meta": getattr(model, "meta", None)}, "planta_sha256_atual": None, "contract_hash_PROJETO_1P0": None,
           "checkpoint_sha256": None, "M_PRED_K_contrato": None, "M_PRED_K_RC3_contrato": None, "ckpt_sha256_no_contrato": None}
    if cp is not None:
        for chave, fn in (("planta_sha256_atual", lambda: cp.plant_fingerprint()), ("contract_hash_PROJETO_1P0", lambda: cp.contract_hash(cp.PROJETO_1P0)),
                          ("checkpoint_sha256", lambda: cp.sha256_file(ckpt))):
            try:
                out[chave] = fn()
            except Exception as e:                      # nao derruba a auditoria por causa da proveniencia
                out[chave] = "erro: %s" % type(e).__name__
        out["M_PRED_K_contrato"] = getattr(cp, "M_PRED_K", None)
        out["M_PRED_K_RC3_contrato"] = getattr(cp, "M_PRED_K_RC3", None)
        out["ckpt_sha256_no_contrato"] = getattr(cp, "CHECKPOINTS_SHA256", None)
    return out


def main(argv=None):
    import os
    import time
    a = _parse(argv)
    saida = a.saida or os.path.join(_dir(), JSON_PADRAO)
    figura = a.figura or os.path.join(os.path.abspath(os.path.join(_dir(), "..", "..")), "figuras", FIG_PADRAO)
    try:
        verifica_saidas(saida, figura, a.sobrescrever, a.sem_figura)
    except FileExistsError as e:
        raise SystemExit("ERRO: %s" % e)
    import torch
    mp, mt, cp = _mp(), _mt(), _cp()
    torch.set_num_threads(1)
    ph = mp.Phys()
    ckpt = a.ckpt or os.path.join(_dir(), "v2c.pt")
    model = mp.load(ckpt, verificar=True)
    dom_nome = model.dominio if a.dominio == "auto" else a.dominio
    dom = mp.DOMINIOS[dom_nome]
    if dom_nome != model.dominio:
        import warnings
        warnings.warn("--dominio %s difere do dominio do checkpoint (%s)" % (dom_nome, model.dominio), UserWarning)
    valida_solver(a.ref_N, a.ref_dt, mp.W_S)
    extras = parse_solvers(a.solver_extra, mp.W_S)

    in_cases = sample_lhs_in_domain(a.n_in, a.seed_in, dom)
    ood_cases, n_lhs_ood = _sample_ood(a.n_ood, a.seed_ood, dom, a.ood_amostragem)
    t_eval = np.linspace(0.0, mp.W_S, int(round(mp.W_S / a.ref_dt)) + 1)
    taus = torch.tensor(t_eval / mp.W_S, dtype=torch.float32)

    def solver_fn(c, N, dt):
        return mp.solver_window(c, mp.A_PL, N=N, dt=dt)[1]

    def solver(c):
        return solver_fn(c, a.ref_N, a.ref_dt)

    def predict(c):
        return mp.predict_state(model, torch.tensor(c, dtype=torch.float32), taus)[0].numpy().astype(float)

    t0 = time.perf_counter()
    res_in = avaliar_conjunto(in_cases, solver, predict, ph, t_eval, run_rc=True, dom=dom)
    res_ood = avaliar_conjunto(ood_cases, solver, predict, ph, t_eval, run_rc=False, dom=dom)
    elapsed = time.perf_counter() - t0
    all_rows = res_in + res_ood

    case_a = (1353.752, 135.2, 5551.99, 351.0, 321.0, 6.0)
    solver_bench = benchmark_solver(case_a, solver_fn, tuple(SOLVERS_PADRAO) + tuple(extras), n_runs=15)
    pinn_lat = mp.measure_latency(model, n=1000, nt=16, threads=1)
    report = {
        "tempo_auditoria_s": round(elapsed, 2),
        "pinn_in_domain_LHS300": summarize_pinn(res_in), "pinn_ood_LHS200": summarize_pinn(res_ood),
        "rc2_in_domain_LHS300": summarize_rc(res_in, "rc2_max_abs_C", "rc2_peak_err_C"), "rc3_in_domain_LHS300": summarize_rc(res_in, "rc3_max_abs_C", "rc3_peak_err_C"),
        "curva_ood_por_distancia": curva_ood(all_rows),
        "benchmark_solver_cpu_ms": solver_bench, "benchmark_pinn_cpu_ms": pinn_lat,
        "speedup_vs_N80_dt2": float(solver_bench["N80_dt2"]["mean_ms"] / pinn_lat["mean_ms"]),
        "speedup_vs_N160_dt1": float(solver_bench["N160_dt1"]["mean_ms"] / pinn_lat["mean_ms"]),
    }
    # ---- chaves NOVAS (v2)
    report["versao_auditoria"] = VERSAO_AUDITORIA
    report["proveniencia"] = _proveniencia(a, model, ckpt, mp, mt, cp, dom_nome)
    report["ood_composicao"] = {"metodo": a.ood_amostragem, "n_lhs": int(n_lhs_ood), "n_sorteio_uniforme": int(len(ood_cases) - n_lhs_ood),
                                "nota": "o conjunto OOD extrapola so em T_j0 - T_raiz0; nas demais dimensoes LO/HI coincidem com as faixas de treino"}
    report["metricas_extra"] = {"pinn_in_domain": metricas_extra(res_in), "pinn_ood": metricas_extra(res_ood)}
    nref = min(a.n_ref_solver, len(in_cases))
    report["erro_solver_referencia"] = (erro_solver(in_cases[:nref], solver_fn, a.ref_N, a.ref_dt) if (a.ref_N, a.ref_dt) != (160, 1.0)
                                        else {"N": 160, "dt": 1.0, "nota": "e a propria referencia"})
    if extras:
        report["solver_extra"] = {}
        for label, N, dt in extras:
            d = erro_solver(in_cases[:nref], solver_fn, N, dt)
            d["mean_ms"] = solver_bench[label]["mean_ms"]
            d["speedup_pinn"] = float(solver_bench[label]["mean_ms"] / pinn_lat["mean_ms"])
            report["solver_extra"][label] = d
    rcb = benchmark_rc(case_a, ph, t_eval, n_runs=15)
    report["benchmark_rc_cpu_ms"] = rcb
    report["speedup_rc3_vs_pinn"] = float(rcb["rc3"]["mean_ms"] / pinn_lat["mean_ms"])
    if cp is not None and hasattr(cp, "M_PRED_K"):
        report["margem_vs_distancia"] = cobertura_margem(all_rows, float(cp.M_PRED_K), BINS_OOD[1][1])
    report["verificacao_contrato"] = verifica_contrato_vs_auditoria(report, cp)
    if a.janelas_orbita:
        par, cz = mt.par_ambiente(a.janela_ambiente) if a.janela_ambiente else ({}, False)

        def predict_j(c, tau_np):
            return mp.predict_state(model, torch.tensor(c, dtype=torch.float32), torch.tensor(tau_np, dtype=torch.float32))[0].numpy().astype(float)
        report["janelas_orbita"] = janelas_orbita(predict_j, mt, par or None, cz, a.janela_passo, 4, 5.0, mp.W_S, None, dom)
        report["janelas_orbita"]["ambiente"] = a.janela_ambiente or "legado_sp8067"
    if a.comparar_com:
        with open(a.comparar_com, encoding="utf-8") as fh:
            report["comparacao_com_referencia"] = {"arquivo": os.path.basename(a.comparar_com), "diferencas": compara_relatorios(report, json.load(fh))}

    with open(saida, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(report, indent=1, ensure_ascii=False, default=float) + "\n")
    print(json.dumps(report, indent=1, ensure_ascii=False, default=float))
    if not a.sem_figura:
        _figura(report, res_in, res_ood, figura)
        print("Saved figure:", figura)
    return report


if __name__ == "__main__":
    main()
