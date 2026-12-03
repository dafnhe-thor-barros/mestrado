"""modelo_ia.py -- Marco 2d: carga de IA (DVFS + fuga) -> P_TI(f_clk, V_core, T_j) e termo fonte q_gen.
Modulo de referencia: NVIDIA A100 SXM4 (TDP 400 W). 100 modulos = 40 kW (capacidade de pico, decisao do usuario).
Etiquetas: [FONTE] valor lido em documento aberto por mim | [FONTE-RESUMO] visto so em resumo de busca | [CALCULADO] | [HIPOTESE DECLARADA] (com sensibilidade)
| [PENDENTE] sem fonte | [DADO AUSENTE] sem fonte e sem valor aceitavel | [NAO VERIFICADO] memoria | [LEGADO] valor do legado, sem fonte.
Modelo (por modulo):  P = P_fix + P_dyn + P_leak ;  P_dyn = util (1-fix-leak) TDP (V/Vnom)^2 (f/fnom) = alpha C V^2 f normalizado ;
P_leak = V * I_leak(T_j) ;  I_leak = (leak TDP/Vnom) (V/Vnom)^(kv-1) exp(beta (T_j - T_ref)).  Calibrado: P(fnom, Vnom, T_ref, util=1) = TDP.
NAO modela: transitorios de f/V, acoplamento memoria-HBM detalhado, efeitos de radiacao (A100 comercial nao e qualificada para espaco),
curva real V(f) (a NVIDIA nao a publica), capacitancia termica (Marco 3). Nao validado experimentalmente.
Dependencias: numpy. Cruzamentos opcionais com modelo_barramento, modelo_termico e contrato_parametros.

REVISAO MODULO #4 (01/12/2026) -- achados I-01..I-08, decisoes do usuario:
 I-01  eta_pol padrao = 1.0 (contrato PROJETO_1P0 e modelo_termico.BUS). Antes 0.90: P_bus(30 kW) sobe +11,1%. modelo_barramento ainda usa 0.90 (Modulo #5).
 I-02  verifica_consistencia_ia(contrato, mt) e compara_grade_com_modelo_termico(mt): comparam DEFAULTS com mt.IA/BUS/Q_OISL e P(f,T_j) em grade.
 I-03  parametros DVFS/fuga seguem [HIPOTESE DECLARADA] (sem fonte para a A100). NOVO opt-in: perfil=... (P(f) empirico por partes, Zenodo 10.5281/zenodo.23258567),
       lei_fuga='linear_v2' (Nunez-Yanez et al. 2020, Eq. 7: P_estatica ~ V^2 (a + b T)). Padrao inalterado.
 I-04  rth_max_fixed_point() e t_cold_max(): existencia do ponto fixo termico (Bhat, Gumussoy, Ogras 2017, Teorema 4.1: 0 ou 2 pontos fixos). rth_critical e so LOCAL.
 I-05  allocation_common_f(): todos os modulos ligados com f comum (hipotese do TEMS confirmada pelo usuario).
 I-06  f_nom, tops, tdp passam a [FONTE] (ressalvas abaixo). I-07  __main__ sem 'result'; _h rejeita bool. I-08  test_modelo_ia.py (novo).
FONTES LIDAS: datasheet NVIDIA A100 (rev. May22, doc 2188504): 80GB SXM = 400 W (HGX CTS ate 500 W), PCIe 300 W, INT8 624 TOPS (1248 esparso); NAO lista clock nem V(f).
 Whitepaper NVIDIA Ampere v1.0: Tab. 2 p.23 (624 TOPS), Tab. 4 p.36 (boost 1410 MHz, coluna A100 = versao de 40 GB).
 Nunez-Yanez et al. 2020 (arXiv:2006.12176, Tegra TX1, outra arquitetura): leitura PARCIAL. Bhat, Gumussoy, Ogras 2017 (arXiv:1806.06180): leitura PARCIAL.
 Zenodo 10.5281/zenodo.23258567 (autoria 'Anonymous', v1 09/10/2026, CC-BY-4.0): DVFS_PARAMS.js lido por inteiro.
NAO LIDOS: Performance-Aware Energy Optimization A100, Yan 2004, JEDEC JESD51-14, Le Sueur & Heiser 2010, Guerreiro 2018; Martinolli (UIC 2025) nao abriu.
[DADO AUSENTE] da A100: curva V(f), V_min, potencia ociosa, clock minimo suportado, beta, fracao de fuga. Onde medir: NVML / nvidia-smi (-q -d SUPPORTED_CLOCKS, POWER, PERFORMANCE).
"""
import math
import json
import numpy as np

DEFAULTS = {
    "tdp": 400.0,        # W por modulo [FONTE] datasheet NVIDIA A100 rev. May22 (80GB SXM; HGX CTS ate 500 W)
    "tops": 624.0,       # TOPS INT8 densos por modulo [FONTE] datasheet e whitepaper v1.0 Tab. 2 p.23 (1248 com esparsidade)
    "f_nom": 1410.0,     # MHz [FONTE] whitepaper v1.0 Tab. 4 p.36 (GPU Boost Clock; coluna A100 = 40 GB). O datasheet nao lista clock.
    "f_min": 300.0,      # MHz [HIPOTESE DECLARADA] piso operacional do controlador DVFS; clock minimo suportado da A100 [DADO AUSENTE]
    "v_nom": 0.80,       # V [HIPOTESE DECLARADA] = saida do estagio POL do enunciado (0.8 V)
    "v_min": 0.65,       # V [HIPOTESE DECLARADA] piso de tensao; sem fonte
    "fv": 0.40,          # fracao de f_nom abaixo da qual V = v_min [HIPOTESE DECLARADA]
    "fix": 0.20,         # fracao do TDP que nao escala com DVFS do core (HBM, SerDes...) [HIPOTESE DECLARADA]
    "leak": 0.20,        # fracao do TDP que e fuga em (f_nom, v_nom, t_ref) [HIPOTESE DECLARADA]
    "t_ref": 80.0,       # C, T_j em que o TDP e calibrado [HIPOTESE DECLARADA]
    "beta": 0.02,        # 1/K, inclinacao exponencial da fuga [HIPOTESE DECLARADA]
    "kv": 3.0,           # expoente de tensao da potencia de fuga [HIPOTESE DECLARADA]
    "p_off": 0.0,        # W por modulo desligado [HIPOTESE DECLARADA]; potencia ociosa da A100 [DADO AUSENTE]
    "eta_dab": 0.9655,   # Marco 2b [HIPOTESE DECLARADA] (= contrato)
    "eta_pol": 1.0,      # Marco 2b [HIPOTESE DECLARADA] (= contrato PROJETO_1P0; era 0.90 ate o Modulo #4)
    "q_oisl": 343.2,     # W calor do OISL [LEGADO 4_1]
    "q_aux_other": 560.0,  # W calor de bomba+avionica+margem (200+350+10) [LEGADO 4_1]; q_aux_other + q_oisl = 903.2 W = contrato['q_aux']
    "lei_fuga": "exponencial",   # 'exponencial' (padrao) | 'linear_v2' (opt-in, Nunez-Yanez 2020 Eq. 7)
}
N_MOD_REF = 100          # 100 x 400 W = 40 kW [CALCULADO]
TJ_LIMIT_C = 80.0        # limite de controle do projeto
LEIS_FUGA = ("exponencial", "linear_v2")
_STR_KEYS = ("lei_fuga",)
# Inclinacao relativa da potencia estatica com T na lei linear_v2, avaliada em 80: b/(a + 80 b) com a = 0.0849 e b = 0.0051 (Nunez-Yanez et al. 2020, Eq. 7,
# coeficientes do Tegra TX1 lidos em 01/12/2026; unidade de T [NAO VERIFICADO: C?]). TX1 != A100: so comparacao qualitativa.
BETA_LIN_NY = 0.0051 / (0.0051 * 80.0 + 0.0849)

# Perfis empiricos P(f) da A100 [FONTE: Zenodo 10.5281/zenodo.23258567, DVFS_PARAMS.js; autoria anonima]. (f_t [MHz], b1, c1, a2, b2, c2):
# P = b1 f + c1 (f <= f_t);  P = a2 f^2 + b2 f + c2 (f > f_t), em W. RESSALVAS: cargas AMBER/GROMACS (nao e inferencia de IA); variante da A100 e limite
# de potencia NAO informados; sem dependencia de T_j (ignora tj) nem de util; dominio de ajuste [DADO AUSENTE]; nenhum perfil chega a 400 W em 1410 MHz.
PERFIS_EMPIRICOS = {
    "zenodo_A100_AMBER1": (930.0, 0.009192385103114, 58.3060747432969, 0.0001173788286917, -0.2179550759293296, 168.86424593224564),
    "zenodo_A100_AMBER2": (1050.0, 0.0476372228862299, 60.840037843179566, 0.0004712018048252, -0.925613226794256, 566.227375761257),
    "zenodo_A100_AMBER3": (990.0, 0.0308225509162983, 61.92884156245564, 0.0002987520332372, -0.5668194338510076, 361.7060429279851),
    "zenodo_A100_AMBER4": (930.0, 0.0319409274649014, 61.688579372121666, 0.0002632808804489, -0.4841198420472266, 315.218074787768),
    "zenodo_A100_AMBER5": (1050.0, 0.1139029254395324, 62.28952990255695, 0.0011544236551444, -2.2746399413133935, 1303.9936722917464),
    "zenodo_A100_AMBER6": (1050.0, 0.05867097542982, 63.95905047202781, 0.0005243476427766, -1.02648694599138, 628.6887309618311),
    "zenodo_A100_AMBER7": (1050.0, 0.0595505921996858, 64.12205314731185, 0.0005331758300099, -1.0416153047166534, 636.2963201038908),
    "zenodo_A100_AMBER8": (1050.0, 0.0852068246589571, 65.4152467108412, 0.0006791866442458, -1.3192251404049509, 795.9814178190595),
    "zenodo_A100_AMBER9": (1050.0, 0.0877181529166182, 64.98544487883876, 0.0007081411827768, -1.3721935149877995, 822.1963605292599),
    "zenodo_A100_AMBER10": (1050.0, 0.0929365599546643, 68.28082144167101, 0.0006890136927091, -1.3333248147841903, 810.1633025067214),
    "zenodo_A100_AMBER11": (1050.0, 0.0979613586310752, 67.04290603457316, 0.0008157278038691, -1.6127427290812857, 968.0247029770112),
    "zenodo_A100_GROMACS1": (930.0, 0.0664759452335845, 58.52607004994837, 0.0004724850385909, -0.8563202874090788, 510.6403700061192),
    "zenodo_A100_GROMACS2": (930.0, 0.0589097201262501, 58.36920235594649, 0.0004228947309454, -0.7651349661307114, 461.8119453576019),
    "zenodo_A100_GROMACS3": (1020.0, 0.0769045029983541, 57.707161952584535, 0.0005887693003782, -1.1055622140485113, 654.5721671173737),
    "zenodo_A100_GROMACS4": (930.0, 0.0494676313689648, 60.72193343963135, 0.0003504419270355, -0.6304437635131559, 391.8069598495378),
    "zenodo_A100_GROMACS5": (1020.0, 0.0810211388449648, 58.24487932718404, 0.0005703576214845, -1.0596887691518966, 631.2931873185279),
    "zenodo_A100_GROMACS6": (1020.0, 0.0844942958801634, 59.24290703951512, 0.0005883407734361, -1.089977299271305, 647.9056195709627),
}


def _h(h=None):
    d = dict(DEFAULTS)
    if h:
        bad = set(h) - set(DEFAULTS)
        if bad:
            raise ValueError("parametros desconhecidos: %s" % sorted(bad))
        d.update(h)
    if d["lei_fuga"] not in LEIS_FUGA:
        raise ValueError("lei_fuga deve ser uma de %s" % (LEIS_FUGA,))
    for k, v in d.items():
        if k in _STR_KEYS:
            continue
        if isinstance(v, bool) or not (isinstance(v, (int, float)) and math.isfinite(v)):
            raise ValueError("%s deve ser numero finito (bool nao aceito)" % k)
    if not (d["tdp"] > 0 and d["tops"] > 0 and 0.0 < d["f_min"] < d["f_nom"]):
        raise ValueError("tdp, tops > 0 e 0 < f_min < f_nom")
    if not (0.0 < d["v_min"] <= d["v_nom"] and 0.0 < d["fv"] < 1.0 and d["kv"] >= 1.0 and d["beta"] >= 0.0):
        raise ValueError("0 < v_min <= v_nom; 0 < fv < 1; kv >= 1; beta >= 0")
    if not (0.0 <= d["fix"] and 0.0 <= d["leak"] and d["fix"] + d["leak"] < 1.0 and d["p_off"] >= 0.0):
        raise ValueError("fix, leak >= 0 com fix+leak < 1; p_off >= 0")
    if not (0.0 < d["eta_dab"] <= 1.0 and 0.0 < d["eta_pol"] <= 1.0):
        raise ValueError("eficiencias em (0, 1]")
    return d


def _perfil(perfil):
    if isinstance(perfil, (tuple, list)) and len(perfil) == 6:
        return tuple(float(x) for x in perfil)
    try:
        return PERFIS_EMPIRICOS[perfil]
    except (KeyError, TypeError):
        raise ValueError("perfil desconhecido: %r (opcoes: %s)" % (perfil, sorted(PERFIS_EMPIRICOS)))


def p_empirico(f, perfil):
    """P(f) por partes do perfil empirico [W]. Sem T_j e sem util (ver ressalvas em PERFIS_EMPIRICOS)."""
    ft, b1, c1, a2, b2, c2 = _perfil(perfil)
    return b1 * f + c1 if f <= ft else a2 * f * f + b2 * f + c2


def v_of_f(f, h=None):
    """V(f): piso v_min ate f_v = fv f_nom; depois linear ate v_nom em f_nom. Continua. [HIPOTESE DECLARADA]"""
    d = _h(h)
    if not (d["f_min"] - 1e-9 <= f <= d["f_nom"] + 1e-9):
        raise ValueError("f fora de [f_min, f_nom]")
    fv = d["fv"] * d["f_nom"]
    if f <= fv:
        return d["v_min"]
    return d["v_min"] + (d["v_nom"] - d["v_min"]) * (f - fv) / (d["f_nom"] - fv)


def _leak_w(v, tj, d):
    """Potencia de fuga [W] (escalar ou array em tj). exponencial: V I_leak(T); linear_v2: leak TDP (V/Vnom)^2 (1 + b_rel (T - T_ref))."""
    tj = np.asarray(tj, float)
    if d["lei_fuga"] == "exponencial":
        return v * (d["leak"] * d["tdp"] / d["v_nom"]) * (v / d["v_nom"]) ** (d["kv"] - 1.0) * np.exp(d["beta"] * (tj - d["t_ref"]))
    return d["leak"] * d["tdp"] * (v / d["v_nom"]) ** 2 * np.maximum(0.0, 1.0 + BETA_LIN_NY * (tj - d["t_ref"]))


def p_components(f, tj, util=1.0, h=None):
    d = _h(h)
    if not (0.0 <= util <= 1.0):
        raise ValueError("util deve estar em [0, 1]")
    if not (-100.0 <= tj <= 300.0):
        raise ValueError("tj fora de [-100, 300] C")
    v = v_of_f(f, d)
    p_fix = d["fix"] * d["tdp"]
    p_dyn = util * (1.0 - d["fix"] - d["leak"]) * d["tdp"] * (v / d["v_nom"]) ** 2 * (f / d["f_nom"])
    p_leak = float(_leak_w(v, tj, d))
    return {"v": v, "p_fix": p_fix, "p_dyn": p_dyn, "i_leak_A": p_leak / v, "p_leak": p_leak, "p_mod": p_fix + p_dyn + p_leak}


def p_mod(f, tj, util=1.0, h=None, perfil=None):
    """Potencia do modulo [W]. perfil=None: modelo fisico; perfil='zenodo_A100_...': P(f) empirico (exige util = 1; ignora tj)."""
    if perfil is None:
        return p_components(f, tj, util, h)["p_mod"]
    d = _h(h)
    if util != 1.0:
        raise ValueError("perfil empirico nao tem util (foi medido em carga fixa): use util = 1")
    if not (d["f_min"] - 1e-9 <= f <= d["f_nom"] + 1e-9):
        raise ValueError("f fora de [f_min, f_nom]")
    if not (-100.0 <= tj <= 300.0):
        raise ValueError("tj fora de [-100, 300] C")
    return p_empirico(f, perfil)


def perfil_monotono(perfil, h=None, n=1000):
    """True se P(f) do perfil e nao-decrescente em [f_min, f_nom] (necessario para a bisecao de f_for_power)."""
    d = _h(h)
    p = [p_empirico(float(f), perfil) for f in np.linspace(d["f_min"], d["f_nom"], n)]
    return all(p[i + 1] >= p[i] - 1e-9 for i in range(n - 1))


def f_for_power(p_target, tj, util=1.0, h=None, perfil=None):
    """Inverte P(f) em f por bissecao (P e nao-decrescente em f). Retorna (f_MHz, flag) com flag em {'ok','piso','teto'}."""
    d = _h(h)
    lo, hi = d["f_min"], d["f_nom"]
    if p_target <= p_mod(lo, tj, util, d, perfil):
        return lo, "piso"
    if p_target >= p_mod(hi, tj, util, d, perfil):
        return hi, "teto"
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if p_mod(mid, tj, util, d, perfil) < p_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), "ok"


def thermal_fixed_point(f, t_cold, rth, util=1.0, h=None, tol=1e-9, itmax=1000, perfil=None):
    """T_j = t_cold + rth P(f, T_j). rth em K/W por modulo [PENDENTE: vem do Marco 3]. Detecta fuga termica (runaway).
    A iteracao parte de t_cold e converge ao ponto fixo ESTAVEL, se existir (Bhat 2017: 0 ou 2 pontos fixos)."""
    d = _h(h)
    if rth < 0.0:
        raise ValueError("rth >= 0")
    tj = t_cold
    for k in range(itmax):
        p = p_mod(f, tj, util, d, perfil)
        new = t_cold + rth * p
        if new > 300.0:
            return {"tj": new, "p": p, "converged": False, "runaway": True, "iters": k}
        if abs(new - tj) < tol:
            tj = new
            p = p_mod(f, tj, util, d, perfil)
            return {"tj": tj, "p": p, "converged": True, "runaway": False, "iters": k, "resid": abs(t_cold + rth * p - tj)}
        tj = new
    return {"tj": tj, "p": p_mod(f, tj, util, d, perfil), "converged": False, "runaway": False, "iters": itmax}


def dp_dt(f, tj, util=1.0, h=None):
    """dP/dT_j [W/K]. exponencial: beta P_leak. linear_v2: leak TDP (V/Vnom)^2 b_rel (0 se o termo linear saturou em 0)."""
    d = _h(h)
    c = p_components(f, tj, util, d)
    if d["lei_fuga"] == "exponencial":
        return d["beta"] * c["p_leak"]
    if 1.0 + BETA_LIN_NY * (tj - d["t_ref"]) <= 0.0:
        return 0.0
    return d["leak"] * d["tdp"] * (c["v"] / d["v_nom"]) ** 2 * BETA_LIN_NY


def rth_critical(f, tj, util=1.0, h=None):
    """Estabilidade LOCAL: rth * dP/dT_j < 1. Retorna rth critico [K/W]. Condicao necessaria no ponto fixo, NAO suficiente para ele existir (ver rth_max_fixed_point)."""
    g = dp_dt(f, tj, util, h)
    return float("inf") if g == 0.0 else 1.0 / g


def _p_array_tj(f, ts, util, d):
    c = p_components(f, 80.0, util, d)          # v, p_fix e p_dyn nao dependem de T_j
    return c["p_fix"] + c["p_dyn"] + _leak_w(c["v"], ts, d)


def rth_max_fixed_point(f, t_cold, util=1.0, h=None, n=4001):
    """Maior rth [K/W] para o qual T_j = t_cold + rth P(f, T_j) ainda tem solucao em [t_cold, 300] C (0 ou 2 pontos fixos; Bhat 2017, Teo. 4.1).
    Existencia <=> max_T [T - t_cold - rth P(f,T)] >= 0. LIMITE: t_cold fixo, sem realimentacao do radiador (o acoplamento fecha no Modulo #7)."""
    d = _h(h)
    if not (-100.0 <= t_cold < 300.0):
        raise ValueError("t_cold fora de [-100, 300)")
    ts = np.linspace(t_cold, 300.0, n)
    p = _p_array_tj(f, ts, util, d)
    lo, hi = 0.0, 5.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if float(np.max(ts - t_cold - mid * p)) >= 0.0:
            lo = mid
        else:
            hi = mid
    return lo


def t_cold_max(f, rth, util=1.0, h=None, n=30001):
    """Maior t_cold [C] para o qual ainda existe ponto fixo com a rth dada: max_T [T - rth P(f,T)], T em [0, 300] C. Mesmo limite de rth_max_fixed_point."""
    d = _h(h)
    ts = np.linspace(0.0, 300.0, n)
    return float(np.max(ts - rth * _p_array_tj(f, ts, util, d)))


def heat_chain(p_ti, h=None):
    """P_bus = P_TI/(eta_dab eta_pol); Q_pol + Q_dab = P_bus - P_TI.  q_gen = P_TI + Q_perdas + Q_OISL (definicao do enunciado).
    q_aux_other e calor de bomba/avionica do legado, FORA da definicao do enunciado; q_node_total = q_gen + q_aux_other."""
    d = _h(h)
    if isinstance(p_ti, bool) or not (math.isfinite(p_ti) and p_ti >= 0.0):
        raise ValueError("p_ti >= 0")
    p48 = p_ti / d["eta_pol"]
    p400 = p48 / d["eta_dab"]
    q_perdas = p400 - p_ti
    return {"p_bus": p400, "q_pol": p48 - p_ti, "q_dab": p400 - p48, "q_perdas": q_perdas, "q_oisl": d["q_oisl"],
            "q_gen": p_ti + q_perdas + d["q_oisl"], "q_aux_other": d["q_aux_other"], "q_node_total": p_ti + q_perdas + d["q_oisl"] + d["q_aux_other"]}


def throughput_tops(n_act, f, util=1.0, h=None):
    """Escala linear em f (carga limitada por computo) [HIPOTESE DECLARADA]; cargas limitadas por memoria escalam menos."""
    d = _h(h)
    return n_act * d["tops"] * (f / d["f_nom"]) * util


def best_allocation(p_budget, tj, util=1.0, n_total=N_MOD_REF, h=None, perfil=None):
    """Maximiza a vazao com orcamento de potencia nos dies: escolhe n_act modulos ligados, igual f em todos, resto desligado (p_off).
    Busca exaustiva em n_act. Nao e o TEMS: e a referencia estatica de alocacao (Marco 5 faz a versao dinamica)."""
    d = _h(h)
    if not (math.isfinite(p_budget) and p_budget >= 0.0) or n_total < 1:
        raise ValueError("p_budget >= 0 e n_total >= 1")
    pmin, pmax = p_mod(d["f_min"], tj, util, d, perfil), p_mod(d["f_nom"], tj, util, d, perfil)
    best = None
    for n in range(1, int(n_total) + 1):
        per = (p_budget - (n_total - n) * d["p_off"]) / n
        if per < pmin - 1e-12:
            continue
        f, flag = f_for_power(min(per, pmax), tj, util, d, perfil)
        thr = throughput_tops(n, f, util, d)
        if best is None or thr > best["tops"] + 1e-12:
            used = n * p_mod(f, tj, util, d, perfil) + (n_total - n) * d["p_off"]
            best = {"feasible": True, "n_act": n, "f_MHz": f, "flag": flag, "tops": thr, "p_used_W": used,
                    "p_per_module_W": p_mod(f, tj, util, d, perfil), "tops_per_W": thr / used if used > 0 else float("nan")}
    return best if best else {"feasible": False, "p_min_modulo_W": pmin}


def allocation_common_f(p_budget, tj, util=1.0, n_total=N_MOD_REF, h=None, perfil=None):
    """Todos os n_total modulos LIGADOS, mesma f (hipotese do TEMS confirmada pelo usuario em 01/12/2026). Infactivel se p_budget/n_total < P(f_min)."""
    d = _h(h)
    if not (math.isfinite(p_budget) and p_budget >= 0.0) or n_total < 1:
        raise ValueError("p_budget >= 0 e n_total >= 1")
    per = p_budget / n_total
    pmin, pmax = p_mod(d["f_min"], tj, util, d, perfil), p_mod(d["f_nom"], tj, util, d, perfil)
    if per < pmin - 1e-12:
        return {"feasible": False, "p_min_total_W": n_total * pmin, "p_min_modulo_W": pmin}
    f, flag = f_for_power(min(per, pmax), tj, util, d, perfil)
    thr = throughput_tops(n_total, f, util, d)
    used = n_total * p_mod(f, tj, util, d, perfil)
    return {"feasible": True, "n_act": n_total, "f_MHz": f, "flag": flag, "tops": thr, "p_used_W": used,
            "p_per_module_W": used / n_total, "tops_per_W": thr / used if used > 0 else float("nan")}


# ---------------------------------------------------------------- consistencia com contrato e modelo_termico (I-02)
def verifica_consistencia_ia(contrato=None, mt=None, rtol=1e-9):
    """Compara DEFAULTS com o contrato e com as copias de modelo_termico (IA, BUS, Q_OISL). Lista vazia = consistente."""
    div = []
    d = DEFAULTS

    def cmp(nome, a, b):
        if not math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=0.0):
            div.append("%s: modelo_ia=%r != %s" % (nome, a, b))
    if contrato is not None:
        for kc, ki in (("eta_dab", "eta_dab"), ("eta_pol", "eta_pol"), ("tops_mod", "tops"), ("f_min", "f_min"), ("f_max", "f_nom"), ("q_oisl", "q_oisl")):
            cmp(ki, d[ki], contrato[kc])
        if not math.isclose(d["q_aux_other"] + d["q_oisl"], contrato["q_aux"], rel_tol=rtol):
            div.append("q_aux_other + q_oisl = %r != contrato['q_aux'] = %r" % (d["q_aux_other"] + d["q_oisl"], contrato["q_aux"]))
        if int(contrato["n_mod"]) != N_MOD_REF:
            div.append("N_MOD_REF=%r != contrato['n_mod']=%r" % (N_MOD_REF, contrato["n_mod"]))
    if mt is not None:
        ia = getattr(mt, "IA", None)
        if ia is None:
            div.append("modelo_termico.IA ausente")
        else:
            for k, v in ia.items():
                if k in d and not isinstance(v, str):
                    cmp(k, d[k], v)
                elif k not in d:
                    div.append("modelo_termico.IA[%r] sem equivalente em DEFAULTS" % k)
        bus = getattr(mt, "BUS", {})
        for k in ("eta_dab", "eta_pol"):
            if k in bus:
                cmp(k, d[k], bus[k])
        if hasattr(mt, "Q_OISL"):
            cmp("q_oisl", d["q_oisl"], mt.Q_OISL)
    return div


def compara_grade_com_modelo_termico(mt, fs=(300.0, 600.0, 900.0, 1200.0, 1410.0), tjs=(40.0, 60.0, 80.0, 100.0)):
    """Maior diferenca [W] entre P(f, T_j) deste modulo e mt.ia_p(f, T_j). A ASSINATURA de mt.ia_p nao foi lida: se a chamada falhar,
    devolve nota INCONCLUSIVO (nao e aprovacao)."""
    fn = getattr(mt, "ia_p", None)
    if fn is None:
        return {"max_dif_W": None, "nota": "INCONCLUSIVO: modelo_termico.ia_p ausente"}
    dif, n = 0.0, 0
    try:
        for f in fs:
            for tj in tjs:
                r = fn(f, tj)
                if isinstance(r, dict):
                    r = r.get("p_mod", r.get("p"))
                dif = max(dif, abs(float(r) - p_mod(f, tj)))
                n += 1
    except Exception as e:
        return {"max_dif_W": None, "nota": "INCONCLUSIVO: ia_p(f, tj) falhou (%s: %s)" % (type(e).__name__, str(e)[:80])}
    return {"max_dif_W": dif, "n": n, "nota": "ok" if dif < 1e-9 else "DIVERGE"}


# ---------------------------------------------------------------- testes embutidos
def test_calibracao_tdp():
    c = p_components(DEFAULTS["f_nom"], DEFAULTS["t_ref"], 1.0)
    assert abs(c["p_mod"] - DEFAULTS["tdp"]) < 1e-9, c
    assert abs(c["p_leak"] - DEFAULTS["leak"] * DEFAULTS["tdp"]) < 1e-9 and abs(N_MOD_REF * DEFAULTS["tdp"] - 40000.0) < 1e-9
    assert abs(p_mod(DEFAULTS["f_nom"], DEFAULTS["t_ref"], 1.0, {"lei_fuga": "linear_v2"}) - DEFAULTS["tdp"]) < 1e-9


def test_decomposicao_igual_formula_do_enunciado():
    c = p_components(900.0, 70.0, 0.8)
    v = v_of_f(900.0)
    assert abs(c["p_leak"] - v * c["i_leak_A"]) < 1e-12
    assert abs(c["p_mod"] - (c["p_fix"] + c["p_dyn"] + v * c["i_leak_A"])) < 1e-12


def test_escala_dinamica_v2f():
    a, b = p_components(700.0, 80.0), p_components(1200.0, 80.0)
    r = (b["v"] / a["v"]) ** 2 * (1200.0 / 700.0)
    assert abs(b["p_dyn"] / a["p_dyn"] - r) < 1e-12


def test_monotonia_e_continuidade():
    fs = np.linspace(DEFAULTS["f_min"], DEFAULTS["f_nom"], 400)
    v = [v_of_f(float(f)) for f in fs]
    assert all(v[i + 1] >= v[i] - 1e-15 for i in range(399)) and abs(v[0] - DEFAULTS["v_min"]) < 1e-12 and abs(v[-1] - DEFAULTS["v_nom"]) < 1e-12
    assert max(abs(v[i + 1] - v[i]) for i in range(399)) < 2e-3
    p = [p_mod(float(f), 80.0) for f in fs]
    assert all(p[i + 1] >= p[i] - 1e-12 for i in range(399))
    assert p_mod(900.0, 90.0) > p_mod(900.0, 70.0) and p_mod(900.0, 80.0, 1.0) > p_mod(900.0, 80.0, 0.5)


def test_inversao_ida_e_volta():
    for tj in (60.0, 80.0):
        for f in (400.0, 800.0, 1300.0):
            p = p_mod(f, tj)
            f2, flag = f_for_power(p, tj)
            assert abs(f2 - f) < 1e-6 and flag == "ok", (f, f2, flag)
    assert f_for_power(1.0, 80.0)[1] == "piso" and f_for_power(1e6, 80.0)[1] == "teto"


def test_ponto_fixo_termico():
    beta = DEFAULTS["beta"]
    r = thermal_fixed_point(1000.0, 60.0, 0.05)
    assert r["converged"], ("a_convergiu", r)
    assert r["resid"] < 1e-8, ("b_resid", r)
    assert abs(r["tj"] - (60.0 + 0.05 * r["p"])) < 1e-8, ("c_consistencia", r)
    assert 0.05 * beta * p_components(1000.0, r["tj"])["p_leak"] < 1.0, ("d_estabilidade_no_ponto_fixo", r)
    r2 = thermal_fixed_point(1410.0, 40.0, 0.05)
    assert r2["converged"], ("e_fnom_rth_moderado", r2)
    assert 0.05 * beta * p_components(1410.0, r2["tj"])["p_leak"] < 1.0, ("f_estabilidade_fnom", r2)
    r3 = thermal_fixed_point(1410.0, 40.0, 5.0 * rth_critical(1410.0, 80.0))
    assert r3["runaway"], ("g_rth_muito_alto_sem_ponto_fixo", r3)
    r4 = thermal_fixed_point(1410.0, 40.0, 0.5 * rth_critical(1410.0, 80.0))
    assert r4["runaway"] and not r4["converged"], ("h_sem_ponto_fixo_apesar_de_rth<rc_local", r4)


def test_existencia_do_ponto_fixo():
    for f, tc in ((1410.0, 40.0), (1410.0, 70.0), (300.0, 40.0)):
        rm = rth_max_fixed_point(f, tc)
        assert thermal_fixed_point(f, tc, 0.8 * rm)["converged"], (f, tc, rm)
        assert thermal_fixed_point(f, tc, 1.2 * rm)["runaway"], (f, tc, rm)
    assert 0.17 < rth_max_fixed_point(1410.0, 40.0) < 0.172
    assert 106.0 < t_cold_max(1410.0, 0.08) < 108.5
    assert abs(t_cold_max(1410.0, 0.0) - 300.0) < 1e-9


def test_lei_fuga_linear_v2():
    h = {"lei_fuga": "linear_v2"}
    assert abs(dp_dt(1410.0, 80.0, 1.0, h) - 0.20 * 400.0 * BETA_LIN_NY) < 1e-12
    assert p_mod(900.0, 100.0, 1.0, h) > p_mod(900.0, 60.0, 1.0, h)
    assert abs(rth_critical(1410.0, 80.0, 1.0, h) * dp_dt(1410.0, 80.0, 1.0, h) - 1.0) < 1e-12
    try:
        _h({"lei_fuga": "x"})
    except ValueError:
        return
    raise AssertionError("lei_fuga invalida deveria ser recusada")


def test_perfil_empirico():
    for nome in PERFIS_EMPIRICOS:
        assert perfil_monotono(nome), nome
    p = "zenodo_A100_AMBER5"
    assert abs(p_mod(300.0, 80.0, 1.0, None, p) - p_empirico(300.0, p)) < 1e-12
    assert p_mod(900.0, 20.0, 1.0, None, p) == p_mod(900.0, 150.0, 1.0, None, p)       # sem dependencia de T_j
    for f in (400.0, 900.0, 1300.0):
        f2, flag = f_for_power(p_mod(f, 80.0, 1.0, None, p), 80.0, 1.0, None, p)
        assert abs(f2 - f) < 1e-6 and flag == "ok"
    assert max(p_empirico(1410.0, k) for k in PERFIS_EMPIRICOS) < DEFAULTS["tdp"]
    for bad in (lambda: p_mod(900.0, 80.0, 0.5, None, p), lambda: p_mod(900.0, 80.0, 1.0, None, "inexistente"), lambda: p_mod(100.0, 80.0, 1.0, None, p)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("deveria recusar entrada invalida")
    assert best_allocation(18000.0, 80.0, 1.0, N_MOD_REF, None, p)["feasible"]


def test_alocacao_f_comum():
    r = allocation_common_f(18000.0, 80.0)
    assert r["feasible"] and abs(r["p_used_W"] - 18000.0) < 1e-6 and r["n_act"] == N_MOD_REF and 505.0 < r["f_MHz"] < 512.0, r
    assert not allocation_common_f(10000.0, 80.0)["feasible"]
    assert allocation_common_f(18000.0, 80.0)["tops"] < best_allocation(18000.0, 80.0)["tops"]


def test_fechamento_do_calor():
    p = 30000.0
    c = heat_chain(p)
    assert abs((c["p_bus"] - p) - (c["q_pol"] + c["q_dab"])) < 1e-9
    assert abs(c["q_gen"] - (p + c["q_perdas"] + c["q_oisl"])) < 1e-9 and abs(c["q_node_total"] - c["q_gen"] - c["q_aux_other"]) < 1e-9
    assert abs(c["p_bus"] - p / 0.9655) < 1e-9                              # eta_pol = 1.0 (I-01)
    assert abs(heat_chain(p, {"eta_pol": 0.90})["p_bus"] / c["p_bus"] - 1.0 / 0.90) < 1e-12


def test_alocacao_respeita_orcamento_e_monotonia():
    prev = -1.0
    for b in (16000.0, 18000.0, 25000.0, 33904.08, 40000.0):
        r = best_allocation(b, 80.0)
        assert r["feasible"] and r["p_used_W"] <= b + 1e-6, (b, r)
        assert r["tops"] >= prev - 1e-9, (b, r["tops"], prev)
        prev = r["tops"]
    assert not best_allocation(1000.0, 80.0, n_total=100)["feasible"] or best_allocation(1000.0, 80.0)["n_act"] < 100


def test_dominio():
    for bad in (lambda: p_mod(100.0, 80.0), lambda: p_mod(900.0, 80.0, 1.5), lambda: p_mod(900.0, 400.0), lambda: p_mod(900.0, 80.0, 1.0, {"x": 1}),
                lambda: p_mod(900.0, 80.0, 1.0, {"fix": 0.6, "leak": 0.5}), lambda: heat_chain(-1.0), lambda: best_allocation(-5.0, 80.0),
                lambda: p_mod(900.0, 80.0, 1.0, {"tdp": True}), lambda: heat_chain(True)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("deveria recusar entrada invalida")


def test_reprodutibilidade():
    assert best_allocation(18000.0, 80.0) == best_allocation(18000.0, 80.0)


def _cross_check():
    """Compara heat_chain com mb.load_chain COM as eficiencias do proprio modelo_barramento (os defaults divergem ate o Modulo #5)."""
    try:
        import modelo_barramento as mb
    except ImportError:
        return "SKIPPED (modelo_barramento.py ausente)"
    ep, ed = getattr(mb, "ETA_POL", None), getattr(mb, "ETA_DAB", None)
    if ep is None or ed is None:
        return "SKIPPED (modelo_barramento sem ETA_POL/ETA_DAB)"
    c, o = heat_chain(30000.0, {"eta_pol": ep, "eta_dab": ed}), mb.load_chain(30000.0)
    assert abs(c["p_bus"] - o["p_bus"]) < 1e-9 and abs(c["q_pol"] - o["q_pol"]) < 1e-9 and abs(c["q_dab"] - o["q_dab"]) < 1e-9
    nota = "" if abs(ep - DEFAULTS["eta_pol"]) < 1e-12 else " (defaults divergem: modelo_ia eta_pol=%g vs modelo_barramento ETA_POL=%g; alinhar no Modulo #5)" % (DEFAULTS["eta_pol"], ep)
    return "PASS" + nota


def test_conferencia_cruzada_com_modelo_barramento():
    assert _cross_check().split()[0] in ("PASS", "SKIPPED")


TESTS = [test_calibracao_tdp, test_decomposicao_igual_formula_do_enunciado, test_escala_dinamica_v2f, test_monotonia_e_continuidade, test_inversao_ida_e_volta,
         test_ponto_fixo_termico, test_existencia_do_ponto_fixo, test_lei_fuga_linear_v2, test_perfil_empirico, test_alocacao_f_comum, test_fechamento_do_calor,
         test_alocacao_respeita_orcamento_e_monotonia, test_dominio, test_reprodutibilidade]


def run_selftests():
    res = {}
    for f in TESTS:
        try:
            f()
            res[f.__name__] = "PASS"
        except AssertionError as e:
            res[f.__name__] = "FAIL: " + str(e)[:300]
        except Exception as e:
            res[f.__name__] = "ERROR " + type(e).__name__ + ": " + str(e)[:300]
    try:
        res["test_conferencia_cruzada_com_modelo_barramento"] = _cross_check()
    except Exception as e:
        res["test_conferencia_cruzada_com_modelo_barramento"] = "FAIL: " + type(e).__name__ + " " + str(e)[:300]
    return res


def run_report():
    d = _h()
    out = {"calibracao_modulo_W": p_components(d["f_nom"], d["t_ref"], 1.0)}
    rows = []
    for tj in (60.0, 80.0):
        for f in (300.0, 500.0, 700.0, 900.0, 1100.0, 1410.0):
            c = p_components(f, tj, 1.0)
            rows.append([tj, f, c["v"], c["p_dyn"], c["p_leak"], c["p_mod"], throughput_tops(1, f), throughput_tops(1, f) / c["p_mod"]])
    out["modulo_[Tj | f_MHz | V | P_dyn | P_leak | P_mod_W | TOPS | TOPS_por_W]"] = rows
    out["piso_modulo_W_[Tj=60,80]"] = [p_mod(d["f_min"], 60.0), p_mod(d["f_min"], 80.0)]
    budgets = {"sol_sustentavel_2c": 33904.08, "eclipse_18kW": 18000.0, "pico_40kW": 40000.0}
    al = {}
    for nome, b in budgets.items():
        al[nome] = {"tj80": best_allocation(b, 80.0), "tj60": best_allocation(b, 60.0), "f_comum_tj80": allocation_common_f(b, 80.0), "heat_80": heat_chain(min(b, 40000.0))}
    out["alocacao"] = al
    out["rth_critico_local_K_por_W_[f=fnom;Tj=80]"] = rth_critical(d["f_nom"], 80.0)
    out["existencia_ponto_fixo_rth_max_[f,t_cold]"] = {"%g|%g" % (f, tc): rth_max_fixed_point(f, tc) for f in (1410.0, 300.0) for tc in (40.0, 70.0)}
    out["t_cold_max_C_[rth=0.08]"] = {str(f): t_cold_max(f, 0.08) for f in (1410.0, 900.0, 300.0)}
    out["ponto_fixo_exemplos_[f=1410, rth=0.08]"] = {str(tc): thermal_fixed_point(1410.0, tc, 0.08) for tc in (50.0, 70.0)}
    sens = []
    for nome, h in (("base", {}), ("fix=0.10", dict(fix=0.10)), ("fix=0.30", dict(fix=0.30)), ("leak=0.10", dict(leak=0.10)), ("leak=0.35", dict(leak=0.35)),
                    ("v_min=0.60", dict(v_min=0.60)), ("v_min=0.72", dict(v_min=0.72)), ("kv=2", dict(kv=2.0)), ("fv=0.55", dict(fv=0.55)), ("fv=0.70", dict(fv=0.70)),
                    ("fv=0.70 fix=0.10 leak=0.10", dict(fv=0.70, fix=0.10, leak=0.10)), ("lei linear_v2", dict(lei_fuga="linear_v2")), ("p_off=50 W", dict(p_off=50.0))):
        r = best_allocation(18000.0, 80.0, 1.0, N_MOD_REF, h)
        sens.append([nome, p_mod(d["f_min"], 80.0, 1.0, h), f_for_power(180.0, 80.0, 1.0, h)[0], r.get("n_act"), r.get("f_MHz"), r.get("tops")])
    out["sensibilidade_OAT_[caso | piso_W | f_MHz_p/_180W | n_act_18kW | f_MHz_18kW | TOPS_18kW]"] = sens
    lin = {}
    for f in (300.0, 900.0, 1410.0):
        for tj in (60.0, 80.0, 100.0):
            a, b = p_mod(f, tj), p_mod(f, tj, 1.0, {"lei_fuga": "linear_v2"})
            lin["f=%g|Tj=%g" % (f, tj)] = [round(a, 2), round(b, 2), round(100 * (b / a - 1.0), 2)]
    out["lei_exponencial_vs_linear_v2_[exp_W, lin_W, dif_%]"] = lin
    emp = []
    for nome in PERFIS_EMPIRICOS:
        a = best_allocation(18000.0, 80.0, 1.0, N_MOD_REF, None, nome)
        emp.append([nome, p_empirico(300.0, nome), p_empirico(900.0, nome), p_empirico(1410.0, nome), perfil_monotono(nome), a.get("n_act"), a.get("f_MHz"), a.get("tops")])
    out["perfis_empiricos_[nome | P300 | P900 | P1410 | monotono | n_act_18kW | f_18kW | TOPS_18kW]"] = emp
    out["P_bus_30kW_eta_pol_1.0_vs_0.90_W"] = [heat_chain(30000.0)["p_bus"], heat_chain(30000.0, {"eta_pol": 0.90})["p_bus"]]
    out["legado_80dies_x_250TOPS_TOPS"] = 80 * 250.0
    out["novo_100_modulos_x_624_TOPS_INT8_denso_TOPS"] = N_MOD_REF * d["tops"]
    return out


if __name__ == "__main__":
    tests = run_selftests()
    falhas = {k: v for k, v in tests.items() if not (v.startswith("PASS") or v.startswith("SKIPPED"))}
    if falhas:
        raise RuntimeError("TESTES FALHARAM: " + json.dumps(falhas, ensure_ascii=False))
    print(json.dumps({"testes": tests, "relatorio": run_report()}, indent=1, default=float, ensure_ascii=False))
