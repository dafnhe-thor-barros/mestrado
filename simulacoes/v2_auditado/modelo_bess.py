"""modelo_bess.py -- Marco 2c: BESS em nivel macro de energia (d SoC/dt, rendimentos, janela de SoC, limite de taxa C, dimensionamento por eclipse).
Celula de referencia: Saft VES 16 [FONTE: datasheet Doc. n 33026-2-0926, lido em texto e imagem; celula vendida so em modulos/baterias].
Etiquetas: [FONTE] | [LEITURA GRAFICA] (valor lido em grafico, +-incerteza de leitura) | [CALCULADO] | [HIPOTESE DECLARADA] (com sensibilidade) | [PENDENTE] | [DADO AUSENTE] | [LEGADO].
Fronteira (sem dupla contagem): os rendimentos do conversor bidirecional (eta_bd) e dos estagios 400->48->0.8 V pertencem ao Marco 2b e sao repetidos aqui como
parametros (mesmos valores); eta_ch / eta_dis sao SO da bateria (terminais -> energia quimica). Nao ha I2R separado.
NAO modela: OCV(SoC), tensao terminal, resistencia interna, circuito DP, AUKF, temperatura/aquecedor (Marco 3), penumbra (PV=0 no eclipse), dependencia de eta_dis com a
corrente (ver plausibilidade_i2r), perdas resistivas do barramento (modelo_barramento). Nao validado experimentalmente. Autocontido (numpy).

REVISAO MODULO #6 (01/12/2026) -- achados S-01..S-09, decisoes do usuario:
 S-01  PAR['eta_pol'] = 1.0 (era 0.90; = contrato PROJETO_1P0, modelo_termico.BUS e modelo_barramento). O legado 0.90 vira PAR_LEGADO_2B_0P90 (so regressao).
       Efeito medido: 19 ramos / 2.052 celulas / 235,98 kg / 32.051,76 Wh BOL / P_TI sol 38.176,18 W (com 0.90: 21 ramos, 2.268 celulas, 260,82 kg, 35.431,77 Wh, 33.904,08 W).
 S-02  verifica_consistencia_bess(contrato, mt, mb) e conferencia cruzada com modelo_barramento.orbit_budget COM perdas da bateria (o _cross_check antigo comparava
       so o caso ideal eta_ch = eta_dis = 1 e quebraria apos o Modulo #5). A fusao das duas implementacoes fica para o Modulo #7.
 S-03  FADE_EOL = 0.20 mantido [HIPOTESE DECLARADA] conservadora (decisao do usuario). fade_sensibilidade() + FADE_PREVOT_60K (leitura grafica de Prevot et al. 2017).
 S-04  eta_ch = 0.995 e eta_dis = 0.97 mantidos [HIPOTESE DECLARADA]. plausibilidade_i2r(): teste de ordem de grandeza com R = 30..38 mOhm (leitura grafica, Prevot 2017).
 S-05  e_cell_wh(T_c, c_rate) OPT-IN [LEITURA GRAFICA do datasheet Saft]; o padrao continua E_CELL_WH = 16,2 Wh. size_bess/max_ti_ecl/simulate aceitam e_cell_wh.
 S-06  CHG_C_RATE_LEO = C/2,5 mantido (datasheet, LEO 20% DOD); CHG_C_RATE_PREVOT_TAB2 registra que Prevot et al. associam C/5 a 20% DoD (fontes divergem). taxas_c() informa a folga.
 S-07  I_DIS_MAX_A: leitura ambigua ('Continuous ~2 s pulse 20 A'); taxas_c() reporta a margem contra 20 A sob a leitura mais restritiva.
 S-08  __main__ sem 'result'; bool rejeitado nas validacoes. S-09  test_modelo_bess.py (regressao do contrato, consistencia, sensibilidades).
FONTES LIDAS: datasheet Saft VES 16 (texto + 2 graficos); Prevot, Borthomieu, Ligneel, Hague, Peres, Cenac-Morthe (Saft/CNES), E3S Web Conf. 16, 06005 (ESPC 2016), pp.1-7 (a lista do
 usuario o chama 'Chami et al. 2017': autoria INCORRETA); registro NTRS 20090023862 (McKissock, Loyselle, Vogel, NASA/TM-2009-215751): so o REGISTRO, PDF NAO lido;
 registro OSTI 5913742 (Bernardi, Pawlikowski, Newman 1985): so o resumo. NAO LIDOS: Sabbah/Bang 2023, Ali 2025, Shrivastava arXiv:2101.05435, NASA-STD-4005, Jun 2012, NASA TFAWS 2020.
 O ID NTRS 20210023692 (NASA/TM-20210023692 da lista antiga) NAO e sobre baterias.
"""
import math
import json
import types
import numpy as np
from scipy.interpolate import PchipInterpolator as PCHIP

# ---------------------------------------------------------------- celula VES 16 [FONTE: datasheet Saft, lido]
V_CELL_NOM = 3.6            # V, tensao nominal

OCV_PROFILES = {
    None: None,
    "ves16_ocv_low": {
        "soc": [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00],
        "v": [3.000, 3.267, 3.361, 3.414, 3.456, 3.487, 3.516, 3.542, 3.565, 3.586,
              3.611, 3.637, 3.677, 3.720, 3.767, 3.815, 3.862, 3.910, 3.963, 4.020, 4.100],
        "fonte": "Proxy Saft VL34570 xlr C/5 @ 20C, recortado 3.0-4.1 V [HIPOTESE DECLARADA]",
    },
    "ves16_ocv_high": {
        "soc": [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00],
        "v": [3.000, 3.313, 3.409, 3.457, 3.495, 3.524, 3.551, 3.572, 3.593, 3.609,
              3.629, 3.657, 3.692, 3.735, 3.779, 3.822, 3.866, 3.909, 3.963, 4.020, 4.100],
        "fonte": "Proxy Saft MP176065 xtd C/8 @ 25C, recortado 3.0-4.1 V [HIPOTESE DECLARADA]",
    },
    "ves16_ocv_nom": {
        "soc": [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00],
        "v": [3.000, 3.290, 3.385, 3.436, 3.476, 3.506, 3.534, 3.557, 3.579, 3.598,
              3.620, 3.651, 3.685, 3.728, 3.773, 3.819, 3.864, 3.910, 3.963, 4.020, 4.100],
        "fonte": "Media PCHIP entre VL34570 e MP176065, recortado 3.0-4.1 V [HIPOTESE DECLARADA]",
    },
    "nca18650_ocv": {
        "soc": [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00],
        "v": [3.000, 3.312, 3.354, 3.414, 3.476, 3.521, 3.552, 3.578, 3.603, 3.630,
              3.659, 3.696, 3.749, 3.795, 3.836, 3.874, 3.911, 3.953, 4.003, 4.056, 4.100],
        "fonte": "Zenodo 8369275 NCR18650B pseudo-OCV media carga/descarga 0.05C, recortado 3.0-4.1 V [HIPOTESE DECLARADA]",
    },
    "nca18650_ocv_ch": {
        "soc": [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00],
        "v": [3.000, 3.367, 3.391, 3.440, 3.499, 3.546, 3.575, 3.600, 3.624, 3.649,
              3.678, 3.713, 3.764, 3.808, 3.845, 3.882, 3.917, 3.955, 4.001, 4.052, 4.100],
        "fonte": "Zenodo 8369275 NCR18650B pseudo-OCV carga 0.05C [HIPOTESE DECLARADA]",
    },
    "nca18650_ocv_dc": {
        "soc": [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00],
        "v": [3.000, 3.268, 3.321, 3.391, 3.451, 3.497, 3.530, 3.557, 3.583, 3.609,
              3.640, 3.678, 3.734, 3.783, 3.826, 3.865, 3.904, 3.951, 4.005, 4.056, 4.100],
        "fonte": "Zenodo 8369275 NCR18650B pseudo-OCV descarga 0.05C [HIPOTESE DECLARADA]",
    },
}


def ocv_voltage(soc, profile):
    """Retorna tensao de celula para o SoC dado. profile=None => V_CELL_NOM."""
    if profile is None:
        return V_CELL_NOM
    p = OCV_PROFILES[profile]
    # clamp para evitar extrapolacao
    s = float(np.clip(soc, 0.0, 1.0))
    return float(PCHIP(p["soc"], p["v"])(s))


def cell_voltage_limits(E, e_cap, ocv_profile, i_cell=0.0, r_int_mohm=0.0):
    """Retorna (V_cell_ocv, V_cell_term) para o SoC quimico dado.
       i_cell > 0 descarrega => V_term = OCV - I*Rint
       i_cell < 0 carrega   => V_term = OCV + I*Rint (simplificado)
    """
    soc = float(np.clip(E / e_cap, 0.0, 1.0)) if e_cap > 0 else 0.0
    ocv = ocv_voltage(soc, ocv_profile)
    r = r_int_mohm * 1e-3
    v_term = ocv - i_cell * r
    return ocv, v_term
C_CELL_AH = 4.5             # Ah, C/1.5, 4.1 V/3 V, 20 C
V_CELL_MAX = 4.1            # V, tensao maxima de carga
V_CELL_MIN = 2.7            # V, limite inferior de descarga continua (0 a +45 C)
M_CELL_KG = 0.115           # kg, massa maxima
SPEC_E_MIN_WH_KG = 140.0    # Wh/kg, energia especifica minima
E_DENS_WH_L = 314.0         # Wh/l
I_DIS_MAX_A = 20.0          # A, "Continuous ~2 s pulse 20 A": texto ambiguo (continua e/ou pulso de ~2 s) -> checagem sob a leitura mais restritiva
LEO_CYCLES_AT_40DOD = 60000  # ciclos LEO a 40% DOD (declaracao do fabricante)
CHG_C_RATE_LEO = 1.0 / 2.5  # corrente continua de carga recomendada a 20 C, LEO (20% DOD): C/2.5 [FONTE: datasheet]
CHG_C_RATE_PREVOT_TAB2 = {0.20: 1.0 / 5.0, 0.30: 1.0 / 3.0, 0.40: 1.0 / 2.5, 0.50: 1.0 / 2.0}   # [FONTE: Prevot et al. 2017, Tab. 2, texto lido] DoD -> corrente de carga (65 min)
T_CHG_C = (10.0, 35.0)      # temperatura de carga [C]
T_DIS_C = (0.0, 40.0)       # temperatura de descarga [C]
E_CELL_WH = V_CELL_NOM * C_CELL_AH   # [CALCULADO] 16.2 Wh (padrao; ver e_cell_wh para a variacao com T e taxa)
R_INT_PREVOT_MOHM = (30.0, 38.0)     # [LEITURA GRAFICA] resistencia interna da celula, 0% DoD, 20 C, 5 s (Prevot 2017, Figs. 2, 11, 19); so para plausibilidade

# Energia por celula [Wh] -- [LEITURA GRAFICA, +-0.3 Wh] do grafico 'Capacity versus discharge current' do datasheet Saft (EOCV 4.1 V).
_E_T_C2 = ((-20.0, 12.8), (-10.0, 13.9), (0.0, 14.6), (20.0, 16.3), (40.0, 17.6), (50.0, 17.8))   # curva C/2, por temperatura
_E_RATE_20C = ((0.2, 17.1), (0.5, 16.3), (1.0, 15.6), (2.0, 15.1))                                # a 20 C, por taxa (C/5, C/2, C, 2C)
_E_REF = 16.3                                                                                      # ponto de referencia (20 C, C/2)

# Capacidade disponivel extrapolada a 60.000 ciclos LEO / capacidade inicial -- [LEITURA GRAFICA] de Prevot et al. 2017 (texto: ~6% de perda a EOCV 3.9 V;
# +2% de 20 a 30% DoD; +9% de 20 a 40%; +7% de 40 a 50%; +7% de 20 a 30 C). A CONFERIR contra as figuras do artigo antes de citar no LaTeX.
FADE_PREVOT_60K = {"20%DoD_20C_EOCV3.9V": 0.93, "20%DoD_20C_EOCV4.05V": 0.87, "30%DoD_20C": 0.85, "20%DoD_30C": 0.80, "40%DoD_20C": 0.78, "50%DoD_20C": 0.71}

# ---------------------------------------------------------------- hipoteses de projeto
SOC_MIN, SOC_MAX = 0.70, 0.95   # janela util [decisao do usuario]
FADE_EOL = 0.20     # [HIPOTESE DECLARADA] perda de capacidade no EOL; decisao do usuario (01/12/2026): manter 0,20, conservador frente a 0,13-0,15 (20 C, 20-30% DoD)

BESS_LIFE_PROFILES = {
    None: {"fade": FADE_EOL, "r_int_factor": 1.0, "desc": "parametros avulsos do contrato"},
    "bess_bol": {"fade": 0.00, "r_int_factor": 1.0, "desc": "Beginning of Life; R_int ~35 mOhm"},
    "bess_mol": {"fade": 0.10, "r_int_factor": 1.5, "desc": "Middle of Life; R_int ~1.5x BOL"},
    "bess_eol": {"fade": 0.20, "r_int_factor": 2.0, "desc": "End of Life; R_int ~2x BOL [HIPOTESE DECLARADA]"},
}
R_INT_REF_MOHM = 35.0  # [HIPOTESE DECLARADA] referencia BOL: Prevot et al. 2017 ~30-38 mOhm; Small GEO <=35 mOhm
N_SER = 108         # [HIPOTESE DECLARADA] celulas em serie (herdado do legado 108S): V_pack = 388.8 V nominal, 291.6..442.8 V
MISSION_YEARS = 10.0  # [LEGADO] vida de projeto, sem fonte
Q_AUX_FRAC = 903.2 / 1000.0   # [LEGADO 4_1] fracao de P_aux que vira calor interno
PAR = {"eta_buck": 0.91, "eta_dab": 0.9655, "eta_pol": 1.0, "eta_bd": 0.97, "p_aux": 1000.0, "p_pv_out": 50000.0,   # valores do Marco 2b (hipoteses); eta_pol = 1.0 (S-01)
       "eta_ch": 0.995, "eta_dis": 0.97}   # [HIPOTESE DECLARADA] valores do legado 3_1/3_3 (sem fonte; datasheet nao informa eficiencia)
PAR_LEGADO_2B_0P90 = dict(PAR, eta_pol=0.90)   # [LEGADO] so para regressao do Marco 2b confirmado localmente
T_ORB_KEPLER_S = 5926.379071134441   # s [CALCULADO] modelo_orbital, periodo='kepler' (contrato/LaTeX)
T_ECL_CONTRATO_S = 1105.3908         # s [CALCULADO] eclipse maximo anual, LTAN 18 h (contrato/LaTeX)
REF_CONTRATO = {"n_par": 19, "n_cells": 2052, "mass_kg": 235.98, "E_req_BOL_Wh": 32051.76, "P_TI_sun_W": 38176.18, "L_ecl_bus_W": 19643.19, "dod_eol": 0.2410}


def _isnum(x):
    return (not isinstance(x, bool)) and isinstance(x, (int, float, np.floating, np.integer))


def _par(par=None):
    p = dict(PAR)
    if par:
        bad = set(par) - set(PAR)
        if bad:
            raise ValueError("parametros desconhecidos: %s" % sorted(bad))
        p.update(par)
    for k in ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "eta_ch", "eta_dis"):
        if not (_isnum(p[k]) and 0.0 < p[k] <= 1.0):
            raise ValueError("%s deve estar em (0, 1] (recebido %r)" % (k, p[k]))
    for k in ("p_aux", "p_pv_out"):
        if not (_isnum(p[k]) and math.isfinite(p[k]) and p[k] >= 0.0):
            raise ValueError("%s deve ser finito e >= 0 (recebido %r)" % (k, p[k]))
    return p


def _ecell(e_cell_wh):
    e = E_CELL_WH if e_cell_wh is None else e_cell_wh
    if not (_isnum(e) and math.isfinite(e) and e > 0.0):
        raise ValueError("e_cell_wh deve ser finito e > 0 (recebido %r)" % (e,))
    return float(e)


def mission_cycles(T, years=MISSION_YEARS):
    """N = anos x 365.25 x 86400 / T  [CALCULADO]"""
    return years * 365.25 * 86400.0 / T


def e_cell_wh(T_c=20.0, c_rate=0.5):
    """S-05 (OPT-IN). Energia por celula [Wh] em funcao da temperatura e da taxa de descarga, [LEITURA GRAFICA] do datasheet Saft (+-0,3 Wh):
    E = E_CELL_WH * f_T(T)/f_T(20) * f_rate(c)/f_rate(C/2), com interpolacao linear em T e linear em log(c). Em (20 C, C/2) devolve exatamente 16,2 Wh.
    Dominio: T em [-20, 50] C; c_rate em [0,2; 2]. A temperatura de operacao do BESS depende do Marco 3 (nao modelada). Fora das janelas do datasheet
    (carga +10..+35 C; descarga 0..+40 C) o valor e so informativo (ver janela_operacao)."""
    if not (_isnum(T_c) and -20.0 <= T_c <= 50.0):
        raise ValueError("T_c fora de [-20, 50] C")
    if not (_isnum(c_rate) and 0.2 <= c_rate <= 2.0):
        raise ValueError("c_rate fora de [0.2, 2.0]")
    ts, es = zip(*_E_T_C2)
    rs, er = zip(*_E_RATE_20C)
    ft = float(np.interp(T_c, ts, es)) / _E_REF
    fr = float(np.interp(math.log(c_rate), np.log(rs), er)) / _E_REF
    return E_CELL_WH * ft * fr


def janela_operacao(T_c):
    """True/False para as janelas de temperatura do datasheet: {'carga': +10..+35 C, 'descarga': 0..+40 C}."""
    return {"carga": T_CHG_C[0] <= T_c <= T_CHG_C[1], "descarga": T_DIS_C[0] <= T_c <= T_DIS_C[1]}


def analytic_orbit(t_ecl, T, p_ti_ecl, par=None):
    """Regime periodico. Eclipse: L_ecl = P_TI/(eta_dab eta_pol) + P_aux; s_out = L_ecl/eta_bd; E_quim = s_out t_ecl/eta_dis.
    Sol: excedente no barramento S = L_ecl t_ecl / (eta_ch eta_dis eta_bd^2 t_sun)  (carga = descarga);
    L_sun = eta_buck P_pv - S ;  P_TI_sun = (L_sun - P_aux) eta_dab eta_pol.  Com eta_ch = eta_dis = 1 reduz-se ao Marco 2b. [CALCULADO]"""
    p = _par(par)
    if not (_isnum(t_ecl) and _isnum(T) and 0.0 <= t_ecl < T) or not (_isnum(p_ti_ecl) and math.isfinite(p_ti_ecl) and p_ti_ecl >= 0.0):
        raise ValueError("t_ecl deve estar em [0, T) e p_ti_ecl >= 0")
    t_sun = T - t_ecl
    chain = p["eta_dab"] * p["eta_pol"]
    l_ecl = p_ti_ecl / chain + p["p_aux"]
    s_out = l_ecl / p["eta_bd"]
    e_chem_out = s_out * t_ecl / p["eta_dis"] / 3600.0
    surplus = l_ecl * t_ecl / (p["eta_ch"] * p["eta_dis"] * p["eta_bd"] ** 2 * t_sun)
    l_sun = p["eta_buck"] * p["p_pv_out"] - surplus
    return {"L_ecl_bus_W": l_ecl, "s_out_W": s_out, "E_chem_out_Wh": e_chem_out, "S_bus_W": surplus,
            "P_TI_sun_sust_W": max(0.0, (l_sun - p["p_aux"]) * chain), "viavel_sol": bool(l_sun >= p["p_aux"])}


def apply_n_par_fault(bess, n_par_new):
    """Atualiza bess quando n_par muda (string aberta)."""
    if n_par_new == bess["n_par"]:
        return bess
    bess = dict(bess)
    n_ser = bess.get("n_ser", N_SER)
    bess["n_par"] = n_par_new
    bess["n_cells"] = n_ser * n_par_new
    return bess


def resolve_life_profile(c):
    """Retorna (fade, r_int_factor) a partir do contrato, respeitando life_profile."""
    lp = c.get("life_profile")
    if lp is None:
        return c["fade"], c["r_int_factor"]
    prof = BESS_LIFE_PROFILES[lp]
    return prof["fade"], prof["r_int_factor"]


def terminal_fade_factor(cycles_equivalent, life_profile=None, cycles_eol=LEO_CYCLES_AT_40DOD):
    """Retorna (cap_rem_frac, r_int_mult) com base em ciclos equivalentes acumulados.
    - life_profile=None: neutro -> (1.0 - FADE_EOL, 1.0) quando cycles_equivalent=0 ou usa perfil avulso.
      Para neutralidade estrita com o codigo antigo: retorna (1.0, 1.0) quando life_profile is None e cycles_equivalent == 0.
    - Com life_profile ativo ('bess_bol', 'bess_mol', 'bess_eol'): combina o piso do perfil com degradacao
      monotonica sqrt(cycles/cycles_eol) (modelo SEI/difusao, [HIPOTESE DECLARADA]).
    """
    cyc = max(0.0, float(cycles_equivalent))
    if life_profile is None:
        if cyc == 0.0:
            return 1.0, 1.0
        frac = math.sqrt(cyc / max(float(cycles_eol), 1.0))
        cap_rem = max(0.50, 1.0 - FADE_EOL * frac)
        r_mult = 1.0 + 1.0 * frac
        return cap_rem, r_mult
    prof = BESS_LIFE_PROFILES[life_profile]
    base_fade = prof["fade"]
    base_rmult = prof["r_int_factor"]
    frac = math.sqrt(cyc / max(float(cycles_eol), 1.0))
    cap_rem = max(0.50, (1.0 - base_fade) * (1.0 - 0.10 * frac))
    r_mult = base_rmult * (1.0 + 0.50 * frac)
    return cap_rem, r_mult


def size_bess(t_ecl, T, p_ti_ecl, par=None, fade=FADE_EOL, n_ser=N_SER, continuous=False, e_cell_wh=None):
    """Capacidade no EOL tal que a energia quimica do eclipse ocupe a janela: E_cap_EOL = E_quim/(SOC_MAX-SOC_MIN);
    BOL = EOL/(1-fade); n_par = ceil(E_BOL/(n_ser E_cel)).  Massa = so celulas (massa maxima do datasheet), sem modulo/estrutura.
    e_cell_wh (S-05): energia por celula [Wh] (padrao E_CELL_WH = 16,2); use e_cell_wh(T, c) do modulo para a sensibilidade."""
    if isinstance(par, dict) and par.get("life_profile") is not None and fade == FADE_EOL:
        fade, _ = resolve_life_profile(par)
    if not (_isnum(fade) and 0.0 <= fade < 1.0):
        raise ValueError("fade deve estar em [0, 1)")
    ec = _ecell(e_cell_wh)
    a = analytic_orbit(t_ecl, T, p_ti_ecl, par)
    e_eol = a["E_chem_out_Wh"] / (SOC_MAX - SOC_MIN)
    e_bol = e_eol / (1.0 - fade)
    n_par_real = e_bol / (n_ser * ec)
    n_par = n_par_real if continuous else max(1, math.ceil(n_par_real - 1e-12))
    n_cells = n_ser * n_par
    return {"n_ser": n_ser, "n_par": n_par, "n_par_real": n_par_real, "n_cells": n_cells, "fade": fade, "e_cell_wh": ec, "E_req_EOL_Wh": e_eol, "E_req_BOL_Wh": e_bol,
            "E_inst_BOL_Wh": n_cells * ec, "mass_cells_kg": n_cells * M_CELL_KG,
            "dod_eol": a["E_chem_out_Wh"] / (n_cells * ec * (1.0 - fade)), "dod_bol": a["E_chem_out_Wh"] / (n_cells * ec),
            "P_TI_sun_sust_W": a["P_TI_sun_sust_W"], "L_ecl_bus_W": a["L_ecl_bus_W"]}


def max_ti_ecl(t_ecl, n_cells, par=None, fade=FADE_EOL, e_cell_wh=None):
    """TI maxima no eclipse para um BESS dado (janela inteira usada). Retorna (P_TI_W, aux_atendido)."""
    if isinstance(par, dict) and par.get("life_profile") is not None and fade == FADE_EOL:
        fade, _ = resolve_life_profile(par)
    p = _par(par)
    ec = _ecell(e_cell_wh)
    e_chem = (SOC_MAX - SOC_MIN) * n_cells * ec * (1.0 - fade)
    l = e_chem * 3600.0 * p["eta_dis"] * p["eta_bd"] / t_ecl
    return max(0.0, (l - p["p_aux"]) * p["eta_dab"] * p["eta_pol"]), bool(l >= p["p_aux"])


def taxas_c(bess, t_ecl, T, p_ti_ecl, par=None, ocv_profile=None, soc_ref=0.825):
    """S-06/S-07. Correntes medias por celula no eclipse (descarga) e no sol (carga), e as folgas contra os limites do datasheet.
    c_dis, c_chg em multiplos de C_CELL_AH (nominal BOL). folga_c_chg = (C/2,5)/c_chg; margem_i_dis_20A = 20 A / i_dis (leitura mais restritiva de 'Continuous ~2 s pulse 20 A')."""
    p = _par(par)
    a = analytic_orbit(t_ecl, T, p_ti_ecl, par)
    v_pack = bess["n_ser"] * ocv_voltage(soc_ref, ocv_profile)
    i_dis = a["s_out_W"] / v_pack / bess["n_par"]
    i_chg = p["eta_bd"] * a["S_bus_W"] / v_pack / bess["n_par"]
    c_dis, c_chg = i_dis / C_CELL_AH, i_chg / C_CELL_AH
    return {"i_dis_A": i_dis, "c_dis": c_dis, "i_chg_A": i_chg, "c_chg": c_chg,
            "folga_c_chg": CHG_C_RATE_LEO / c_chg if c_chg > 0.0 else float("inf"),
            "margem_i_dis_20A": I_DIS_MAX_A / i_dis if i_dis > 0.0 else float("inf"),
            "Ah_carga_por_celula": i_chg * (T - t_ecl) / 3600.0}


def plausibilidade_i2r(i_a, r_mohm):
    """S-04: teste de ORDEM DE GRANDEZA (nao validacao): eta_I2R = 1 - I R / V_nom por celula. R em mOhm (30..38, leitura grafica de Prevot 2017, 0% DoD, 20 C, 5 s).
    Nao substitui eta_ch/eta_dis do contrato: R depende de SoC, T e corrente [DADO AUSENTE]."""
    if not (_isnum(i_a) and i_a >= 0.0 and _isnum(r_mohm) and r_mohm >= 0.0):
        raise ValueError("i_a >= 0 e r_mohm >= 0")
    return 1.0 - i_a * (r_mohm * 1e-3) / V_CELL_NOM


def fade_sensibilidade(t_ecl, T, p_ti_ecl, par=None, tabela=None):
    """S-03: n_par e energia nominal para cada fade da tabela (padrao: FADE_PREVOT_60K, fade = 1 - capacidade retida) mais o fade do contrato."""
    tab = FADE_PREVOT_60K if tabela is None else tabela
    rows = []
    for nome, cap in tab.items():
        s = size_bess(t_ecl, T, p_ti_ecl, par, fade=1.0 - cap)
        rows.append([nome, 1.0 - cap, s["n_par_real"], s["n_par"], s["E_req_BOL_Wh"]])
    s = size_bess(t_ecl, T, p_ti_ecl, par)
    rows.append(["contrato (fade %.2f)" % FADE_EOL, FADE_EOL, s["n_par_real"], s["n_par"], s["E_req_BOL_Wh"]])
    return rows


def simulate(bess, t_ecl, T, n_orb=10, dt=10.0, p_ti_sun_req=40000.0, p_ti_ecl_req=18000.0, par=None, soc0=SOC_MAX,
             life="eol", c_rate_chg=CHG_C_RATE_LEO, return_records=False, ocv_profile=None):
    """d E/dt = eta_ch s_chg - s_dis/eta_dis  [W], E em Wh, SoC = E/E_cap. Eclipse: PV = 0 (sem penumbra). Politica de despacho (NAO e TEMS, nao otimiza nada):
    atende a TI pedida; se a energia acima de SOC_MIN nao cobre o restante do eclipse, REDUZ a TI de forma uniforme (racionamento: energia disponivel
    / tempo restante de eclipse, que a geometria orbital fornece). P_aux so falha se a bateria nao cobre nem P_aux.
    Carga limitada por headroom ate SOC_MAX e por c_rate_chg; o que sobra e curtailment do arranjo. Discretizacao: fase do eclipse por ponto medio do passo.
    bess pode trazer 'e_cell_wh' (S-05); sem ele usa E_CELL_WH."""
    p = _par(par)
    if not (dt > 0.0 and T > 0.0 and 0.0 <= t_ecl < T and n_orb >= 1):
        raise ValueError("dt, T > 0; t_ecl em [0, T); n_orb >= 1")
    if not (SOC_MIN - 1e-12 <= soc0 <= SOC_MAX + 1e-12):
        raise ValueError("soc0 fora da janela")
    for nm, v in (("p_ti_sun_req", p_ti_sun_req), ("p_ti_ecl_req", p_ti_ecl_req)):
        if not (_isnum(v) and math.isfinite(v) and v >= 0.0):
            raise ValueError("%s deve ser finito e >= 0" % nm)
    n_ser, n_par = bess["n_ser"], bess["n_par"]
    ec = _ecell(bess.get("e_cell_wh"))
    f_life = (1.0 - bess["fade"]) if life == "eol" else 1.0
    e_cap = n_ser * n_par * ec * f_life
    e_min, e_max = SOC_MIN * e_cap, SOC_MAX * e_cap
    i_dis_limit_hits = 0
    chain = p["eta_dab"] * p["eta_pol"]
    n_steps = int(round(n_orb * T / dt))
    spo = int(round(T / dt))
    keys = ("ti", "ti_req", "aux_unmet", "curtail", "q_batt", "q_bd", "i_cell", "resid", "ecl")
    R = {k: np.zeros(n_steps) for k in keys}
    soc = np.zeros(n_steps + 1)
    E = soc0 * e_cap
    soc[0] = soc0
    for k in range(n_steps):
        v_pack = n_ser * ocv_voltage(E / e_cap, ocv_profile)
        p_chg_term_max = n_par * C_CELL_AH * c_rate_chg * v_pack
        p_dis_term_max = n_par * I_DIS_MAX_A * v_pack     # AUDITORIA (M11): aplica limite de descarga continua I_DIS_MAX_A
        ecl = ((k + 0.5) * dt) % T < t_ecl
        pv = 0.0 if ecl else p["p_pv_out"]
        ti_req = p_ti_ecl_req if ecl else p_ti_sun_req
        pv_bus = p["eta_buck"] * pv
        l_req = ti_req / chain + p["p_aux"]
        net = pv_bus - l_req
        ti, aux = ti_req, p["p_aux"]
        chem_in = chem_out = 0.0
        if net >= 0.0:
            head = max(0.0, e_max - E) * 3600.0 / dt
            to_bat = min(net, head / (p["eta_ch"] * p["eta_bd"]), p_chg_term_max / p["eta_bd"])
            s_term = p["eta_bd"] * to_bat
            chem_in = p["eta_ch"] * s_term
            used_bus = l_req + to_bat
            q_bd, q_b, i_sign = to_bat - s_term, s_term - chem_in, +1.0
        else:
            t_phase = (k * dt) % T
            t_rem = max(t_ecl - t_phase, dt) if ecl else dt     # tempo restante de eclipse (geometria orbital, deterministica)
            avail = max(0.0, E - e_min) * 3600.0 / t_rem        # racionamento: energia acima do piso espalhada no restante do eclipse
            deficit = -net
            deficit_max_soc = avail * p["eta_dis"] * p["eta_bd"]
            deficit_max_cur = p_dis_term_max * p["eta_bd"]
            deficit_max = min(deficit_max_soc, deficit_max_cur)
            if deficit > deficit_max_cur + 1e-9:
                i_dis_limit_hits += 1
            if deficit > deficit_max:
                deficit = deficit_max
                l_allowed = pv_bus + deficit
                if l_allowed >= p["p_aux"]:
                    ti = (l_allowed - p["p_aux"]) * chain
                else:
                    ti, aux = 0.0, l_allowed
            s_term = deficit / p["eta_bd"]
            chem_out = s_term / p["eta_dis"]
            used_bus = pv_bus
            q_bd, q_b, i_sign = s_term - deficit, chem_out - s_term, -1.0
        p48 = ti / p["eta_pol"]
        q_pol, q_dab = p48 - ti, p48 / p["eta_dab"] - p48
        used_out = used_bus / p["eta_buck"]
        q_buck = used_out - used_bus
        d_e = chem_in - chem_out
        R["resid"][k] = used_out - (q_buck + ti + q_pol + q_dab + aux + q_bd + q_b + d_e)
        E += d_e * dt / 3600.0
        soc[k + 1] = E / e_cap
        R["ti"][k], R["ti_req"][k], R["aux_unmet"][k] = ti, ti_req, p["p_aux"] - aux
        R["curtail"][k], R["q_batt"][k], R["q_bd"][k] = pv - used_out, q_b, q_bd
        R["i_cell"][k], R["ecl"][k] = i_sign * s_term / v_pack / n_par, 1.0 if ecl else 0.0
    L = slice(max(0, n_steps - spo), n_steps)
    m = R["ecl"][L] > 0.5
    h = dt / 3600.0
    out = {"e_cap_Wh": e_cap, "soc_min_run": float(soc.min()), "soc_max_run": float(soc.max()),
           "soc_min_last": float(soc[L.start:L.stop + 1].min()), "soc_max_last": float(soc[L.start:L.stop + 1].max()),
           "ti_ecl_mean_W": float(R["ti"][L][m].mean()) if m.any() else float("nan"),
           "ti_sun_mean_W": float(R["ti"][L][~m].mean()) if (~m).any() else float("nan"),
           "ti_orbit_mean_W": float(R["ti"][L].mean()),
           "shed_Wh_orbit": float((R["ti_req"][L] - R["ti"][L]).sum() * h), "aux_unmet_Wh_orbit": float(R["aux_unmet"][L].sum() * h),
           "curtail_Wh_orbit": float(R["curtail"][L].sum() * h), "q_batt_mean_W": float(R["q_batt"][L].mean()), "q_batt_peak_W": float(R["q_batt"][L].max()),
           "q_bd_mean_W": float(R["q_bd"][L].mean()),
           "i_cell_dis_max_A": float(max(0.0, -R["i_cell"].min())), "i_cell_chg_max_A": float(max(0.0, R["i_cell"].max())),
           "i_dis_limit_hits": int(i_dis_limit_hits),
           "dE_last_orbit_Wh": float((soc[L.stop] - soc[L.start]) * e_cap), "ledger_resid_max_W": float(np.abs(R["resid"]).max())}
    if return_records:
        out["_rec"], out["_soc"] = R, soc
    return out


# ---------------------------------------------------------------- consistencia (S-02)
def verifica_consistencia_bess(contrato=None, mt=None, mb=None, rtol=1e-9):
    """Compara as constantes deste modulo com o contrato, com mt.BESS/mt.BUS (modelo_termico) e com as constantes de modelo_barramento. Lista vazia = consistente."""
    div = []
    mine = {"eta_buck": PAR["eta_buck"], "eta_dab": PAR["eta_dab"], "eta_pol": PAR["eta_pol"], "eta_bd": PAR["eta_bd"], "eta_ch": PAR["eta_ch"], "eta_dis": PAR["eta_dis"],
            "p_aux": PAR["p_aux"], "p_pv": PAR["p_pv_out"], "fade": FADE_EOL, "soc_min": SOC_MIN, "soc_max": SOC_MAX, "n_ser": N_SER, "e_cell": E_CELL_WH,
            "q_aux": PAR["p_aux"] * Q_AUX_FRAC}

    def cmp(nome, a, b, onde):
        if not math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=0.0):
            div.append("%s: modelo_bess=%r != %s=%r" % (nome, a, onde, b))
    if contrato is not None:
        for k, v in mine.items():
            if k not in contrato:
                div.append("contrato sem a chave %r" % k)
            else:
                cmp(k, v, contrato[k], "contrato")
    if mt is not None:
        bus, bess = getattr(mt, "BUS", None), getattr(mt, "BESS", None)
        for dic, nome, chaves in ((bus, "BUS", ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "p_pv")),
                                  (bess, "BESS", ("eta_ch", "eta_dis", "fade", "soc_min", "soc_max", "n_ser", "e_cell"))):
            if dic is None:
                div.append("modelo_termico.%s ausente" % nome)
                continue
            for k in chaves:
                if k not in dic:
                    div.append("modelo_termico.%s[%r] ausente" % (nome, k))
                else:
                    cmp(k, mine[k], dic[k], "modelo_termico." + nome)
        if bess is not None and "m_cell" in bess:
            cmp("m_cell", M_CELL_KG, bess["m_cell"], "modelo_termico.BESS")
    if mb is not None:
        for nome, attr in (("eta_buck", "ETA_BUCK"), ("eta_dab", "ETA_DAB"), ("eta_pol", "ETA_POL"), ("eta_bd", "ETA_BD"), ("eta_ch", "ETA_CH"), ("eta_dis", "ETA_DIS"),
                           ("p_aux", "P_AUX_W"), ("p_pv", "PV_OUT_DESIGN_W"), ("fade", "FADE"), ("soc_min", "SOC_MIN"), ("soc_max", "SOC_MAX"), ("q_aux", "Q_AUX_HEAT_W")):
            if not hasattr(mb, attr):
                div.append("modelo_barramento.%s ausente" % attr)
            else:
                cmp(nome, mine[nome], getattr(mb, attr), "modelo_barramento." + attr)
    return div


def _cross_check():
    """Retorna 'PASS' ou 'SKIPPED (...)'. Compara com modelo_barramento.orbit_budget COM as perdas da bateria (S-02). Funcoes de teste NAO devem retornar valor."""
    try:
        import modelo_barramento as mb
    except ImportError:
        return "SKIPPED (modelo_barramento.py ausente)"
    T, te = T_ORB_KEPLER_S, T_ECL_CONTRATO_S
    o = mb.orbit_budget(te, T)
    a = analytic_orbit(te, T, 18000.0)
    s = size_bess(te, T, 18000.0, continuous=True)
    assert abs(o["P_TI_sun_sustentavel_W"] - a["P_TI_sun_sust_W"]) < 1e-6, (o["P_TI_sun_sustentavel_W"], a["P_TI_sun_sust_W"])
    assert abs(o["E_nom_req_Wh"] - s["E_req_BOL_Wh"]) < 1e-6 and abs(o["L_ecl_bus_W"] - a["L_ecl_bus_W"]) < 1e-9
    f = mb.bus_flow(0.0, 18000.0)
    assert abs(-f["s_bat_term"] - a["s_out_W"]) < 1e-6
    leg = {"eta_ch": 1.0, "eta_dis": 1.0, "eta_pol": 0.90}
    ol = mb.orbit_budget(te, T, eta_pol=0.90, eta_ch=1.0, eta_dis=1.0, fade=0.0)
    al = analytic_orbit(te, T, 18000.0, leg)
    assert abs(ol["P_TI_sun_sustentavel_W"] - al["P_TI_sun_sust_W"]) < 1e-6
    return "PASS"


# ---------------------------------------------------------------- testes embutidos
def test_celula_consistente_datasheet():
    assert abs(E_CELL_WH - 16.2) < 1e-12
    assert abs(SPEC_E_MIN_WH_KG * M_CELL_KG - E_CELL_WH) / E_CELL_WH < 0.02     # 140 Wh/kg x 0.115 kg = 16.1 Wh
    assert V_CELL_MIN * N_SER < 400.0 < V_CELL_MAX * N_SER                      # barramento de 400 V dentro da faixa do pack 108S


def test_s01_eta_pol_padrao_1_e_legado_preservado():
    assert PAR["eta_pol"] == 1.0 and PAR_LEGADO_2B_0P90["eta_pol"] == 0.90
    T, te = 5926.379071134441, 1105.39
    par = dict(PAR_LEGADO_2B_0P90, eta_ch=1.0, eta_dis=1.0)
    a = analytic_orbit(te, T, 18000.0, par)
    s = size_bess(te, T, 18000.0, par, fade=0.0, continuous=True)
    assert abs(a["P_TI_sun_sust_W"] - 34070.12) < 0.05, a["P_TI_sun_sust_W"]
    assert abs(s["E_req_EOL_Wh"] - 27495.03) < 0.05, s["E_req_EOL_Wh"]


def test_regressao_contrato_novo_padrao():
    s = size_bess(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0)
    R = REF_CONTRATO
    assert s["n_par"] == R["n_par"] and s["n_cells"] == R["n_cells"], (s["n_par"], s["n_cells"])
    assert abs(s["mass_cells_kg"] - R["mass_kg"]) < 0.01 and abs(s["E_req_BOL_Wh"] - R["E_req_BOL_Wh"]) < 0.01
    assert abs(s["P_TI_sun_sust_W"] - R["P_TI_sun_W"]) < 0.02 and abs(s["L_ecl_bus_W"] - R["L_ecl_bus_W"]) < 0.01
    assert abs(s["dod_eol"] - R["dod_eol"]) < 5e-5, s["dod_eol"]


def test_balanco_igual_ao_barramento_por_formula_independente():
    """Reescreve o balanco como o modelo_barramento (E_chem em J; L_sun = eta_buck P_pv - E_chem/(eta_ch eta_bd t_sun)) e compara com analytic_orbit."""
    te, T = T_ECL_CONTRATO_S, T_ORB_KEPLER_S
    p = PAR
    l_ecl = 18000.0 / (p["eta_dab"] * p["eta_pol"]) + p["p_aux"]
    e_chem = l_ecl * te / p["eta_bd"] / p["eta_dis"]
    l_sun = p["eta_buck"] * p["p_pv_out"] - e_chem / (p["eta_ch"] * p["eta_bd"] * (T - te))
    ref = (l_sun - p["p_aux"]) * p["eta_dab"] * p["eta_pol"]
    a = analytic_orbit(te, T, 18000.0)
    assert abs(a["P_TI_sun_sust_W"] - ref) < 1e-9 and abs(a["E_chem_out_Wh"] - e_chem / 3600.0) < 1e-9


def test_fechamento_periodico_simulacao_x_analitico():
    T, te, dt = 6000.0, 1200.0, 10.0     # t_ecl e T multiplos de dt: sem erro de discretizacao de fase
    s = size_bess(te, T, 18000.0, continuous=True)
    a = analytic_orbit(te, T, 18000.0)
    r = simulate(s, te, T, n_orb=6, dt=dt, p_ti_sun_req=a["P_TI_sun_sust_W"], p_ti_ecl_req=18000.0)
    assert abs(r["soc_min_last"] - SOC_MIN) < 1e-6 and abs(r["soc_max_last"] - SOC_MAX) < 1e-6, (r["soc_min_last"], r["soc_max_last"])
    assert abs(r["dE_last_orbit_Wh"]) < 1e-6 and r["shed_Wh_orbit"] < 1e-6 and r["aux_unmet_Wh_orbit"] == 0.0


def test_subdimensionado_reduz_ti_e_respeita_piso():
    T, te = 6000.0, 1200.0
    s = size_bess(te, T, 18000.0, continuous=True)
    half = dict(s, n_par=0.5 * s["n_par"])
    r = simulate(half, te, T, n_orb=6, dt=10.0, p_ti_sun_req=20000.0, p_ti_ecl_req=18000.0)
    assert r["soc_min_run"] >= SOC_MIN - 1e-9, ("piso", r["soc_min_run"])
    assert r["shed_Wh_orbit"] > 0.0 and r["ti_ecl_mean_W"] < 18000.0 and r["aux_unmet_Wh_orbit"] == 0.0
    tiny = dict(s, n_par=0.02 * s["n_par"])
    r2 = simulate(tiny, te, T, n_orb=3, dt=10.0, p_ti_sun_req=20000.0, p_ti_ecl_req=18000.0)
    assert r2["aux_unmet_Wh_orbit"] > 0.0 and r2["soc_min_run"] >= SOC_MIN - 1e-9


def test_invariantes_aleatorios():
    rng = np.random.default_rng(2026)
    for _ in range(25):
        T = rng.uniform(5000.0, 7000.0)
        te = rng.uniform(0.0, 0.45 * T)
        par = {"eta_buck": rng.uniform(0.85, 1.0), "eta_dab": rng.uniform(0.9, 1.0), "eta_pol": rng.uniform(0.85, 1.0), "eta_bd": rng.uniform(0.9, 1.0),
               "eta_ch": rng.uniform(0.95, 1.0), "eta_dis": rng.uniform(0.9, 1.0), "p_aux": rng.uniform(0.0, 2000.0)}
        b = {"n_ser": 108, "n_par": float(rng.integers(2, 40)), "fade": 0.2}
        r = simulate(b, te, T, n_orb=3, dt=25.0, p_ti_sun_req=rng.uniform(0, 45e3), p_ti_ecl_req=rng.uniform(0, 30e3), par=par,
                     soc0=rng.uniform(SOC_MIN, SOC_MAX), return_records=True)
        assert r["soc_min_run"] >= SOC_MIN - 1e-9 and r["soc_max_run"] <= SOC_MAX + 1e-9
        assert r["ledger_resid_max_W"] < 1e-6 and r["shed_Wh_orbit"] >= -1e-9 and r["aux_unmet_Wh_orbit"] >= -1e-9 and r["curtail_Wh_orbit"] >= -1e-9
        assert (r["_rec"]["q_batt"] >= -1e-9).all() and (r["_rec"]["q_bd"] >= -1e-9).all()


def test_convergencia_em_dt():
    T, te = 5926.379071134441, 1105.3908
    s = size_bess(te, T, 18000.0, continuous=True)
    a = analytic_orbit(te, T, 18000.0)
    ref = simulate(s, te, T, n_orb=3, dt=1.0, p_ti_sun_req=a["P_TI_sun_sust_W"])["soc_min_last"]
    err = {dt: abs(simulate(s, te, T, n_orb=3, dt=dt, p_ti_sun_req=a["P_TI_sun_sust_W"])["soc_min_last"] - ref) for dt in (40.0, 20.0, 10.0, 5.0)}
    assert err[5.0] < 2e-3 and err[5.0] <= err[40.0] + 1e-12, err


def test_vida_em_ciclos_cobre_a_missao():
    n = mission_cycles(5926.379071134441)
    assert n < LEO_CYCLES_AT_40DOD and 5.0e4 < n < 5.6e4, n


def test_s05_e_cell_wh_opt_in():
    assert abs(e_cell_wh(20.0, 0.5) - E_CELL_WH) < 1e-12 and abs(E_CELL_WH - 16.2) < 1e-12
    ts = [e_cell_wh(t, 0.5) for t in range(-20, 51, 5)]
    assert all(ts[i + 1] > ts[i] for i in range(len(ts) - 1))                        # mais quente => mais energia (no dominio lido)
    rs = [e_cell_wh(20.0, c) for c in (0.2, 0.5, 1.0, 2.0)]
    assert all(rs[i + 1] < rs[i] for i in range(3))                                   # taxa maior => menos energia
    n = {t: size_bess(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0, e_cell_wh=e_cell_wh(t, 0.5))["n_par"] for t in (0.0, 10.0, 20.0, 30.0, 40.0)}
    assert n == {0.0: 21, 10.0: 20, 20.0: 19, 30.0: 18, 40.0: 17}, n
    assert janela_operacao(25.0) == {"carga": True, "descarga": True} and janela_operacao(5.0) == {"carga": False, "descarga": True}
    for bad in (lambda: e_cell_wh(60.0, 0.5), lambda: e_cell_wh(20.0, 5.0), lambda: e_cell_wh(True, 0.5), lambda: size_bess(1000.0, 5926.0, 1.0, e_cell_wh=0.0)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("deveria recusar entrada invalida")


def test_s05_simulate_aceita_e_cell_wh_no_bess():
    T, te = 6000.0, 1200.0
    s = size_bess(te, T, 18000.0, continuous=True, e_cell_wh=e_cell_wh(10.0, 0.5))
    a = analytic_orbit(te, T, 18000.0)
    r = simulate(s, te, T, n_orb=6, dt=10.0, p_ti_sun_req=a["P_TI_sun_sust_W"])
    assert abs(r["e_cap_Wh"] - s["E_req_EOL_Wh"]) < 1e-6 and abs(r["soc_min_last"] - SOC_MIN) < 1e-6


def test_s06_s07_taxas_c_e_folgas():
    s = size_bess(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0)
    t = taxas_c(s, T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0)
    assert abs(t["i_dis_A"] - 2.74) < 0.01 and abs(t["c_dis"] - 0.61) < 0.01 and abs(t["i_chg_A"] - 0.65) < 0.01, t
    assert 2.5 < t["folga_c_chg"] < 3.2 and t["margem_i_dis_20A"] > 6.0, t
    assert abs(CHG_C_RATE_PREVOT_TAB2[0.20] - 0.2) < 1e-12 and abs(CHG_C_RATE_LEO - 0.4) < 1e-12


def test_s04_plausibilidade_i2r():
    s = size_bess(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0)
    t = taxas_c(s, T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0)
    lo, hi = (plausibilidade_i2r(t["i_dis_A"], r) for r in R_INT_PREVOT_MOHM)
    assert hi < PAR["eta_dis"] + 0.002 and lo > 0.975 and abs(plausibilidade_i2r(t["i_dis_A"], 33.0) - 0.9749) < 5e-4, (lo, hi)
    assert plausibilidade_i2r(t["i_chg_A"], 33.0) > PAR["eta_ch"] - 0.002 and plausibilidade_i2r(0.0, 38.0) == 1.0


def test_s03_sensibilidade_de_fade():
    rows = fade_sensibilidade(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, 18000.0)
    n = {r[0]: r[3] for r in rows}
    assert n["20%DoD_20C_EOCV3.9V"] == 16 and n["20%DoD_20C_EOCV4.05V"] == 17 and n["30%DoD_20C"] == 18
    assert n["20%DoD_30C"] == 19 and n["40%DoD_20C"] == 19 and n["50%DoD_20C"] == 21 and n["contrato (fade 0.20)"] == 19
    f = [r[1] for r in rows[:-1]]
    e = [r[4] for r in rows[:-1]]
    assert all(abs(e[i] * (1 - f[i]) - e[0] * (1 - f[0])) < 1e-6 for i in range(len(e)))   # E_BOL (1 - fade) = constante (energia EOL exigida)


def test_monotonia_e_dominio():
    T, te = 5926.379071134441, 1105.3908
    assert size_bess(te, T, 18000.0, {"eta_dis": 0.95})["n_cells"] >= size_bess(te, T, 18000.0, {"eta_dis": 0.99})["n_cells"]
    assert size_bess(te, T, 25000.0)["n_cells"] > size_bess(te, T, 10000.0)["n_cells"]
    assert size_bess(te, T, 18000.0, fade=0.3)["n_cells"] >= size_bess(te, T, 18000.0, fade=0.1)["n_cells"]
    for bad in (lambda: _par({"eta_ch": 0.0}), lambda: _par({"eta_ch": True}), lambda: _par({"x": 1.0}), lambda: analytic_orbit(7000.0, 5926.0, 1.0),
                lambda: simulate({"n_ser": 108, "n_par": 5, "fade": 0.2}, 1000.0, 5926.0, soc0=0.5), lambda: size_bess(1000.0, 5926.0, -1.0),
                lambda: size_bess(1000.0, 5926.0, 1.0, fade=1.0), lambda: plausibilidade_i2r(-1.0, 30.0)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("deveria recusar entrada invalida")


def test_reprodutibilidade():
    s = size_bess(1105.3908, 5926.379071134441, 18000.0)
    assert simulate(s, 1105.3908, 5926.379071134441, n_orb=2) == simulate(s, 1105.3908, 5926.379071134441, n_orb=2)


def test_consistencia_com_stubs():
    c = {"eta_buck": PAR["eta_buck"], "eta_dab": PAR["eta_dab"], "eta_pol": PAR["eta_pol"], "eta_bd": PAR["eta_bd"], "eta_ch": PAR["eta_ch"], "eta_dis": PAR["eta_dis"],
         "p_aux": 1000.0, "q_aux": 903.2, "p_pv": 50000.0, "fade": FADE_EOL, "soc_min": SOC_MIN, "soc_max": SOC_MAX, "n_ser": N_SER, "e_cell": E_CELL_WH}
    mt = types.SimpleNamespace(BUS={k: c[k] for k in ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "p_pv")},
                               BESS={k: c[k] for k in ("eta_ch", "eta_dis", "fade", "soc_min", "soc_max", "n_ser", "e_cell")})
    mb_kw = dict(ETA_BUCK=0.91, ETA_DAB=0.9655, ETA_POL=1.0, ETA_BD=0.97, ETA_CH=0.995, ETA_DIS=0.97, P_AUX_W=1000.0, PV_OUT_DESIGN_W=50000.0,
                 FADE=0.20, SOC_MIN=0.70, SOC_MAX=0.95, Q_AUX_HEAT_W=903.2)
    mb = types.SimpleNamespace(**mb_kw)
    assert verifica_consistencia_bess(c, mt, mb) == []
    assert verifica_consistencia_bess(dict(c, eta_dab=0.95)) != []
    assert any(x.startswith("eta_pol") for x in verifica_consistencia_bess(None, types.SimpleNamespace(BUS=dict(mt.BUS, eta_pol=0.90), BESS=mt.BESS)))
    assert any(x.startswith("fade") for x in verifica_consistencia_bess(None, None, types.SimpleNamespace(**dict(mb_kw, FADE=0.1))))
    assert any("ausente" in x for x in verifica_consistencia_bess(None, types.SimpleNamespace()))


TESTS = [test_celula_consistente_datasheet, test_s01_eta_pol_padrao_1_e_legado_preservado, test_regressao_contrato_novo_padrao,
         test_balanco_igual_ao_barramento_por_formula_independente, test_fechamento_periodico_simulacao_x_analitico, test_subdimensionado_reduz_ti_e_respeita_piso,
         test_invariantes_aleatorios, test_convergencia_em_dt, test_vida_em_ciclos_cobre_a_missao, test_s05_e_cell_wh_opt_in, test_s05_simulate_aceita_e_cell_wh_no_bess,
         test_s06_s07_taxas_c_e_folgas, test_s04_plausibilidade_i2r, test_s03_sensibilidade_de_fade, test_monotonia_e_dominio, test_reprodutibilidade,
         test_consistencia_com_stubs]


def run_selftests():
    res = {}
    for f in TESTS:
        try:
            f()
            res[f.__name__] = "PASS"
        except AssertionError as e:
            res[f.__name__] = "FAIL: " + str(e)[:200]
        except Exception as e:
            res[f.__name__] = "ERROR " + type(e).__name__ + ": " + str(e)[:200]
    try:
        res["test_conferencia_cruzada_com_modelo_barramento"] = _cross_check()
    except AssertionError as e:
        res["test_conferencia_cruzada_com_modelo_barramento"] = "FAIL: " + str(e)[:200]
    except Exception as e:
        res["test_conferencia_cruzada_com_modelo_barramento"] = "ERROR " + type(e).__name__ + ": " + str(e)[:200]
    return res


def _brief(r):
    keys = ("soc_min_last", "soc_max_last", "ti_ecl_mean_W", "ti_sun_mean_W", "ti_orbit_mean_W", "shed_Wh_orbit", "aux_unmet_Wh_orbit",
            "curtail_Wh_orbit", "q_batt_mean_W", "q_batt_peak_W", "i_cell_dis_max_A", "i_cell_chg_max_A", "dE_last_orbit_Wh")
    return {k: r[k] for k in keys}


def run_report():
    T = T_ORB_KEPLER_S
    te18, te105 = T_ECL_CONTRATO_S, 2023.3335273230243     # eclipses confirmados localmente pelo usuario (LTAN 18:00 em 21/06/2026; LTAN 10:30 em 01/06/2026)
    out = {"celula_VES16": {"E_cel_Wh": E_CELL_WH, "E_via_energia_especifica_Wh": SPEC_E_MIN_WH_KG * M_CELL_KG, "V_pack_nom_V": N_SER * V_CELL_NOM,
                            "V_pack_faixa_V": [N_SER * V_CELL_MIN, N_SER * V_CELL_MAX], "ciclos_missao": mission_cycles(T), "ciclos_declarados_40DOD": LEO_CYCLES_AT_40DOD}}
    base = size_bess(te18, T, 18000.0)
    leg = size_bess(te18, T, 18000.0, PAR_LEGADO_2B_0P90)
    out["base_contrato"] = {k: base[k] for k in ("n_par", "n_par_real", "n_cells", "mass_cells_kg", "E_inst_BOL_Wh", "E_req_EOL_Wh", "E_req_BOL_Wh", "dod_eol", "dod_bol", "P_TI_sun_sust_W", "L_ecl_bus_W")}
    out["legado_eta_pol_0.90"] = {k: leg[k] for k in ("n_par", "n_cells", "mass_cells_kg", "E_req_BOL_Wh", "P_TI_sun_sust_W", "L_ecl_bus_W")}
    rows = []
    for nome, te in (("LTAN18", te18), ("LTAN10.5", te105)):
        for ti in (0.0, 5000.0, 10000.0, 18000.0, 25000.0):
            s = size_bess(te, T, ti)
            rows.append([nome, te, ti, s["n_par"], s["n_cells"], s["mass_cells_kg"], s["E_inst_BOL_Wh"], s["E_req_EOL_Wh"], s["dod_eol"], s["P_TI_sun_sust_W"]])
    out["dimensionamento_[caso | t_ecl_s | P_TI_ecl_W | n_par | n_celulas | massa_celulas_kg | E_BOL_inst_Wh | E_req_EOL_Wh | DoD_EOL | P_TI_sol_sust_W]"] = rows
    out["fade_Prevot_[caso | fade | n_par_real | n_par | E_BOL_Wh]"] = fade_sensibilidade(te18, T, 18000.0)
    tt = {}
    for t in (0.0, 10.0, 20.0, 30.0, 40.0):
        e = e_cell_wh(t, 0.5)
        s = size_bess(te18, T, 18000.0, e_cell_wh=e)
        tt["T=%g" % t] = {"E_cel_Wh": e, "n_par_real": s["n_par_real"], "n_par": s["n_par"], "n_cells": s["n_cells"], "massa_kg": s["mass_cells_kg"], "janela": janela_operacao(t)}
    out["sizing_vs_T_(leitura_grafica)"] = tt
    out["energia_20C_vs_taxa_Wh"] = {"C/5": e_cell_wh(20.0, 0.2), "C/2": e_cell_wh(20.0, 0.5), "C": e_cell_wh(20.0, 1.0), "2C": e_cell_wh(20.0, 2.0)}
    tc = taxas_c(base, te18, T, 18000.0)
    out["taxas_c"] = tc
    out["i2r_[R_mOhm | eta_dis | eta_ch]"] = [[r, plausibilidade_i2r(tc["i_dis_A"], r), plausibilidade_i2r(tc["i_chg_A"], r)] for r in (30.0, 33.0, 38.0)]
    sw = {}
    for ti in (10000.0, 18000.0, 25000.0, 40000.0):
        a = analytic_orbit(te18, T, ti)
        i = a["s_out_W"] / (N_SER * V_CELL_NOM) / base["n_par"]
        sw[str(int(ti))] = {"i_dis_A": i, "C": i / C_CELL_AH, "eta_dis_I2R_33mOhm": plausibilidade_i2r(i, 33.0), "abaixo_20A": bool(i < I_DIS_MAX_A)}
    out["varredura_P_TI_eclipse_(n_par fixo do caso 18 kW)"] = sw
    inv = []
    for nome, te in (("LTAN18", te18), ("LTAN10.5", te105)):
        for n_par in (5, 10, 20):
            n = N_SER * n_par
            ti, ok = max_ti_ecl(te, n)
            inv.append([nome, n_par, n, n * M_CELL_KG, ti, ok])
    out["inverso_[caso | n_par | n_celulas | massa_kg | P_TI_ecl_max_W | aux_atendido]"] = inv
    sens = []
    for nome, kw in (("fade 0.10", {"fade": 0.10}), ("fade 0.30", {"fade": 0.30}), ("eta_dis 0.99", {"par": {"eta_dis": 0.99}}), ("eta_dis 0.95", {"par": {"eta_dis": 0.95}}),
                     ("eta_ch 0.99", {"par": {"eta_ch": 0.99}}), ("eta_bd 0.95", {"par": {"eta_bd": 0.95}}), ("eta_bd 0.99", {"par": {"eta_bd": 0.99}}),
                     ("eta_dab 0.95", {"par": {"eta_dab": 0.95}}), ("eta_pol 0.90 (legado)", {"par": {"eta_pol": 0.90}}), ("P_aux 500 W", {"par": {"p_aux": 500.0}}),
                     ("P_aux 1500 W", {"par": {"p_aux": 1500.0}})):
        s = size_bess(te18, T, 18000.0, **kw)
        sens.append([nome, s["n_cells"], s["n_cells"] - base["n_cells"], s["mass_cells_kg"], s["E_req_EOL_Wh"], s["E_req_EOL_Wh"] - base["E_req_EOL_Wh"]])
    out["sensibilidade_OAT_[caso | n_celulas | dN | massa_kg | E_req_EOL_Wh | dE_Wh]"] = sens
    ps = analytic_orbit(te18, T, 18000.0)["P_TI_sun_sust_W"]
    out["sim_A_dimensionado_TIsol=sustentavel"] = _brief(simulate(base, te18, T, n_orb=12, dt=10.0, p_ti_sun_req=ps))
    out["sim_B_mesmo_BESS_TIsol=40kW_pedido"] = _brief(simulate(base, te18, T, n_orb=12, dt=10.0, p_ti_sun_req=40000.0))
    out["sim_C_5P_(~9kWh)_TIecl=18kW_pedido_TIsol=sust"] = _brief(simulate({"n_ser": N_SER, "n_par": 5, "fade": FADE_EOL}, te18, T, n_orb=12, dt=10.0, p_ti_sun_req=ps))
    out["sim_D_BESS_do_caso_A_em_LTAN10.5"] = _brief(simulate(base, te105, T, n_orb=12, dt=10.0, p_ti_sun_req=ps))
    ref = simulate(base, te18, T, n_orb=3, dt=1.0, p_ti_sun_req=ps)["soc_min_last"]
    out["convergencia_dt_|SoCmin(dt)-SoCmin(1s)|"] = {"ref_SoCmin": ref, "erros": {dt: abs(simulate(base, te18, T, n_orb=3, dt=dt, p_ti_sun_req=ps)["soc_min_last"] - ref) for dt in (40.0, 20.0, 10.0, 5.0)}}
    return out


if __name__ == "__main__":
    tests = run_selftests()
    falhas = {k: v for k, v in tests.items() if not (v == "PASS" or v.startswith("SKIPPED"))}
    if falhas:
        raise RuntimeError("TESTES FALHARAM: " + json.dumps(falhas, ensure_ascii=False))
    print(json.dumps({"testes": tests, "relatorio": run_report()}, indent=1, default=float, ensure_ascii=False))
