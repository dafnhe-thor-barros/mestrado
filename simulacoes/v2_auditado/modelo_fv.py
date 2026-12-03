"""modelo_fv.py -- Marco 2a: gerador fotovoltaico AM0 em nivel de potencia de MPP. Padrao: Spectrolab XTJ 29,5%.
Etiquetas: [FONTE] valor lido em datasheet | [CALCULADO] | [HIPOTESE DECLARADA] (com sensibilidade) | [PENDENTE] | [DADO AUSENTE] | [NAO VERIFICADO] (memoria / sem fonte lida).
Escopo: potencia no MPP da celula (T, G, fluencia), dimensionamento de area para P_req na SAIDA DO ARRANJO em EOL (antes do Buck/MPPT),
equilibrio termico simples da celula (diagnostico), sensibilidade OAT. NAO modela curva I-V (3 diodos do legado descartado), Buck, MPPT, hot spot.
Autocontido: nao importa modelo_orbital nem o contrato (a consistencia e verificada por verifica_consistencia_fv). Nao validado experimentalmente.

REVISAO MODULO #3 (01/12/2026) -- achados F-01..F-09, decisoes do usuario:
 F-07  CELULAS: XTJ_29p5 (PADRAO, preserva a regressao do contrato/LaTeX: 27.073 celulas, 161,49 m2, 179,43 m2, 309,62 W/m2),
       XTJ_PRIME_US (AIAA S-111-2005), XTJ_PRIME_ECSS, AZUR_3G30C_CELL (nua), AZUR_3G30A_CIC. Parametro celula=... em cell_mpp/size_array/pv_power_w/t_eq_c.
       SolAero ZTJ DESCARTADA (decisao do usuario).
 F-01  formulacao='consistente' (opt-in): degrada Imp e Vmp a 28 C e soma os coeficientes termicos DEGRADADOS do datasheet. Padrao = 'datasheet_pmp'
       (a do codigo anterior). Diferenca de area: +0,4% a +2,9% (medida). Celulas AZUR so tem a formulacao 'consistente' (o datasheet traz Imp/Vmp absolutos).
 F-03  FLUENCE_EOL = 2,5e14 mantida como [HIPOTESE DECLARADA]; sem valor pronto para SSO 700 km nas fontes abertas. Tabela de sensibilidade em comparar_celulas/run_report.
       ONDE ACHAR: SPENVIS EQFLUX (spenvis.oma.be/help/models/eqflux.html) ou ESA NoM (nom.esa.int/models/eqflux) + AE8/AP8 (nom.esa.int/models/ae8ap8);
       metodo JPL: Anspaugh 1996 (JPL 96-9, NTRS 19970037642) e Tada/Carter/Anspaugh (OSTI 6373146).
 F-06  ATITUDE_HIPOTESE: arranjo com rastreamento solar de 2 graus de liberdade (ou satelite apontado ao Sol + SADA): incidencia normal. Sensibilidade a erro de
       apontamento e a 1 eixo (cos beta) em run_report.
 F-04/F-05  T_ARRAY_HOT, UV_LOSS, F_OTHER, PACKING seguem [HIPOTESE DECLARADA] com sensibilidade (sem fonte lida: Gilmore NTRS 19840015630 para T; Zimmermann 2008 para UV).
 F-08  verifica_consistencia_fv(contrato, orbital): P_REQ_W vs contrato['p_pv']; S_NOM vs modelo_orbital.S_NOMINAL. R_AU_APH/PER = USNO [FONTE] (conferido no Modulo #2).
 DADOS NAO INVENTADOS: area das celulas XTJ Prime ([DADO AUSENTE]: datasheet diz '27 cm2 class' e '27 a 84 cm2'; 59,65 cm2 e HIPOTESE do codigo para contar celulas);
 emitancia frontal AZUR ([DADO AUSENTE]); absortividade AZUR so como limiar (<= 0,91, vidro de 100 um).
"""
import math
import json
import numpy as np

# ---------------------------------------------------------------- constantes fisicas
K_B, H_P, C_L = 1.380649e-23, 6.62607015e-34, 299792458.0     # [NAO VERIFICADO] valores exatos do SI 2019, de memoria
SIGMA = 2.0 * math.pi ** 5 * K_B ** 4 / (15.0 * H_P ** 3 * C_L ** 2)   # [CALCULADO] Stefan-Boltzmann
T_SPACE = 3.0                       # K, [FONTE] enunciado do projeto (T_space ~ 3 K)
S_NOM = 1361.0                      # W/m2, [FONTE-RESUMO] IAU 2015 B3 (Kopp&Lean 2011: 1360.8 +- 0.5)
R_AU_APH = 1.00014 + 0.01671 - 0.00014   # [FONTE] USNO, R = 1.00014 - 0.01671 cos g - 0.00014 cos 2g, em g = 180 deg (constantes conferidas em 01/12/2026)
R_AU_PER = 1.00014 - 0.01671 - 0.00014   # idem em g = 0

# ---------------------------------------------------------------- datasheet XTJ 29,5% (texto colado, p.2) [FONTE]
G_REF = 1353.0                      # W/m2 (AM0 135.3 mW/cm2)
JSC, JMP = 17.76e-3, 17.02e-3       # A/cm2, 28 C, celula nua
VOC, VMP = 2.633, 2.348             # V
EFF_MP, EFF_LOAD, CFF = 0.295, 0.293, 0.85
T_REF = 28.0                        # C
RAD_FLU = np.array([1e14, 5e14, 1e15])      # e-/cm2 (1 MeV)
RAD_I = np.array([1.00, 0.99, 0.95])        # Imp/Imp0
RAD_V = np.array([0.94, 0.91, 0.89])        # Vmp/Vmp0
RAD_P = np.array([0.95, 0.90, 0.85])        # Pmp/Pmp0
DJMP = (6.6e-6, 10.0e-6, 13.2e-6)           # A/cm2/C: BOL, 5e14, 1e15 (faixa 15-75 C)
DVMP = (-6.5e-3, -6.8e-3, -6.9e-3)          # V/C
DJSC = (11.6e-6, 10.9e-6, 11.9e-6)
DVOC = (-5.8e-3, -6.5e-3, -6.6e-3)
ALPHA_S = 0.90                      # absortancia solar (vidro 5 mil CMG/AR) [FONTE]
EPS_FRONT = 0.85                    # emitancia normal (Ceria Doped Microsheet) [FONTE]
CELL_SIZES_CM2 = (26.62, 59.65)     # tamanhos padrao [FONTE]

# ---------------------------------------------------------------- hipoteses de projeto
FLUENCE_EOL = 2.5e14   # e-/cm2 1 MeV, [HIPOTESE DECLARADA] = 2.5e13/ano x 10 anos do legado (sem fonte); sensibilidade 1e14..5e14 (ver docstring: onde achar)
UV_LOSS = 0.052        # [HIPOTESE DECLARADA] legado (5.2% em 10 anos, sem fonte); sensibilidade 0..10%
F_OTHER = 1.0          # [HIPOTESE DECLARADA] perdas de montagem/mismatch/cabeamento NAO incluidas; sensibilidade 0.97
PACKING = 0.90         # [HIPOTESE DECLARADA] fator de empacotamento (area de celulas / area do painel); sensibilidade 0.80..0.95
T_ARRAY_HOT = 65.0     # C, [HIPOTESE DECLARADA] legado; sensibilidade 45..85 (alem da faixa do datasheet: extrapolacao sinalizada)
POINTING_DEG = 0.0     # [HIPOTESE DECLARADA] apontamento perfeito ao Sol (decisao do usuario, 01/12/2026); sensibilidade 2 deg
ATITUDE_HIPOTESE = ("arranjo com rastreamento solar continuo de 2 graus de liberdade (ou satelite apontado ao Sol + SADA): incidencia normal (theta = 0). "
                    "[HIPOTESE DECLARADA, decisao do usuario 01/12/2026] Declarar no Cap. 3.")
EPS_BACK_RANGE = (0.30, 0.85)   # [PENDENTE] emitancia da face traseira (faixa so para o diagnostico termico)
G_DESIGN = S_NOM / R_AU_APH ** 2   # W/m2, irradiancia de projeto no AFELIO [CALCULADO]
P_REQ_W = 50000.0      # W na saida do arranjo, EOL, antes do Buck (decisao do usuario); deve igualar contrato['p_pv'] (ver verifica_consistencia_fv)
CELL_DESIGN_CM2 = 59.65


# ---------------------------------------------------------------- catalogo de celulas (F-07)
def _azur(imp_a, area_montagem_cm2):
    return dict(
        nome="AZUR SPACE 3G30-Advanced 8x8 (DB 00010892-01, 11-Apr-2025)", modo="absoluto", g_ref=1367.0, t_ref=28.0, area_cm2=60.35,
        area_montagem_cm2=area_montagem_cm2, flu_a=(0.0, 5e13, 2.5e14, 5e14, 1e15, 1e16), vmp_a=(2.400, 2.326, 2.287, 2.251, 2.220, 2.117), imp_a=imp_a,
        flu_c=(0.0, 2.5e14, 5e14, 1e15), dj=tuple(x * 1e-3 / 60.35 for x in (0.48, 0.40, 0.48, 0.56)), dv=(-6.7e-3, -6.8e-3, -7.1e-3, -7.2e-3),
        alpha=0.91, eps=None, faixa_T=(28.0, 140.0), dominio=(0.0, 1e15),
        fonte="[FONTE] AZUR DB 00010892-01 p.2: Vmp/Imp por fluencia (AM0 WRC 1367 W/m2, 28 C); dImp/dT em mA/C da celula inteira; absortividade <= 0.91 e LIMIAR; "
              "emitancia frontal [DADO AUSENTE]; coeficientes so ate 1e15 (dominio).")


_PRIME_COMUM = dict(modo="razao", g_ref=1353.0, t_ref=28.0, jmp=17.5e-3, vmp=2.406, area_cm2=None, area_montagem_cm2=None,
                    flu_r=np.array([1e14, 5e14, 1e15, 1e16]), flu_c=(0.0, 1e14, 5e14, 1e15, 1e16),
                    dj=(5.0e-6, 6.5e-6, 8.9e-6, 9.5e-6, 12.1e-6), dv=(-6.3e-3, -6.4e-3, -6.5e-3, -6.6e-3, -6.6e-3),
                    alpha=0.88, eps=0.85, faixa_T=(15.0, 125.0), dominio=(1e14, 1e16))

CELULAS = {
    "XTJ_29p5": dict(nome="Spectrolab XTJ 29,5% (datasheet 5/20/2010, colado pelo usuario)", modo="razao", g_ref=G_REF, t_ref=T_REF, jmp=JMP, vmp=VMP,
                     area_cm2=59.65, area_montagem_cm2=None, flu_r=RAD_FLU, rp=RAD_P, rv=RAD_V, ri=RAD_I, flu_c=(0.0, 5e14, 1e15), dj=DJMP, dv=DVMP,
                     alpha=ALPHA_S, eps=EPS_FRONT, faixa_T=(15.0, 75.0), dominio=(1e14, 1e15), fonte="[FONTE] datasheet XTJ 29,5% p.2"),
    "XTJ_PRIME_US": dict(_PRIME_COMUM, nome="Spectrolab XTJ Prime 30,7%, retencao AIAA S-111-2005 (datasheet 7/16/18)",
                         rp=np.array([0.94, 0.88, 0.85, 0.65]), rv=np.array([0.94, 0.89, 0.87, 0.76]), ri=np.array([1.00, 0.99, 0.97, 0.86]),
                         fonte="[FONTE] Spectrolab XTJ Prime p.1-2 (lido integral em 01/12/2026). AREA DA CELULA [DADO AUSENTE] (59,65 cm2 e hipotese do codigo)."),
    "XTJ_PRIME_ECSS": dict(_PRIME_COMUM, nome="Spectrolab XTJ Prime 30,7%, retencao ECSS-E-ST-20-08C (datasheet 7/16/18)",
                           rp=np.array([0.94, 0.90, 0.87, 0.70]), rv=np.array([0.94, 0.91, 0.89, 0.80]), ri=np.array([1.00, 0.99, 0.98, 0.88]),
                           fonte="[FONTE] Spectrolab XTJ Prime p.1 (tabela ECSS). AREA DA CELULA [DADO AUSENTE]."),
    "AZUR_3G30C_CELL": _azur((1.008, 1.002, 1.000, 0.997, 0.969, 0.720), 60.35),
    "AZUR_3G30A_CIC": _azur((0.998, 0.992, 0.990, 0.987, 0.959, 0.713), 61.46),
}
CELULA_PADRAO = "XTJ_29p5"
FORMULACOES = ("datasheet_pmp", "consistente")


def _celula(c):
    if isinstance(c, dict):
        return c
    try:
        return CELULAS[c]
    except KeyError:
        raise ValueError("celula desconhecida: %r (opcoes: %s)" % (c, sorted(CELULAS)))


def _log_interp(f, ys):
    """Original (XTJ 29,5%): interpolacao em log10(f) das razoes do datasheet; erro fora de [1e14, 1e15]."""
    f = float(f)
    if not (RAD_FLU[0] <= f <= RAD_FLU[-1]):
        raise ValueError("fluencia fora de [1e14, 1e15]: sem dado no datasheet")
    return float(np.interp(math.log10(f), np.log10(RAD_FLU), ys))


def _lin_coef(f, vals):
    """Original (XTJ 29,5%): coeficiente termico em funcao da fluencia, LINEAR entre BOL (0), 5e14 e 1e15. [HIPOTESE DECLARADA]"""
    return float(np.interp(f, [0.0, 5e14, 1e15], list(vals)))


def _interp_razao(f, nos, ys):
    return float(np.interp(math.log10(f), np.log10(np.asarray(nos, float)), np.asarray(ys, float)))


def _interp_abs(f, nos, ys):
    """Tabelas absolutas com no de BOL (f = 0): linear em f entre BOL e o 1o no; acima, linear em log10(f). [HIPOTESE DECLARADA]"""
    nos = np.asarray(nos, float)
    ys = np.asarray(ys, float)
    if f <= 0.0:
        return float(ys[0])
    if f < nos[1]:
        return float(ys[0] + (ys[1] - ys[0]) * f / nos[1])
    return float(np.interp(math.log10(f), np.log10(nos[1:]), ys[1:]))


def _checa_dominio(cel, f):
    lo, hi = cel["dominio"]
    if not (lo <= f <= hi):
        raise ValueError("fluencia %.3g fora de [%.0e, %.0e] para %s: sem dado no datasheet" % (f, lo, hi, cel["nome"]))


def cell_mpp(T_c, G, fluence=0.0, celula=CELULA_PADRAO, formulacao=None):
    """Ponto de maxima potencia da celula.
    formulacao='datasheet_pmp' (padrao das celulas por razao; a do codigo anterior): j = (Jmp + dJ dT) G/Gref; v = Vmp + dV dT; P = j v (Pmp/Pmp0); Vmp com razao Vmp/Vmp0.
    formulacao='consistente' (F-01, opt-in): Imp0*ri e Vmp0*rv a 28 C, depois soma dJ dT e dV dT DEGRADADOS; P = j v. Unica opcao das celulas AZUR (valores absolutos).
    Sem termo logaritmico de G na tensao e linear em G: [HIPOTESE DECLARADA]. Fluencia 0/None = BOL."""
    cel = _celula(celula)
    form = formulacao or ("datasheet_pmp" if cel["modo"] == "razao" else "consistente")
    if form not in FORMULACOES:
        raise ValueError("formulacao deve ser uma de %s" % (FORMULACOES,))
    if cel["modo"] == "absoluto" and form == "datasheet_pmp":
        raise ValueError("celula %s nao tem razao Pmp/Pmp0 (datasheet absoluto): use formulacao='consistente'" % celula)
    f = float(fluence) if fluence else 0.0
    dT = T_c - cel["t_ref"]
    bol = f <= 0.0
    if not bol:
        _checa_dominio(cel, f)
    if cel["modo"] == "razao":
        if bol:
            rp = rv = ri = 1.0
            dj, dv = cel["dj"][0], cel["dv"][0]
        else:
            rp, rv, ri = (_interp_razao(f, cel["flu_r"], cel[k]) for k in ("rp", "rv", "ri"))
            dj, dv = (float(np.interp(f, cel["flu_c"], list(cel[k]))) for k in ("dj", "dv"))
        if form == "datasheet_pmp":
            j = (cel["jmp"] + dj * dT) * G / cel["g_ref"]
            v = cel["vmp"] + dv * dT
            p = j * v * rp
            vmp = v * rv
        else:
            j = (cel["jmp"] * ri + dj * dT) * G / cel["g_ref"]
            v = cel["vmp"] * rv + dv * dT
            p = j * v
            vmp = v
    else:
        vmp0 = _interp_abs(f, cel["flu_a"], cel["vmp_a"])
        imp0 = _interp_abs(f, cel["flu_a"], cel["imp_a"]) / cel["area_cm2"]
        dj, dv = (float(np.interp(f, cel["flu_c"], list(cel[k]))) for k in ("dj", "dv"))
        j = (imp0 + dj * dT) * G / cel["g_ref"]
        v = vmp0 + dv * dT
        p = j * v
        vmp = v
    return {"pmp_W_cm2": p, "pmp_W_m2": p * 1e4, "vmp_V": vmp, "imp_A_cm2": p / vmp, "eff": p * 1e4 / G,
            "extrapolado_T": not (cel["faixa_T"][0] <= T_c <= cel["faixa_T"][1]), "celula": celula if isinstance(celula, str) else cel["nome"], "formulacao": form}


def size_array(p_req_w=P_REQ_W, T_c=T_ARRAY_HOT, G=G_DESIGN, fluence=FLUENCE_EOL, uv=UV_LOSS, f_other=F_OTHER,
               pf=PACKING, cell_cm2=None, pointing_deg=POINTING_DEG, celula=CELULA_PADRAO, formulacao=None):
    """Area para entregar p_req_w na saida do arranjo (EOL). cell_cm2=None => area da celula do catalogo; se [DADO AUSENTE] (Prime), usa CELL_DESIGN_CM2 (hipotese)."""
    cel = _celula(celula)
    if cell_cm2 is None:
        cell_cm2 = cel["area_cm2"] if cel["area_cm2"] else CELL_DESIGN_CM2
    c = cell_mpp(T_c, G, fluence, celula, formulacao)
    p_m2 = c["pmp_W_m2"] * math.cos(math.radians(pointing_deg)) * (1.0 - uv) * f_other
    a_cells = p_req_w / p_m2
    n = math.ceil(a_cells / (cell_cm2 * 1e-4))
    out = {"p_cell_util_W_m2": p_m2, "A_cells_m2": a_cells, "A_panel_m2": a_cells / pf, "n_cells": n,
           "eff_cell_hot_eol": c["eff"], "vmp_cell_V": c["vmp_V"], "extrapolado_T": c["extrapolado_T"],
           "celula": c["celula"], "formulacao": c["formulacao"], "cell_cm2": cell_cm2}
    if cel.get("area_montagem_cm2"):
        out["A_montagem_m2"] = n * cel["area_montagem_cm2"] * 1e-4
    return out


def pv_power_w(a_cells_m2, T_c, G, sunlit_fraction=1.0, fluence=FLUENCE_EOL, uv=UV_LOSS, f_other=F_OTHER, pointing_deg=POINTING_DEG,
               celula=CELULA_PADRAO, formulacao=None):
    """Interface para o Marco 2b: potencia instantanea na saida do arranjo [W]. sunlit_fraction vem do eclipse do Marco 1."""
    c = cell_mpp(T_c, G, fluence, celula, formulacao)
    return a_cells_m2 * c["pmp_W_m2"] * math.cos(math.radians(pointing_deg)) * (1.0 - uv) * f_other * sunlit_fraction


def t_eq_c(G, fluence, eps_back, alpha_s=None, eps_front=None, celula=CELULA_PADRAO, formulacao=None):
    """Equilibrio termico por area de celula (sem substrato, sem IR/albedo da Terra): alpha G - P_el(T) = (eps_f+eps_b) sigma (T^4 - Ts^4). Bissecao.
    alpha/eps frontais vem da celula; se [DADO AUSENTE] (AZUR: emitancia), exige o argumento."""
    cel = _celula(celula)
    a_s = cel["alpha"] if alpha_s is None else alpha_s
    e_f = cel["eps"] if eps_front is None else eps_front
    if a_s is None or e_f is None:
        raise ValueError("alpha/eps frontal [DADO AUSENTE] para %s: informe alpha_s e eps_front" % cel["nome"])

    def f(t):
        return a_s * G - cell_mpp(t, G, fluence, celula, formulacao)["pmp_W_m2"] - (e_f + eps_back) * SIGMA * ((t + 273.15) ** 4 - T_SPACE ** 4)
    lo, hi = -150.0, 250.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    t = 0.5 * (lo + hi)
    return t, f(t)


def fator_incidencia_1_eixo(beta_deg):
    """Sensibilidade (NAO e o padrao): arranjo com rastreamento de 1 eixo em orbita SSO => fator cos(beta) sobre a potencia. [CALCULADO]"""
    return math.cos(math.radians(beta_deg))


def comparar_celulas(fluencias=(1e14, 2.5e14, 5e14), **kw):
    """Linhas [celula, formulacao, fluencia, A_celulas_m2, n_celulas, dA_% vs XTJ_29p5 padrao] ou erro de dominio. Mesmas hipoteses (T, G, UV, F_OTHER)."""
    linhas = []
    for nome, cel in CELULAS.items():
        for form in (FORMULACOES if cel["modo"] == "razao" else ("consistente",)):
            for f in fluencias:
                base = size_array(fluence=f, **kw) if f >= 1e14 else None
                try:
                    d = size_array(fluence=f, celula=nome, formulacao=form, **kw)
                    dif = None if base is None else 100.0 * (d["A_cells_m2"] / base["A_cells_m2"] - 1.0)
                    linhas.append([nome, form, f, d["A_cells_m2"], d["n_cells"], dif])
                except ValueError as e:
                    linhas.append([nome, form, f, None, None, str(e)[:90]])
    return linhas


def verifica_consistencia_fv(contrato=None, orbital=None, rtol=1e-12):
    """Compara constantes duplicadas com o contrato (p_pv) e o modelo orbital (S_NOMINAL). Lista vazia = consistente."""
    div = []
    if contrato is not None and not math.isclose(P_REQ_W, contrato["p_pv"], rel_tol=rtol):
        div.append("P_REQ_W=%r != contrato['p_pv']=%r" % (P_REQ_W, contrato["p_pv"]))
    if orbital is not None and not math.isclose(S_NOM, orbital.S_NOMINAL, rel_tol=rtol):
        div.append("S_NOM=%r != modelo_orbital.S_NOMINAL=%r" % (S_NOM, orbital.S_NOMINAL))
    return div


def run_selftests():
    res, M = {}, {}

    def chk(name, fn):
        try:
            fn()
            res[name] = "PASS"
        except AssertionError as e:
            res[name] = "FAIL: " + str(e)[:200]
        except Exception as e:
            res[name] = "ERROR " + type(e).__name__ + ": " + str(e)[:200]

    def t_sigma():
        M["sigma"] = SIGMA
        assert abs(SIGMA / 5.670374419e-8 - 1.0) < 1e-8

    def t_eff():
        c = cell_mpp(28.0, G_REF)
        M["eff_ref"] = c["eff"]
        assert abs(c["eff"] - EFF_MP) < 0.002

    def t_ff():
        ff = JMP * VMP / (JSC * VOC)
        M["ff_calc"] = ff
        assert abs(ff - CFF) < 0.01

    def t_load():
        e = 17.14e-3 * 2.310 * 1e4 / G_REF
        M["eff_load_calc"] = e
        assert abs(e - EFF_LOAD) < 0.002

    def t_table():
        iv = RAD_I * RAD_V
        M["IxV_vs_P_datasheet"] = [[float(a), float(b)] for a, b in zip(iv, RAD_P)]
        M["dif_max_IxV_P"] = float(np.max(np.abs(iv - RAD_P)))
        assert np.max(np.abs(iv - RAD_P)) < 0.0125

    def t_mono():
        p = [cell_mpp(t, G_DESIGN, FLUENCE_EOL)["pmp_W_m2"] for t in np.arange(15.0, 90.0, 5.0)]
        assert all(p[i + 1] < p[i] for i in range(len(p) - 1))
        q = [cell_mpp(65.0, G_DESIGN, f)["pmp_W_m2"] for f in (1e14, 2e14, 5e14, 1e15)]
        assert all(q[i + 1] < q[i] for i in range(len(q) - 1))

    def t_edge():
        c = cell_mpp(28.0, G_REF, 1e14)
        assert abs(c["pmp_W_m2"] / cell_mpp(28.0, G_REF, 0.0)["pmp_W_m2"] - 0.95) < 1e-9

    def t_lin():
        a, b = size_array(), size_array(p_req_w=2 * P_REQ_W)
        assert abs(b["A_cells_m2"] / a["A_cells_m2"] - 2.0) < 1e-12

    def t_balance():
        t, r = t_eq_c(G_DESIGN, FLUENCE_EOL, 0.5)
        M["t_eq_eps0.5"] = t
        M["residuo_balanco_W_m2"] = r
        assert abs(r) < 1e-6

    def t_domain():
        try:
            cell_mpp(65.0, G_DESIGN, 5e13)
        except ValueError:
            return
        raise AssertionError("deveria recusar fluencia fora do datasheet")

    def t_repro():
        assert size_array() == size_array()

    def t_regressao():
        d = size_array()
        M["regressao"] = {"n": d["n_cells"], "A_cells": d["A_cells_m2"], "A_panel": d["A_panel_m2"], "p": d["p_cell_util_W_m2"]}
        assert d["n_cells"] == 27073 and abs(d["A_cells_m2"] - 161.49) < 0.01 and abs(d["A_panel_m2"] - 179.43) < 0.01 and abs(d["p_cell_util_W_m2"] - 309.62) < 0.01
        assert d["formulacao"] == "datasheet_pmp" and d["celula"] == "XTJ_29p5"
        p_entregue = d["n_cells"] * 59.65e-4 * d["p_cell_util_W_m2"]
        M["p_entregue_W"] = p_entregue
        assert 50000.0 <= p_entregue < 50002.0

    def t_azur():
        for nome, e_bol, e_f in (("AZUR_3G30C_CELL", 0.293, 0.277), ("AZUR_3G30A_CIC", 0.290, 0.274)):
            a = cell_mpp(28.0, 1367.0, 0.0, nome)["eff"]
            b = cell_mpp(28.0, 1367.0, 2.5e14, nome)["eff"]
            M["eff_%s" % nome] = [a, b]
            assert abs(a - e_bol) < 0.001 and abs(b - e_f) < 0.001, (nome, a, b)

    def t_prime():
        e = 17.5e-3 * 2.406 * 1e4 / 1353.0
        M["prime_JxV_eff"] = e
        M["prime_JxV_excesso_pct"] = 100.0 * (e / 0.307 - 1.0)
        assert abs(e - 0.307) < 0.005
        for nome in ("XTJ_PRIME_US", "XTJ_PRIME_ECSS"):
            c = cell_mpp(28.0, 1353.0, 1e14, nome)
            assert abs(c["pmp_W_m2"] / cell_mpp(28.0, 1353.0, 0.0, nome)["pmp_W_m2"] - 0.94) < 1e-9

    def t_form():
        a = cell_mpp(28.0, G_REF, 2.5e14, formulacao="datasheet_pmp")["pmp_W_m2"]
        b = cell_mpp(28.0, G_REF, 2.5e14, formulacao="consistente")["pmp_W_m2"]
        M["28C_pmp_vs_consistente"] = [a, b]
        assert abs(b / a - 1.0) < 0.02
        s0, s1 = size_array(formulacao="datasheet_pmp"), size_array(formulacao="consistente")
        M["F01_dA_pct"] = 100.0 * (s1["A_cells_m2"] / s0["A_cells_m2"] - 1.0)
        assert 0.5 < M["F01_dA_pct"] < 2.5

    def t_dominios():
        for nome, f in (("AZUR_3G30C_CELL", 5e15), ("XTJ_PRIME_US", 5e13), ("XTJ_PRIME_ECSS", 2e16)):
            try:
                cell_mpp(65.0, G_DESIGN, f, nome)
            except ValueError:
                continue
            raise AssertionError("deveria recusar %s em %g" % (nome, f))
        cell_mpp(65.0, G_DESIGN, 0.0, "XTJ_PRIME_US")
        try:
            cell_mpp(65.0, G_DESIGN, 1e14, "AZUR_3G30C_CELL", "datasheet_pmp")
        except ValueError:
            pass
        else:
            raise AssertionError("AZUR nao tem razao Pmp/Pmp0")
        try:
            cell_mpp(65.0, G_DESIGN, 1e14, "inexistente")
        except ValueError:
            pass
        else:
            raise AssertionError("celula inexistente")

    def t_eq_dado_ausente():
        try:
            t_eq_c(G_DESIGN, 2.5e14, 0.5, celula="AZUR_3G30C_CELL")
        except ValueError:
            pass
        else:
            raise AssertionError("emitancia AZUR [DADO AUSENTE] deveria exigir argumento")
        t, r = t_eq_c(G_DESIGN, 2.5e14, 0.5, celula="AZUR_3G30C_CELL", eps_front=0.85)
        assert abs(r) < 1e-6

    def t_consist():
        assert verifica_consistencia_fv({"p_pv": 50000.0}) == []
        assert verifica_consistencia_fv({"p_pv": 49000.0}) != []

    for n, f in (("sigma", t_sigma), ("eficiencia_ref", t_eff), ("fill_factor", t_ff), ("eficiencia_carga", t_load), ("tabela_radiacao_IxV_vs_P", t_table),
                 ("monotonia_T_fluencia", t_mono), ("limite_1e14", t_edge), ("linearidade_area", t_lin), ("balanco_termico_residuo", t_balance),
                 ("dominio_fluencia", t_domain), ("reprodutibilidade", t_repro), ("regressao_contrato_latex", t_regressao),
                 ("eficiencia_AZUR_vs_datasheet", t_azur), ("consistencia_interna_Prime", t_prime), ("formulacao_F01", t_form),
                 ("dominios_e_erros_celulas", t_dominios), ("DADO_AUSENTE_exige_argumento", t_eq_dado_ausente), ("consistencia_contrato", t_consist)):
        chk(n, f)
    return res, M


def run_report():
    base = size_array()
    out = {"G_design_Wm2_afelio": G_DESIGN, "R_au_afelio_perielio": [R_AU_APH, R_AU_PER], "base": base, "atitude": ATITUDE_HIPOTESE}
    out["razoes_degradacao_em_FLUENCE_EOL"] = {"Pmp": _log_interp(FLUENCE_EOL, RAD_P), "Vmp": _log_interp(FLUENCE_EOL, RAD_V), "Imp": _log_interp(FLUENCE_EOL, RAD_I),
                                              "dJmp_uA": _lin_coef(FLUENCE_EOL, DJMP) * 1e6, "dVmp_mV": _lin_coef(FLUENCE_EOL, DVMP) * 1e3}
    c28 = cell_mpp(28.0, G_REF)
    out["etapas_W_m2_celula"] = {"datasheet_28C_G1353": c28["pmp_W_m2"], "aphelio_28C_BOL": cell_mpp(28.0, G_DESIGN)["pmp_W_m2"],
                                 "aphelio_65C_BOL": cell_mpp(65.0, G_DESIGN)["pmp_W_m2"], "aphelio_65C_EOL_rad": cell_mpp(65.0, G_DESIGN, FLUENCE_EOL)["pmp_W_m2"],
                                 "aphelio_65C_EOL_rad_UV": base["p_cell_util_W_m2"]}
    sens = []

    def row(nome, **kw):
        d = size_array(**kw)
        sens.append([nome, d["A_cells_m2"], 100.0 * (d["A_cells_m2"] / base["A_cells_m2"] - 1.0), d["A_panel_m2"], d["n_cells"], d["extrapolado_T"]])
    row("base")
    for T in (45.0, 85.0):
        row("T_array=%g C" % T, T_c=T)
    for f in (1e14, 5e14):
        row("fluencia=%.0e" % f, fluence=f)
    row("UV=0", uv=0.0)
    row("UV=10%", uv=0.10)
    row("f_other=0.97", f_other=0.97)
    row("pf=0.80", pf=0.80)
    row("pf=0.95", pf=0.95)
    row("perielio G", G=S_NOM / R_AU_PER ** 2)
    row("G=1361 (sem 1/R2)", G=S_NOM)
    row("apontamento 2 deg", pointing_deg=2.0)
    row("1 eixo, beta=58.37 deg (cos beta)", pointing_deg=58.37416)
    row("1 eixo, beta=70 deg", pointing_deg=70.0)
    row("celula 26.62 cm2", cell_cm2=26.62)
    row("formulacao consistente (F-01)", formulacao="consistente")
    out["sensibilidade_OAT_[caso | A_celulas_m2 | dA_% | A_painel_m2 | n_celulas | T_extrapolada]"] = sens
    out["comparacao_celulas_[celula | formulacao | fluencia | A_celulas_m2 | n_celulas | dA_% vs padrao]"] = comparar_celulas()
    teq = {}
    for eb in (0.30, 0.50, 0.85):
        t, r = t_eq_c(G_DESIGN, FLUENCE_EOL, eb)
        teq["eps_back=%.2f" % eb] = {"T_eq_C": t, "residuo": r}
    out["T_equilibrio_celula_C_(sem substrato, sem IR/albedo)"] = teq
    out["legado_3_2"] = {"A_celulas_m2": 52416 * 30.18e-4, "n_celulas": 52416, "P_pre_buck_65C_EOL_kW_@1361": 49.733 / 0.91,
                         "Pmp_catalogo_legado_mW_cm2": 17.5 * 2.406, "Pmp_catalogo_datasheet_mW_cm2": 17.02 * 2.348}
    v_cold = {}
    for T in (28.0, 65.0, 75.0):
        c = cell_mpp(T, G_DESIGN, FLUENCE_EOL)
        v_cold["T=%g" % T] = {"Vmp_EOL_V": c["vmp_V"], "Voc_BOL_V": VOC + _lin_coef(0.0, DVOC) * (T - T_REF)}
    out["tensoes_celula_para_2b"] = v_cold
    return out


if __name__ == "__main__":
    _tests, _meas = run_selftests()
    _rep = run_report()
    print(json.dumps({"testes": _tests, "medidas": _meas, "relatorio": _rep}, indent=1, default=float, ensure_ascii=False))
