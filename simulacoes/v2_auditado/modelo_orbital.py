"""modelo_orbital.py -- Marco 1 (versao final, escopo enxuto). Reconstruido do zero.

Etiquetas: [FONTE] valor em fonte identificada | [FONTE-RESUMO] valor visto apenas em resumo de busca, texto integral NAO lido por mim
| [CALCULADO] | [HIPOTESE DECLARADA] | [PENDENTE] | [NAO VERIFICADO].
Escopo: Sol (USNO), SSO circular (J2 secular), LTAN->RAAN->beta, eclipse (cone + penumbra + Terra oblata WGS84), fator de visao da Terra,
fluxos ambientais no radiador. NAO modelados (limitacoes declaradas): J3-J6, arrasto, terceiro corpo, escurecimento de limbo,
J2 de curto periodo no eclipse operacional, TT/UT1. Nao validado experimentalmente (sem TVAC/orbita).
Testes: test_modelo_orbital.py (pytest).  Relatorio de relevancia: marco1_relatorio.py.

REVISAO MODULO #2 (01/12/2026). Mudancas (achados O-01..O-08):
 O-01  AMBIENTES: casos de projeto transcritos de Anderson et al. (2001), NASA/TM-2001-210592 (alta inclinacao) + o legado SP-8067.
       AMBIENTE_PROJETO substitui o ambiente nominal (decisao do usuario). Correcao do albedo pelo SZA (Anderson, eq. p.6; valida ate 65 deg).
 O-02  r_fonte_m (opt-in): fonte de albedo/OLR em Re+30 km (Anderson, sec. 3.4.1). Default None = Re (regressao preservada).
 O-03  EPS_RAD/ALPHA_RAD (defaults legados 0.88/0.14) REMOVIDOS: radiator_env exige eps e alpha (fonte unica: COATINGS de modelo_termico/contrato).
 O-05  dr_sombra_m: espessura equivalente da atmosfera somada aos semi-eixos da sombra (default 0). Valores de referencia em SOMBRA_ATM_REFERENCIAS_M.
 O-06  periodo nodal (J2) implementado; PERIODO_PADRAO = "nodal". Use periodo="kepler" para reproduzir o contrato anterior (T_ORB = 5926.379 s).
 O-07  guarda de dominio em sso_inclination_deg; __main__ sem 'result'; THR_* mantidas (podem ser usadas por marco1_relatorio.py).
IMPACTO NO CONTRATO: nenhum ate que modelo_termico/contrato adotem periodo nodal e AMBIENTE_PROJETO (Modulos #7 e Gate Final).
REVISAO 2 DO MODULO #2 (01/12/2026), itens de "limitacoes" aprovados pelo usuario (so o que nao exige dado inventado):
 L-1  gravidade zonal generica (acc_zonal / propagate_zonal): os J_n sao fornecidos pelo chamador. J3..J6 [DADO AUSENTE] (ZONAIS_J_ONDE_ACHAR).
      Arrasto e terceiro corpo NAO implementados (dados ausentes: densidade/Cd A/m; efemeride lunar).
 L-2  albedo geografico NAO implementado (exige campo CERES [DADO AUSENTE]); implementado albedo_model='cap' (integral lambertiana de calota, Terra uniforme).
 L-3  radiador isolado: geometria do satelite [DADO AUSENTE]; nada implementado.
 L-4  eclipse mode='disk': integra o disco solar contra o elipsoide (penumbra sem aproximacao de esfera de raio efetivo). Escurecimento de limbo: limb_u (default 0 = disco uniforme) [DADO AUSENTE].
 L-5  sensibilidade_tempo(): efeito de um deslocamento de tempo (ordem de UT1/TT/segundos intercalares) sem tabelas EOP.
"""
import math
import json
from datetime import datetime, timezone, timedelta
import numpy as np

# ---------------------------------------------------------------- constantes
WGS84_A_M = 6378137.0            # [FONTE-RESUMO] NGA.STND.0036_1.0.0_WGS84 (2014-07-08), Tab. 3.1: semi-eixo maior [m]
WGS84_INV_F = 298.257223563      # [FONTE-RESUMO] idem, 1/f [-]
WGS84_GM = 3.986004418e14        # [FONTE-RESUMO] idem, GM [m3/s2]
WGS84_J2 = 1.082629821313e-3     # [CALCULADO] reproduz o J2 derivado dos parametros definidores do WGS84 (dif. relativa 7e-14; omega = 7292115e-11 rad/s [NAO VERIFICADO])
WGS84_B_M = WGS84_A_M * (1.0 - 1.0 / WGS84_INV_F)   # [CALCULADO] semi-eixo menor [m]
R_SUN_M = 6.957e8                # [FONTE-RESUMO] IAU 2015 Res. B3, raio solar nominal [m]
AU_M = 149597870700.0            # [FONTE-RESUMO] IAU 2012 Res. B2 (exato) [m]
S_NOMINAL = 1361.0               # [FONTE-RESUMO] IAU 2015 B3 / Kopp & Lean 2011: 1360.8 +- 0.5 W/m2
SUN_MEAN_LON_RATE_DEG_DAY = 0.98564736   # [FONTE] USNO, Approximate Solar Coordinates (q = 280.459 + 0.98564736 D), pagina lida em 01/12/2026
SUN_RATE_RAD_S = math.radians(SUN_MEAN_LON_RATE_DEG_DAY) / 86400.0   # [CALCULADO] taxa do Sol medio = alvo da precessao SSO
ALBEDO = 0.30                    # [FONTE] NASA SP-8067 (1971) p.27: 0.30 +- 0.02 (media global anual). Ver AMBIENTES para casos de projeto.
Q_IR = 237.0                     # [FONTE] idem p.27: 237 +- 7 W/m2 (media global anual)
THR_ECL_S = 11.28                # [HIPOTESE DECLARADA] limiar de eclipse aprovado pelo usuario [s] (uso em marco1_relatorio.py: A CONFERIR)
THR_Q_WM2 = 2.8                  # [HIPOTESE DECLARADA] limiar de fluxo absorvido aprovado pelo usuario [W/m2] (idem)

PERIODO_PADRAO = "nodal"         # [HIPOTESE DECLARADA] decisao do usuario (01/12/2026): periodo nodal nos modelos
TOA_ALT_M = 30e3                 # [FONTE] Anderson et al. (2001) sec. 3.4.1 (p.4): fonte de albedo e OLR em Re + 30 km
SZA_MAX_VALIDO_DEG = 65.0        # [FONTE] Anderson (2001) p.8: correcao de albedo valida ate SZA 65 deg; acima, mantem-se c(65) [HIPOTESE DECLARADA]

# Ambientes radiativos. olr [W/m2] e albedo (SZA = 0) referidos a Re+30 km. corr_sza: soma c(SZA) ao albedo (Anderson p.6).
# Casos 'anderson_*': Tabelas 4.2.3-1..3 (alta inclinacao) e 4.2.1-1 de Anderson et al. (2001), NASA/TM-2001-210592. [FONTE]
# Transcricao conferida celula a celula contra as paginas 15-17 do PDF (Tab. 4.2.3-3) e p.6 (coeficientes) em 01/12/2026 => conferir=False em todos os casos.
# Nota de rodape de Anderson (Tab. 4.2.3-3): os valores de OLR maximo de 6 h e 24 h (221*, 217*) incluem dados do lado escuro e podem SUBESTIMAR o maximo
# de satelites SSO sempre iluminados (dawn-dusk) em ~15 W/m2. Os de 16 s a 90 min nao tem essa ressalva.
AMBIENTES = {
    "legado_sp8067": dict(olr=237.0, albedo=0.30, corr_sza=False, conferir=False,
                          fonte="NASA SP-8067 (1971) p.27, media global anual; so vale para constantes de tempo longas"),
    "anderson_media_alta_incl": dict(olr=211.0, albedo=0.23, corr_sza=True, conferir=False, fonte="Anderson 2001, Tab. 4.2.3-3, i >= ~90 deg, media"),
    "anderson_quente_24h": dict(olr=232.0, albedo=0.23, corr_sza=True, conferir=False, fonte="Anderson 2001, hot case 24 h, combinado"),
    "anderson_quente_896s_comb": dict(olr=259.0, albedo=0.28, corr_sza=True, conferir=False, fonte="Anderson 2001, hot case 896 s, combinado"),
    "anderson_quente_896s_olrmax": dict(olr=294.0, albedo=0.20, corr_sza=True, conferir=False, fonte="Anderson 2001, hot case 896 s, OLR maximo"),
    "anderson_frio_24h_olrmin": dict(olr=205.0, albedo=0.24, corr_sza=True, conferir=False, fonte="Anderson 2001, cold case 24 h, OLR minimo"),
    "anderson_quente_24h_albmax": dict(olr=224.0, albedo=0.24, corr_sza=True, conferir=False, fonte="Anderson 2001, Tab. 4.2.3-3, hot case 24 h, albedo maximo"),
    "anderson_frio_24h_albmin": dict(olr=231.0, albedo=0.18, corr_sza=True, conferir=False, fonte="Anderson 2001, Tab. 4.2.3-3, cold case 24 h, albedo minimo"),
    "anderson_quente_16s_olrmax": dict(olr=332.0, albedo=0.22, corr_sza=True, conferir=False, fonte="Anderson 2001, Tab. 4.2.3-3, hot case 16 s, OLR maximo"),
    "anderson_quente_90min_olrmax": dict(olr=250.0, albedo=0.22, corr_sza=True, conferir=False, fonte="Anderson 2001, Tab. 4.2.3-3, hot case 90 min, OLR maximo"),
    "anderson_quente_30min_olrmax": dict(olr=284.0, albedo=0.20, corr_sza=True, conferir=False, fonte="Anderson 2001, Tab. 4.2.3-3, hot case 30 min, OLR maximo"),
    "anderson_quente_24h_olrmax": dict(olr=217.0, albedo=0.20, corr_sza=True, conferir=False,
                                       fonte="Anderson 2001, Tab. 4.2.3-3, hot case 24 h, OLR maximo (*): pode subestimar ~15 W/m2 em SSO sempre iluminado"),
}
# [HIPOTESE DECLARADA] caso de projeto, ESCOLHIDO POR MIM (o usuario decidiu substituir o ambiente, sem indicar o caso). Criterio de Anderson (p.8):
# tempo de media compativel com a constante de tempo do sistema. Pele do radiador isolada: c_area/(2*4*eps*sigma*T^3) ~ 4e2 s (ordem de grandeza,
# T ~ 307 K) -> 896 s. Mas a malha completa (c_fluid, c_mod, BESS) tem constantes bem maiores; 896 s e CONSERVADOR frente a 30 min (284 W/m2) e
# 90 min (250 W/m2). A constante de tempo real deve sair do modelo_termico (Modulo #7). Trocar aqui muda o Q ambiente do radiador. CONFIRMAR.
AMBIENTE_PROJETO = "anderson_quente_896s_olrmax"

# Aumento equivalente do raio de sombra por atmosfera [m]. [FONTE] NASA/Espenak, "Enlargement of Earth's Shadows" (LEcat5/shadow.html), lido
# em 01/12/2026: convencoes de eclipse LUNAR (Danjon: camada opaca de ~75 km; Kuhl: borda da umbra ~ camada de 120-150 km; Chauvenet: +1/50 do raio).
# [NAO VERIFICADO] a aplicabilidade desses valores ao eclipse de um satelite em LEO (limiar de iluminacao do arranjo FV) NAO esta estabelecida.
# Li et al. (2019, ASR, shadow function com efeito atmosferico) nao foi lido (acesso negado). Default do modelo: 0.
SOMBRA_ATM_REFERENCIAS_M = {"nenhuma": 0.0, "danjon_75km": 75e3, "kuhl_120km": 120e3, "kuhl_150km": 150e3}
LIMB_U_DEFAULT = 0.0             # [DADO AUSENTE] coeficiente linear de escurecimento de limbo, I(mu) = 1 - u (1 - mu). 0 = disco uniforme (hipotese do legado).
ZONAIS_J = {2: WGS84_J2}         # J3..J6 [DADO AUSENTE]: nao preencher de memoria
ZONAIS_J_ONDE_ACHAR = ("Coeficientes zonais do EGM2008 (NGA / ICGEM, icgem.gfz-potsdam.de); NGA.STND.0036 (WGS84) para a definicao. "
                       "Relacao padrao J_n = -sqrt(2n+1) * C_n0(normalizado) [NAO VERIFICADO em fonte lida]")


def rad(x):
    return math.radians(x)


def deg(x):
    return math.degrees(x)


# ---------------------------------------------------------------- tempo e Sol
def jd_from_datetime(dt):
    """JD = 2440587.5 + t_unix/86400 (UTC, sem segundos intercalares tratados). [CALCULADO]"""
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return 2440587.5 + dt.timestamp() / 86400.0


def sun_usno(jd):
    """Algoritmo USNO de baixa precisao ('Computing Approximate Solar Coordinates', ~1 arcmin) [FONTE: pagina USNO lida em 01/12/2026; constantes conferidas].
    D = JD-2451545; g = 357.529+0.98560028 D; q = 280.459+0.98564736 D; L = q+1.915 sin g+0.020 sin 2g;
    R = 1.00014-0.01671 cos g-0.00014 cos 2g [UA]; e = 23.439-0.00000036 D; EqT = q/15 - RA [h]."""
    D = jd - 2451545.0
    g = rad((357.529 + 0.98560028 * D) % 360.0)
    q = (280.459 + 0.98564736 * D) % 360.0
    L = rad((q + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g)) % 360.0)
    R = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2.0 * g)
    e = rad(23.439 - 0.00000036 * D)
    ra = math.atan2(math.cos(e) * math.sin(L), math.cos(L))
    dec = math.asin(math.sin(e) * math.sin(L))
    eqt_h = (q / 15.0 - deg(ra) / 15.0 + 12.0) % 24.0 - 12.0
    vec = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
    return {"vec": vec, "ra_deg": deg(ra) % 360.0, "dec_deg": deg(dec), "R_au": R, "q_deg": q, "eqt_min": eqt_h * 60.0}


# ---------------------------------------------------------------- orbita
def kepler_period_s(alt_m):
    """T = 2 pi sqrt(a^3/GM), a = a_eq + h, orbita circular [CALCULADO]."""
    a = WGS84_A_M + alt_m
    return 2.0 * math.pi * math.sqrt(a ** 3 / WGS84_GM)


def secular_raan_rad_s(alt_m, inc_deg, ecc=0.0):
    """dOmega/dt = -(3/2) J2 (Re/p)^2 n cos i, p = a(1-e^2).
    Deducao em marco1_documento_tecnico.md (Lagrange + media orbital). [NAO VERIFICADO em fonte lida; verificado por propagador numerico]"""
    a = WGS84_A_M + alt_m
    n = math.sqrt(WGS84_GM / a ** 3)
    p = a * (1.0 - ecc ** 2)
    return -1.5 * WGS84_J2 * (WGS84_A_M / p) ** 2 * n * math.cos(rad(inc_deg))


def secular_raan_deg_day(alt_m, inc_deg, ecc=0.0):
    return deg(secular_raan_rad_s(alt_m, inc_deg, ecc)) * 86400.0


def sso_inclination_deg(alt_m, ecc=0.0):
    """Condicao heliossincrona: dOmega/dt = taxa do Sol medio  =>  cos i = -Omega_sun / (1.5 J2 (Re/p)^2 n). [CALCULADO]
    ValueError se nao houver solucao (|cos i| > 1: altitude alta demais)."""
    a = WGS84_A_M + alt_m
    n = math.sqrt(WGS84_GM / a ** 3)
    p = a * (1.0 - ecc ** 2)
    c = -SUN_RATE_RAD_S / (1.5 * WGS84_J2 * (WGS84_A_M / p) ** 2 * n)
    if not -1.0 <= c <= 1.0:
        raise ValueError("sem orbita heliossincrona para h = %.0f km (cos i = %.3f fora de [-1, 1])" % (alt_m / 1e3, c))
    return deg(math.acos(c))


def nodal_period_s(alt_m, inc_deg=None, ecc=0.0):
    """Periodo do argumento de latitude (nodal) para orbita circular com J2 secular:
    u_dot = n [1 + (3/4) J2 (Re/a)^2 (6 - 8 sin^2 i)]  (= M_dot + omega_dot), T_nodal = 2 pi / u_dot = T_kepler / fator.
    [NAO VERIFICADO em fonte lida: forma padrao dos efeitos seculares de J2 (Vallado/Curtis); CONFERIR]. a = Re + h tratado como semi-eixo medio."""
    if ecc != 0.0:
        raise NotImplementedError("periodo nodal implementado so para orbita circular")
    inc = sso_inclination_deg(alt_m) if inc_deg is None else inc_deg
    a = WGS84_A_M + alt_m
    fator = 1.0 + 0.75 * WGS84_J2 * (WGS84_A_M / a) ** 2 * (6.0 - 8.0 * math.sin(rad(inc)) ** 2)
    return kepler_period_s(alt_m) / fator


def orbit_period_s(alt_m, inc_deg=None, periodo=None):
    """periodo: 'kepler' | 'nodal' | None (= PERIODO_PADRAO)."""
    p = PERIODO_PADRAO if periodo is None else periodo
    if p == "kepler":
        return kepler_period_s(alt_m)
    if p == "nodal":
        return nodal_period_s(alt_m, inc_deg)
    raise ValueError("periodo deve ser 'kepler' ou 'nodal' (recebido %r)" % (p,))


def orbit_frame(raan, inc):
    """Base (P, Q, h): P = direcao do no ascendente, Q = P rotacionado de 90 deg no plano, h = P x Q (normal). [rad]"""
    cO, sO, ci, si = math.cos(raan), math.sin(raan), math.cos(inc), math.sin(inc)
    P = np.array([cO, sO, 0.0])
    Q = np.array([-sO * ci, cO * ci, si])
    return P, Q, np.cross(P, Q)


def orbit_geometry(dt, ltan_h, alt_m, inc_deg=None, raan_deg=None, convention="mean", const_sun_dist=False,
                   shift_s=0.0, rsun_m=R_SUN_M, au_m=AU_M, periodo=None):
    """LTAN -> RAAN -> beta.  Omega = alpha_ref + 15 deg (LTAN - 12 h).
    convention='mean' (padrao, [HIPOTESE DECLARADA] por decisao do usuario): alpha_ref = q (longitude media do Sol, USNO).
    convention='apparent': alpha_ref = ascensao reta do Sol verdadeiro. beta = asin(h . s). T_s segue 'periodo' (padrao PERIODO_PADRAO)."""
    s = sun_usno(jd_from_datetime(dt) + shift_s / 86400.0)
    inc = sso_inclination_deg(alt_m) if inc_deg is None else inc_deg
    ref = s["q_deg"] if convention == "mean" else s["ra_deg"]
    raan = (ref + 15.0 * (ltan_h - 12.0)) % 360.0 if raan_deg is None else raan_deg
    _, _, h = orbit_frame(rad(raan), rad(inc))
    beta = deg(math.asin(max(-1.0, min(1.0, float(h @ s["vec"])))))
    R_au = 1.0 if const_sun_dist else s["R_au"]
    rs = math.asin(rsun_m / (R_au * au_m))
    return {"beta_deg": beta, "raan_deg": raan, "inc_deg": inc, "sun": s["vec"], "rs_rad": rs,
            "T_s": orbit_period_s(alt_m, inc, periodo), "T_kepler_s": kepler_period_s(alt_m),
            "q_deg": s["q_deg"], "eqt_min": s["eqt_min"], "R_au": R_au}


# ---------------------------------------------------------------- eclipse
def sunlit_fraction(g, rs, re, legacy=False, clip=True):
    """Fracao do disco solar visivel. g = separacao angular Sol-centro da Terra, rs/re = raios angulares (rad); re pode ser array.
    Area da interseccao de dois discos: A = rs^2 acos(a1) + re^2 acos(a2) - 1/2 sqrt((-d+rs+re)(d+rs-re)(d-rs+re)(d+rs+re)).
    legacy=True reproduz o 3o fator duplicado do legado (d-re+rs). Aproximacao de lente planar (discos pequenos)."""
    g = np.atleast_1d(np.asarray(g, float))
    re = np.broadcast_to(np.asarray(re, float), g.shape)
    out = np.ones_like(g)
    out[g <= re - rs] = 0.0
    pen = (g > re - rs) & (g < re + rs)
    if pen.any():
        s = g[pen]
        e = re[pen]
        a1 = np.clip((s * s + rs * rs - e * e) / (2.0 * s * rs), -1.0, 1.0)
        a2 = np.clip((s * s + e * e - rs * rs) / (2.0 * s * e), -1.0, 1.0)
        f3 = (s - e + rs) if legacy else (s - rs + e)
        rd = np.maximum(0.0, (-s + rs + e) * (s + rs - e) * f3 * (s + e + rs))
        ov = rs * rs * np.arccos(a1) + e * e * np.arccos(a2) - 0.5 * np.sqrt(rd)
        out[pen] = 1.0 - ov / (math.pi * rs * rs)
    return np.clip(out, 0.0, 1.0) if clip else out


def eclipse_cyl_beta_s(beta_deg, alt_m, inc_deg=None, periodo=None):
    """Sombra cilindrica, Terra esferica de raio a: t = (T/pi) acos( sqrt(1-(a/r)^2) / cos(beta) ). [CALCULADO]"""
    r = WGS84_A_M + alt_m
    x = math.sqrt(1.0 - (WGS84_A_M / r) ** 2) / math.cos(rad(beta_deg))
    return orbit_period_s(alt_m, inc_deg, periodo) / math.pi * math.acos(x) if x < 1.0 else 0.0


def eclipse_cone_beta_s(beta_deg, alt_m, rs, n=20000, legacy=False, inc_deg=None, periodo=None):
    """Eclipse equivalente por orbita, Terra esferica, cone com penumbra: integral de (1-f) dt; cos(gamma) = -cos(beta) cos(theta)."""
    r = WGS84_A_M + alt_m
    T = orbit_period_s(alt_m, inc_deg, periodo)
    re = math.asin(WGS84_A_M / r)
    th = (np.arange(n) + 0.5) * 2.0 * math.pi / n
    g = np.arccos(np.clip(-math.cos(rad(beta_deg)) * np.cos(th), -1.0, 1.0))
    return float((1.0 - sunlit_fraction(g, rs, re, legacy)).sum() * T / n)


def shadow_basis(s, a=WGS84_A_M, b=WGS84_B_M):
    """Silhueta do elipsoide projetada ao longo de s (raios paralelos): elipse de semi-eixos a (eixo e2 = s x e1) e
    B = sqrt(a^2 sz^2 + b^2 (1-sz^2)) (eixo e1 = z projetado), sz = s.z (funcao suporte do elipsoide). [CALCULADO]"""
    sz = float(s[2])
    e1 = np.array([0.0, 0.0, 1.0]) - sz * s
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(s, e1)
    return e1, e2, math.sqrt(a * a * sz * sz + b * b * (1.0 - sz * sz))


def eclipse_equivalent_s(raan_deg, inc_deg, sun_vec, alt_m, rs, a=WGS84_A_M, b=WGS84_B_M, n=20000,
                         mode="cone", legacy_lens=False, periodo=None, dr_sombra_m=0.0,
                         n_disco=(10, 40), limb_u=LIMB_U_DEFAULT, sun_dist_m=None):
    """Eclipse operacional por orbita [s]. Orbita circular de raio a_eq+h. Terra oblata via RAIO EFETIVO de sombra:
    para cada ponto, R_eff = 1/sqrt((c2/a)^2 + (c1/B)^2) (c1,c2 = componentes da direcao radial de p_perp na base da silhueta);
    r_e,eff = asin(R_eff/r) entra na formula de penumbra esferica. mode='cyl' (Sol pontual) e exato para o elipsoide;
    mode='cone' e [HIPOTESE DECLARADA] (penumbra do elipsoide aproximada pela da esfera de raio efetivo; erro medido em test_modelo_orbital.py).
    b=a recupera a esfera. dr_sombra_m: soma aos DOIS semi-eixos da sombra (atmosfera; default 0, ver SOMBRA_ATM_REFERENCIAS_M).
    periodo: 'kepler' | 'nodal' | None (PERIODO_PADRAO); usa inc_deg para o periodo nodal."""
    r = WGS84_A_M + alt_m
    T = orbit_period_s(alt_m, inc_deg, periodo)
    a_sh, b_sh = a + dr_sombra_m, b + dr_sombra_m
    P, Q, _ = orbit_frame(rad(raan_deg), rad(inc_deg))
    u = (np.arange(n) + 0.5) * 2.0 * math.pi / n
    p = r * (np.cos(u)[:, None] * P + np.sin(u)[:, None] * Q)
    s = np.asarray(sun_vec, float)
    s = s / np.linalg.norm(s)
    along = p @ s
    perp = p - along[:, None] * s
    rho = np.linalg.norm(perp, axis=1)
    uh = perp / np.maximum(rho, 1e-9)[:, None]
    e1, e2, B = shadow_basis(s, a_sh, b_sh)
    Reff = 1.0 / np.sqrt((uh @ e2 / a_sh) ** 2 + (uh @ e1 / B) ** 2)
    if mode == "cyl":
        frac = 1.0 - ((along < 0.0) & (rho < Reff)).astype(float)
    elif mode == "disk":
        # [L-4] penumbra por integracao do disco solar contra o elipsoide (a_sh, a_sh, b_sh); a lente esferica so classifica a faixa de penumbra.
        re = np.arcsin(np.minimum(1.0, Reff / r))
        g = np.arccos(np.clip(-along / r, -1.0, 1.0))
        frac = np.where(g >= re + 1.5 * rs, 1.0, 0.0)
        idx = np.nonzero((g > re - 1.5 * rs) & (g < re + 1.5 * rs))[0]
        for i0 in range(0, idx.size, 1500):
            ii = idx[i0:i0 + 1500]
            frac[ii] = sunlit_fraction_disk(p[ii], s, rs, a_sh, b_sh, n_disco, limb_u, sun_dist_m)
    else:
        re = np.arcsin(np.minimum(1.0, Reff / r))
        g = np.arccos(np.clip(-along / r, -1.0, 1.0))
        frac = sunlit_fraction(g, rs, re, legacy_lens)
    return float((1.0 - frac).sum() * T / n)


def eclipse_ray_s(raan_deg, inc_deg, sun_vec, alt_m, a=WGS84_A_M, b=WGS84_B_M, n=100000, periodo=None, dr_sombra_m=0.0):
    """Teste INDEPENDENTE (raio x elipsoide, Sol pontual): z' = z a/b transforma o elipsoide em esfera de raio a; eclipse se o raio
    p + t s (t>0) tem raizes reais com B<0 (interseccao a frente)."""
    r = WGS84_A_M + alt_m
    T = orbit_period_s(alt_m, inc_deg, periodo)
    a, b = a + dr_sombra_m, b + dr_sombra_m
    P, Q, _ = orbit_frame(rad(raan_deg), rad(inc_deg))
    u = (np.arange(n) + 0.5) * 2.0 * math.pi / n
    pos = r * (np.cos(u)[:, None] * P + np.sin(u)[:, None] * Q)
    k = a / b
    p = pos.copy()
    p[:, 2] *= k
    d = np.array(sun_vec, float)
    d[2] *= k
    A = float(d @ d)
    Bq = 2.0 * (p @ d)
    C = (p * p).sum(1) - a ** 2
    return float(((Bq < 0.0) & (Bq * Bq - 4.0 * A * C > 0.0)).sum() * T / n)


def scan_year(ltan_h, alt_m, year=2026, n=20000, convention="mean", oblate=True, mode="cone", step_days=1,
              periodo=None, dr_sombra_m=0.0):
    """Varredura anual (00:00 UTC): beta e eclipse por dia."""
    d0 = datetime(year, 1, 1, tzinfo=timezone.utc)
    b = WGS84_B_M if oblate else WGS84_A_M
    rows = []
    for k in range(0, 365, step_days):
        g = orbit_geometry(d0 + timedelta(days=k), ltan_h, alt_m, convention=convention, periodo=periodo)
        t = eclipse_equivalent_s(g["raan_deg"], g["inc_deg"], g["sun"], alt_m, g["rs_rad"], b=b, n=n, mode=mode,
                                 periodo=periodo, dr_sombra_m=dr_sombra_m)
        rows.append((k, g["beta_deg"], t))
    arr = np.array(rows)
    return {"day": arr[:, 0], "beta_deg": arr[:, 1], "ecl_s": arr[:, 2]}


# ---------------------------------------------------------------- fator de visao
def view_factor_closed(alt_m, phi_deg, legacy=False, r_fonte_m=None):
    """F(h, phi) da Terra (esfera lambertiana uniforme) para elemento plano com normal a angulo phi do nadir.
    Zona 1 (phi <= 90-theta_m): cos(phi)/H^2. Zona 2: forma fechada com o 2o arccos de argumento -sqrt(H^2-1) cos(phi)/sin(phi)
    (legacy=True usa o sinal +, que e o defeito do legado). Fonte da forma fechada: [PENDENTE]; verificada contra a quadratura.
    r_fonte_m (opt-in): raio da esfera emissora; None = Re. Anderson (2001) sec. 3.4.1 recomenda Re + 30 km (TOA_ALT_M). H = (Re + h)/r_fonte."""
    Rs = WGS84_A_M if r_fonte_m is None else r_fonte_m
    H = (WGS84_A_M + alt_m) / Rs
    thm = math.asin(1.0 / H)
    root = math.sqrt(H * H - 1.0)
    phi = rad(phi_deg)

    def cl(v, lo, hi):
        return max(lo, min(hi, v))

    if phi <= math.pi / 2 - thm:
        return cl(math.cos(phi) / H ** 2, 0.0, 1.0)
    if phi <= math.pi / 2 + thm:
        sp = math.sin(phi)
        a1 = cl(root / (H * sp), -1.0, 1.0)
        a2 = cl((1.0 if legacy else -1.0) * root * math.cos(phi) / sp, -1.0, 1.0)
        rd = max(0.0, 1.0 - H * H * math.cos(phi) ** 2)
        f = (0.5 - math.asin(a1) / math.pi + math.cos(phi) / (math.pi * H * H) * math.acos(a2)
             - root * math.sqrt(rd) / (math.pi * H * H))
        return cl(f, 0.0, 1.0)
    return 0.0


def view_factor_quad(alt_m, phi_deg, na=1200, nz=1200, r_fonte_m=None):
    """F = (1/pi) Int_calota max(0, cos psi) dOmega (definicao; quadratura por pontos medios). [CALCULADO]"""
    Rs = WGS84_A_M if r_fonte_m is None else r_fonte_m
    H = (WGS84_A_M + alt_m) / Rs
    thm = math.asin(1.0 / H)
    phi = rad(phi_deg)
    al = (np.arange(na) + 0.5) * thm / na
    ze = (np.arange(nz) + 0.5) * 2.0 * math.pi / nz
    A, Z = np.meshgrid(al, ze, indexing="ij")
    c = np.sin(A) * np.cos(Z) * math.sin(phi) + np.cos(A) * math.cos(phi)
    return float((np.maximum(c, 0.0) * np.sin(A)).sum() * (thm / na) * (2.0 * math.pi / nz) / math.pi)


# ---------------------------------------------------------------- radiador
def albedo_sza_correction(sza_deg):
    """Correcao c(SZA) somada ao albedo, Anderson et al. (2001) p.6 [FONTE, transcrita; CONFERIR coeficientes no PDF]:
    c = 4.9115e-9 z^4 + 6.0372e-8 z^3 - 2.1793e-5 z^2 + 1.3798e-3 z, z = SZA [deg]. Valida ate 65 deg; acima, mantem c(65) [HIPOTESE DECLARADA]."""
    z = np.clip(np.asarray(sza_deg, float), 0.0, SZA_MAX_VALIDO_DEG)
    c = 4.9115e-9 * z ** 4 + 6.0372e-8 * z ** 3 - 2.1793e-5 * z ** 2 + 1.3798e-3 * z
    return float(c) if np.ndim(c) == 0 else c


def albedo_cap_integral(r_hat, s_hat, n_hat, alt_m, alb0, usa_c=False, r_fonte_m=None, ng=160, nz=160):
    """[L-2] Integral lambertiana sobre a calota visivel da Terra (albedo uniforme alb0, + c(SZA) por ponto se usa_c) para uma face de normal n_hat:
    I_alb = (1/pi) Int albedo(SZA) cos(SZA) cos(psi_p) cos(psi_s) / d^2 dA.   Retorna I_alb, I_1 (albedo = 1), albedo_eff = I_alb / I_1 e F_geom.
    q_alb = alpha G I_alb. NAO inclui distribuicao geografica de albedo (dado CERES ausente). Base ortonormal da calota independente de n_hat."""
    Rs = WGS84_A_M if r_fonte_m is None else r_fonte_m
    r = WGS84_A_M + alt_m
    r_hat, s_hat, n_hat = (np.asarray(v, float) for v in (r_hat, s_hat, n_hat))
    ref = np.array([0.0, 0.0, 1.0]) if abs(r_hat[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(r_hat, ref)
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(r_hat, e1)
    gmax = math.acos(Rs / r)
    gam = (np.arange(ng) + 0.5) * gmax / ng
    zet = (np.arange(nz) + 0.5) * 2.0 * math.pi / nz
    Gm, Zm = np.meshgrid(gam, zet, indexing="ij")
    ph = np.cos(Gm)[..., None] * r_hat + np.sin(Gm)[..., None] * (np.cos(Zm)[..., None] * e1 + np.sin(Zm)[..., None] * e2)
    d = Rs * ph - r * r_hat
    dist = np.linalg.norm(d, axis=-1)
    u = d / dist[..., None]
    cps = np.maximum(0.0, -(u * ph).sum(-1))
    cpp = np.maximum(0.0, (u * n_hat).sum(-1))
    cs = (ph * s_hat).sum(-1)
    csza = np.maximum(0.0, cs)
    sza = np.degrees(np.arccos(np.clip(cs, -1.0, 1.0)))
    alb = alb0 + (albedo_sza_correction(np.minimum(sza, 90.0)) if usa_c else 0.0)
    alb = np.where(csza > 0.0, alb, 0.0)
    dA = Rs ** 2 * np.sin(Gm) * (gmax / ng) * (2.0 * math.pi / nz)
    w = cpp * cps / dist ** 2 * dA / math.pi
    I1 = float((csza * w).sum())
    Ia = float((alb * csza * w).sum())
    return {"I_alb": Ia, "I_1": I1, "albedo_eff": (Ia / I1) if I1 > 0.0 else alb0, "F_geom": float(w.sum())}


def radiator_env(theta, beta_deg, alt_m, law="s_cross_r", legacy_vf=False, albedo=None, q_ir=None, eps=None, alpha=None,
                 G=S_NOMINAL, caso_ambiente=None, corr_sza=None, r_fonte_m=None, albedo_model="subsat"):
    """Fluxos absorvidos por UMA face de normal n [W/m2]. Referencial do legado: r = (cos th, sin th, 0), s = (cos b, 0, sin b), h = z.
    eps e alpha sao OBRIGATORIOS (vem de COATINGS/contrato; os defaults legados 0.88/0.14 foram removidos, O-03).
    caso_ambiente: chave de AMBIENTES (None = AMBIENTE_PROJETO); albedo/q_ir/corr_sza explicitos sobrepoem o caso. r_fonte_m: ver view_factor_closed.
    law='s_cross_r' (opcao 1, PADRAO aprovado): n = s x r / |s x r|  => phi = 90 deg, sem Sol direto.
    law='inertial_fixed' (opcao 2): n = componente de h perpendicular a s, fixa no inercial.  law='legacy': n = -s.
    Albedo avaliado no ponto subsatelite: q_alb = alpha G (a + c(SZA)) F max(0, r.s)  [HIPOTESE DECLARADA, herdada do legado: 1a aproximacao;
    comparada a integral de calota lambertiana em test_modelo_orbital.py]. Dupla face: a face oposta tem normal -n (campo F_back)."""
    if eps is None or alpha is None:
        raise TypeError("radiator_env exige eps e alpha (use COATINGS de modelo_termico / contrato; defaults legados removidos)")
    nome = AMBIENTE_PROJETO if caso_ambiente is None else caso_ambiente
    amb = AMBIENTES[nome]
    alb0 = amb["albedo"] if albedo is None else albedo
    olr = amb["olr"] if q_ir is None else q_ir
    usa_c = amb["corr_sza"] if corr_sza is None else corr_sza
    b = rad(beta_deg)
    r = np.array([math.cos(theta), math.sin(theta), 0.0])
    s = np.array([math.cos(b), 0.0, math.sin(b)])
    h = np.array([0.0, 0.0, 1.0])
    if law == "s_cross_r":
        n = np.cross(s, r)
        nn = float(np.linalg.norm(n))
        n = h if nn < 1e-9 else n / nn
    elif law == "inertial_fixed":
        n = h - float(h @ s) * s
        n = n / np.linalg.norm(n)
    else:
        n = -s
    phi = deg(math.acos(max(-1.0, min(1.0, float(-n @ r)))))
    F = view_factor_closed(alt_m, phi, legacy=legacy_vf, r_fonte_m=r_fonte_m)
    Fb = view_factor_closed(alt_m, 180.0 - phi, legacy=legacy_vf, r_fonte_m=r_fonte_m)
    mu = max(0.0, float(r @ s))
    sza = deg(math.acos(min(1.0, mu))) if mu > 0.0 else 90.0
    alb = alb0 + (albedo_sza_correction(sza) if (usa_c and mu > 0.0) else 0.0)
    q_alb = alpha * G * alb * F * mu
    if albedo_model == "cap":
        capr = albedo_cap_integral(r, s, n, alt_m, alb0, usa_c, r_fonte_m)
        q_alb, alb = alpha * G * capr["I_alb"], capr["albedo_eff"]
    elif albedo_model != "subsat":
        raise ValueError("albedo_model deve ser 'subsat' ou 'cap' (recebido %r)" % (albedo_model,))
    return {"phi_deg": phi, "F": F, "F_back": Fb, "q_ir": eps * olr * F, "q_alb": q_alb,
            "q_sol": alpha * G * max(0.0, float(n @ s)), "n": n, "albedo_eff": alb, "olr": olr, "caso_ambiente": nome}


# ---------------------------------------------------------------- propagador J2 (apenas verificacao)
def _acc_j2(t, y):
    r = y[:3]
    rn = float(np.linalg.norm(r))
    k = 1.5 * WGS84_J2 * (WGS84_A_M / rn) ** 2
    z2 = (r[2] / rn) ** 2
    f = -WGS84_GM / rn ** 3
    return np.concatenate([y[3:], [f * r[0] * (1 - k * (5 * z2 - 1)), f * r[1] * (1 - k * (5 * z2 - 1)),
                                    f * r[2] * (1 - k * (5 * z2 - 3))]])


def propagate_j2(raan_deg, inc_deg, alt_m, t_end_s, step_s):
    """Integra a aceleracao J2 (forma classica, [NAO VERIFICADO em fonte]) com DOP853 (scipy). Elementos iniciais OSCULADORES."""
    from scipy.integrate import solve_ivp
    r0 = WGS84_A_M + alt_m
    P, Q, _ = orbit_frame(rad(raan_deg), rad(inc_deg))
    y0 = np.concatenate([r0 * P, math.sqrt(WGS84_GM / r0) * Q])
    ts = np.arange(0.0, t_end_s + step_s, step_s)
    sol = solve_ivp(_acc_j2, (0.0, ts[-1]), y0, method="DOP853", t_eval=ts, rtol=1e-10, atol=1e-4)
    return ts, sol.y[:3].T, sol.y[3:].T


def j2_drift_deg_day(ts, R, V):
    hv = np.cross(R, V)
    om = np.unwrap(np.arctan2(hv[:, 0], -hv[:, 1]))
    return deg(np.polyfit(ts, om, 1)[0]) * 86400.0


# ---------------------------------------------------------------- [L-4] penumbra por integracao do disco solar
def _disk_nodes(n_disco, limb_u):
    nr, naz = n_disco
    rho = np.sqrt((np.arange(nr) + 0.5) / nr)                    # nos de mesma area no disco
    phi = (np.arange(naz) + 0.5) * 2.0 * math.pi / naz
    R, PH = np.meshgrid(rho, phi, indexing="ij")
    mu = np.sqrt(np.maximum(0.0, 1.0 - R * R))
    return R.ravel(), PH.ravel(), (1.0 - limb_u * (1.0 - mu)).ravel()


def sunlit_fraction_disk(p, s, rs, a=WGS84_A_M, b=WGS84_B_M, n_disco=(10, 40), limb_u=LIMB_U_DEFAULT, sun_dist_m=None):
    """Fracao ponderada do disco solar visivel de cada posicao p (N,3) [m], com o elipsoide (a, a, b) como oclusor. Raios do satelite a cada no do
    disco; elipsoide -> esfera por z' = z a/b; oclusao se B < 0 e B^2 - 4AC > 0. s = direcao do Sol a partir do geocentro; sun_dist_m (opcional)
    usa a direcao ao centro do Sol a partir do satelite (paralaxe ~ r/AU = 1% de rs); None = raios paralelos (hipotese do legado).
    limb_u: I(mu) = 1 - u (1 - mu); 0 = disco uniforme."""
    p = np.atleast_2d(np.asarray(p, float))
    s = np.asarray(s, float)
    s = s / np.linalg.norm(s)
    R, PH, w = _disk_nodes(n_disco, limb_u)
    if sun_dist_m is None:
        d0 = np.broadcast_to(s, p.shape).copy()
    else:
        v = s * sun_dist_m - p
        d0 = v / np.linalg.norm(v, axis=1)[:, None]
    ref = np.where(np.abs(d0[:, 2:3]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    e1 = np.cross(d0, ref)
    e1 = e1 / np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(d0, e1)
    th = np.arcsin(np.clip(R * math.sin(rs), 0.0, 1.0))
    d = (d0[:, None, :] * np.cos(th)[None, :, None]
         + np.sin(th)[None, :, None] * (np.cos(PH)[None, :, None] * e1[:, None, :] + np.sin(PH)[None, :, None] * e2[:, None, :]))
    k = a / b
    pz = p.copy()
    pz[:, 2] *= k
    dz = d.copy()
    dz[..., 2] *= k
    A = (dz * dz).sum(-1)
    Bq = 2.0 * (pz[:, None, :] * dz).sum(-1)
    C = (pz * pz).sum(1)[:, None] - a * a
    occl = (Bq < 0.0) & (Bq * Bq - 4.0 * A * C > 0.0)
    return ((~occl) * w[None, :]).sum(1) / w.sum()


# ---------------------------------------------------------------- [L-1] gravidade zonal generica (verificacao)
def acc_zonal(r_vec, jn):
    """a = grad U, U = GM/r [1 - sum_n J_n (Re/r)^n P_n(sin phi)], jn = {n: J_n}. Para jn = {2: J2} coincide com a forma classica de J2 (testado).
    Os J_n SAO FORNECIDOS pelo chamador (J3..J6 [DADO AUSENTE], ver ZONAIS_J_ONDE_ACHAR)."""
    x = np.asarray(r_vec, float)
    r = float(np.linalg.norm(x))
    sn = x[2] / r
    Ur, Us = -WGS84_GM / r ** 2, 0.0
    for n, Jn in jn.items():
        c = np.zeros(n + 1)
        c[n] = 1.0
        Pn = np.polynomial.legendre.legval(sn, c)
        dPn = np.polynomial.legendre.legval(sn, np.polynomial.legendre.legder(c))
        Ur += WGS84_GM * Jn * (n + 1) * WGS84_A_M ** n / r ** (n + 2) * Pn
        Us += -WGS84_GM * Jn * WGS84_A_M ** n / r ** (n + 1) * dPn
    zh = np.array([0.0, 0.0, 1.0])
    return Ur * x / r + Us * (zh - sn * x / r) / r


def potential_zonal(r_vec, jn):
    x = np.asarray(r_vec, float)
    r = np.linalg.norm(x, axis=-1)
    sn = x[..., 2] / r
    acc = np.ones_like(r)
    for n, Jn in jn.items():
        c = np.zeros(n + 1)
        c[n] = 1.0
        acc = acc - Jn * (WGS84_A_M / r) ** n * np.polynomial.legendre.legval(sn, c)
    return WGS84_GM / r * acc


def propagate_zonal(raan_deg, inc_deg, alt_m, t_end_s, step_s, jn):
    """Integra a aceleracao zonal generica com DOP853 (scipy). Elementos iniciais osculadores; orbita inicialmente circular."""
    from scipy.integrate import solve_ivp
    r0 = WGS84_A_M + alt_m
    P, Q, _ = orbit_frame(rad(raan_deg), rad(inc_deg))
    y0 = np.concatenate([r0 * P, math.sqrt(WGS84_GM / r0) * Q])
    ts = np.arange(0.0, t_end_s + step_s, step_s)
    sol = solve_ivp(lambda t, y: np.concatenate([y[3:], acc_zonal(y[:3], jn)]), (0.0, ts[-1]), y0, method="DOP853",
                    t_eval=ts, rtol=1e-11, atol=1e-5)
    return ts, sol.y[:3].T, sol.y[3:].T


# ---------------------------------------------------------------- [L-5] sensibilidade a deslocamento de tempo
def sensibilidade_tempo(dt, ltan_h, alt_m, shifts_s=(0.0, 70.0), n=20000, periodo=None):
    """Efeito de deslocar o instante de avaliacao do Sol (ordem de grandeza de UT1/TT/segundos intercalares) em beta e no eclipse.
    Nao ha tabelas EOP; os deslocamentos sao parametros de sensibilidade, nao correcoes."""
    out = []
    for sh in shifts_s:
        g = orbit_geometry(dt, ltan_h, alt_m, shift_s=sh, periodo=periodo)
        t = eclipse_equivalent_s(g["raan_deg"], g["inc_deg"], g["sun"], alt_m, g["rs_rad"], n=n, periodo=periodo)
        out.append({"shift_s": sh, "beta_deg": g["beta_deg"], "ecl_s": t})
    return out


# ---------------------------------------------------------------- resumo de projeto
def design_summary(dt, ltan_h, alt_m, n=40000, eps=None, alpha=None, periodo=None, dr_sombra_m=0.0,
                   caso_ambiente=None, r_fonte_m=None, dr_sens_m=None):
    """Resumo de projeto. Bloco do radiador so e calculado se eps e alpha forem informados. dr_sens_m: lista de dr (m) para sensibilidade do eclipse."""
    g = orbit_geometry(dt, ltan_h, alt_m, periodo=periodo)
    args = (g["raan_deg"], g["inc_deg"], g["sun"], alt_m, g["rs_rad"])
    kw = dict(n=n, periodo=periodo)
    out = {"data_utc": dt.isoformat(), "ltan_h": ltan_h, "alt_km": alt_m / 1e3, "beta_deg": g["beta_deg"], "inc_deg": g["inc_deg"],
           "raan_deg": g["raan_deg"], "T_s": g["T_s"], "T_kepler_s": g["T_kepler_s"], "dr_sombra_m": dr_sombra_m,
           "ecl_elipsoide_cone_s": eclipse_equivalent_s(*args, b=WGS84_B_M, dr_sombra_m=dr_sombra_m, **kw),
           "ecl_esfera_cone_s": eclipse_equivalent_s(*args, b=WGS84_A_M, dr_sombra_m=dr_sombra_m, **kw),
           "ecl_esfera_cilindro_s": eclipse_cyl_beta_s(g["beta_deg"], alt_m, g["inc_deg"], periodo)}
    if dr_sens_m:
        out["ecl_vs_dr_sombra_s"] = {str(d): eclipse_equivalent_s(*args, b=WGS84_B_M, dr_sombra_m=d, **kw) for d in dr_sens_m}
    if eps is not None and alpha is not None:
        e = radiator_env(0.0, g["beta_deg"], alt_m, eps=eps, alpha=alpha, caso_ambiente=caso_ambiente, r_fonte_m=r_fonte_m)
        out["radiador_opcao1"] = {"caso": e["caso_ambiente"], "phi_deg": e["phi_deg"], "F": e["F"], "q_ir_Wm2": e["q_ir"],
                                  "q_sol_Wm2": e["q_sol"]}
    return out


if __name__ == "__main__":
    _out = design_summary(datetime(2026, 6, 1, tzinfo=timezone.utc), 10.5, 700e3, n=20000, eps=0.90, alpha=0.36)
    print(json.dumps(_out, indent=1, default=float))
