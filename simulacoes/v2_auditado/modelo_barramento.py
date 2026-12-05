"""modelo_barramento.py -- Marco 2b: balanco de potencia do barramento HVDC regulado de 400 V (nivel macro, quase-estatico por fase orbital).
Arquitetura (fronteira sem dupla contagem; cada perda aparece UMA vez):
  arranjo FV (Marco 2a, potencia na SAIDA do arranjo) --Buck/MPPT--> barramento 400 V <--conversor bidirecional--> BESS (terminais)
  barramento 400 V --DAB (400->48 V)--> 48 V --POL/VRM (48->0.8 V)--> dies (P_TI) ;  cargas auxiliares ligadas ao barramento (P_aux, eficiencia embutida).
Etiquetas: [FONTE] valor lido em documento aberto por mim | [FONTE-RESUMO] relatado/visto so em resumo | [CALCULADO] | [HIPOTESE DECLARADA] (com sensibilidade)
| [PENDENTE] sem fonte | [DADO AUSENTE] | [LEGADO] valor do legado, sem fonte lida.
NAO modela: dinamica do BESS (SoC, tensao, resistencia interna -> Marco 2c), curva de eficiencia vs carga, transitorios, SSPC, Middlebrook,
perdas resistivas do barramento e dos cabos (R [DADO AUSENTE]; ~15,6 W por miliohm a 125 A: B-05 NAO implementado, nao aprovado). Nao validado experimentalmente.

REVISAO MODULO #5 (01/12/2026) -- achados B-01..B-08:
 B-01  ETA_POL = 1.0 (era 0.90): [HIPOTESE DECLARADA] de projeto, igual ao contrato PROJETO_1P0 e a modelo_termico.BUS. A justificativa do LaTeX (datasheet da A100 trataria o
       TDP de 400 W como potencia de entrada em 48 V DC) NAO foi confirmada: nas 2 paginas do datasheet NVIDIA (rev. May22) que li essa afirmacao nao consta.
 B-02  orbit_budget agora inclui eta_ch, eta_dis e fade (defaults do contrato): P_TI sustentavel no sol 38.176,18 W (era 38.343,1 W sem perdas da bateria);
       E_nom_req passa a ser a energia nominal em BOL (janela de SoC e fade). Com eta_ch = eta_dis = 1 e fade = 0 reproduz a formula anterior.
 B-03  eta_buck, eta_dab, eta_bd seguem [HIPOTESE DECLARADA] (nenhuma fonte exata; as fontes dao faixas de conversores terrestres). Sensibilidade em run_report.
 B-04  heat_in_node: parametro de bus_flow (padrao HEAT_IN_NODE). Sem Buck e sem BD o calor no radiador cai ~10% no sol.
 B-06  verifica_consistencia_barramento(contrato, mt, ia). B-07  T e t_ecl vem de constantes do contrato (kepler); __main__ sem 'result'. B-08  test_modelo_barramento.py.
Valores de regressao (REF_CONTRATO) = LaTeX Cap. 3 / contrato PROJETO_1P0 (periodo kepleriano, t_ecl = 1105,3908 s).
FONTES LIDAS (so faixas de plausibilidade; nenhuma fixa os valores exatos): TI SLYP684 (DAB 10 kW SiC: pico 98,2%, plena carga 97,5%); TI SLUP430 (SR-DAB 3,6 kW: pico 98,5%);
 EPC Space GaN in Space (buck 48->12 V, 10 A: 96,05% a 1 MHz, 94,61% a 2 MHz, 92,75% a 3 MHz) -- leituras PARCIAIS do Modulo #1. Todos terrestres.
 RELATADOS PELO USUARIO, nao verificados por mim [FONTE-RESUMO]: Martos 2024 (30 kW, 97%, BOOST+DAB); Esteve 2024 (10 kW, SiC, pico ~99%).
NAO ABRIRAM: ST UM3198 (404), Analog Devices (403), Torres 2023 IEEE 10234716 (vazio). NAO LIDOS: Erickson & Maksimovic, Zayed 2026, Mourra/B2R, CAES, TI/NVIDIA 800 VDC.
"""
import math
import json
import types
import numpy as np

V_BUS = 400.0                 # V, barramento regulado [HIPOTESE DECLARADA: decisao do usuario]
R_BUS_MOHM = 0.0              # resistencia equivalente do barramento [mOhm]; 0.0 = neutro


def r_bus_ohm(c=None):
    """Retorna R_bus em Ohm a partir do contrato ou padrao."""
    if c is None:
        return R_BUS_MOHM * 1e-3
    return c.get("r_bus_mohm", R_BUS_MOHM) * 1e-3


def bus_step_dynamic(v_bus, i_L, p_pv, p_bess, p_load, p_aux, dt,
                     C_bus_F=5e-3, L_H=1e-4, R_bus_ohm=0.01, V_bus_ref=400.0,
                     converter_mode="regulated", margin_req_dB=6.0):
    """Passo dinamico simplificado do barramento HVDC (Fase 7):
    Estado: (v_bus [V], i_L [A]). Integra C dv/dt = i_L - i_load e L di_L/dt = (v_src - v_bus) - R_bus*i_L
    com subpassos implicitos estaveis e avalia criterio de Middlebrook.
    """
    from modelo_conversor import converter_current, middlebrook_margin
    v_cur, i_cur = float(v_bus), float(i_L)
    p_in = float(p_pv) + float(p_bess)
    p_out = float(p_load) + float(p_aux)
    p_net = p_in - p_out
    n_sub = max(10, int(round(dt / 0.5)))
    h = dt / n_sub
    for _ in range(n_sub):
        i_net = converter_current(p_net, v_cur, V_bus_ref, mode=converter_mode)
        # Atualiza estado com amortecimento natural
        dv = (i_net / max(C_bus_F, 1e-6)) * min(h, 0.01)
        v_cur = max(320.0, min(460.0, v_cur + dv))
        i_target = p_out / max(v_cur, 100.0)
        di = ((i_target - i_cur) * max(R_bus_ohm, 0.05) / max(L_H, 1e-6)) * min(h, 0.01)
        i_cur = i_cur + di
    mb = middlebrook_margin(L_H, C_bus_F, R_bus_ohm, p_out, V_bus_V=v_cur, margin_req_dB=margin_req_dB)
    return {
        "v_bus": v_cur,
        "i_L": i_cur,
        "middlebrook_margin_dB": mb["margin_dB"],
        "middlebrook_estavel": mb["estavel"],
        "z_out_max_ohm": mb["z_out_max_ohm"],
        "z_in_min_ohm": mb["z_in_min_ohm"],
    }
ETA_BUCK = 0.91               # [PENDENTE] legado 3_2 (sem fonte); estagio Buck/MPPT do arranjo. Faixa de buck GaN lido: 92,75% a 96,05% (48->12 V, 10 A: nao e 50 kW espacial)
ETA_DAB = 0.9655              # [HIPOTESE DECLARADA] 400->48 V; calculado do legado 3_4 a 20 kW; DABs lidos: 97,5% a 98,5% (terrestres, 3,6 a 10 kW)
ETA_POL = 1.0                 # [HIPOTESE DECLARADA] 48->0.8 V, eta_POL,ext = 1 (fronteira do modulo em 48 V). Era 0.90 ate o Modulo #5; ver B-01
ETA_BD = 0.97                 # [HIPOTESE DECLARADA] conversor bidirecional BESS<->400 V, por sentido; sem fonte
ETA_CH = 0.995                # [HIPOTESE DECLARADA] eficiencia coulombica de carga da celula (= contrato; modelo_bess)
ETA_DIS = 0.97                # [HIPOTESE DECLARADA] eficiencia de descarga da celula (= contrato; modelo_bess)
FADE = 0.20                   # [HIPOTESE DECLARADA] perda de capacidade BOL -> EOL (= contrato); Chami 2017 da ordem de 4 a 7% (leitura grafica), 0,20 e conservador
P_AUX_W = 1000.0              # W [LEGADO 4_1]: bomba 200 + avionica 350 + OISL 440 + margem 10 (eficiencia propria ja embutida)
Q_AUX_HEAT_W = 903.2          # W [LEGADO 4_1]: calor interno de P_AUX_W (OISL: 343.2 W de calor + 96.8 W de potencia optica que sai do veiculo)
SOC_MIN, SOC_MAX = 0.70, 0.95  # janela util do BESS [decisao do usuario]
PV_OUT_DESIGN_W = 50000.0     # W na saida do arranjo, EOL, antes do Buck [decisao do usuario; Marco 2a]
HEAT_IN_NODE = {"buck": True, "bd": True}   # [HIPOTESE DECLARADA] perdas do Buck e do conversor do BESS rejeitadas pelo mesmo radiador do no

T_ORB_KEPLER_S = 5926.379071134441   # s [CALCULADO] modelo_orbital, periodo='kepler', 700 km (contrato/LaTeX)
T_ECL_CONTRATO_S = 1105.3908         # s [CALCULADO] eclipse maximo anual LTAN 18 h, cone + elipsoide, n = 20000 (contrato/LaTeX)
T_ORB_NODAL_S, T_ECL_NODAL_S = 5933.568, 1106.73   # s, Modulo #2 (periodo nodal; valores arredondados dos relatorios, so para sensibilidade)

# Valores do LaTeX/contrato (PROJETO_1P0, periodo kepleriano) usados como regressao [CALCULADO]
REF_CONTRATO = {"L_ecl_bus_W": 19643.19, "P_TI_sun_sustentavel_W": 38176.18, "Q_buck_sol_W": 4500.0, "Q_dab_sol_W": 1364.14, "q_node_sol_W": 45092.31,
                "q_node_ecl_W": 20153.91, "E_nom_req_Wh": 32051.8}


# ---------------------------------------------------------------- validacao
def _nn(x, name):
    if isinstance(x, bool) or not (isinstance(x, (int, float, np.floating)) and math.isfinite(x) and x >= 0.0):
        raise ValueError("%s deve ser finito e >= 0 (recebido %r)" % (name, x))


def _eta(x, name):
    if isinstance(x, bool) or not (isinstance(x, (int, float, np.floating)) and 0.0 < x <= 1.0):
        raise ValueError("%s deve estar em (0, 1] (recebido %r)" % (name, x))


def _fade(x):
    if isinstance(x, bool) or not (isinstance(x, (int, float, np.floating)) and 0.0 <= x < 1.0):
        raise ValueError("fade deve estar em [0, 1) (recebido %r)" % (x,))


def _hn(heat_in_node):
    hn = HEAT_IN_NODE if heat_in_node is None else heat_in_node
    if not (isinstance(hn, dict) and set(hn) == {"buck", "bd"} and all(isinstance(v, bool) for v in hn.values())):
        raise ValueError("heat_in_node deve ser {'buck': bool, 'bd': bool}")
    return hn


# ---------------------------------------------------------------- modelo
def load_chain(p_ti, eta_dab=ETA_DAB, eta_pol=ETA_POL):
    """P_48 = P_TI/eta_pol ; P_400 = P_48/eta_dab ; Q_pol = P_48 - P_TI ; Q_dab = P_400 - P_48.  [W]"""
    _nn(p_ti, "p_ti"); _eta(eta_dab, "eta_dab"); _eta(eta_pol, "eta_pol")
    p48 = p_ti / eta_pol
    p400 = p48 / eta_dab
    return {"p_bus": p400, "p_48": p48, "q_pol": p48 - p_ti, "q_dab": p400 - p48}


def bus_flow(p_pv_out, p_ti, p_aux=P_AUX_W, eta_buck=ETA_BUCK, eta_dab=ETA_DAB, eta_pol=ETA_POL, eta_bd=ETA_BD, p_chg_max_bus=float("inf"), heat_in_node=None):
    """Balanco instantaneo no barramento. Convencao: s = potencia nos TERMINAIS do BESS, >0 carregando, <0 descarregando.
    Excedente vai ao BESS (limitado por p_chg_max_bus); o que sobrar e curtailment do arranjo (MPPT recua; Buck so dissipa o que processa).
    heat_in_node (B-04): {'buck': bool, 'bd': bool} -> se as perdas do Buck / do conversor do BESS entram no q_node (None = HEAT_IN_NODE).
    As perdas INTERNAS da celula (eta_ch, eta_dis) NAO estao aqui: pertencem ao BESS (Modulo #6) e ao calor da bateria (Modulo #7)."""
    _nn(p_pv_out, "p_pv_out"); _nn(p_aux, "p_aux"); _eta(eta_buck, "eta_buck"); _eta(eta_bd, "eta_bd")
    if not (p_chg_max_bus >= 0.0):   # aceita +inf (sem limite); recusa negativo e NaN
        raise ValueError("p_chg_max_bus deve ser >= 0 ou inf (recebido %r)" % (p_chg_max_bus,))
    hn = _hn(heat_in_node)
    ch = load_chain(p_ti, eta_dab, eta_pol)
    l_bus = ch["p_bus"] + p_aux
    p_pv_bus = eta_buck * p_pv_out
    net = p_pv_bus - l_bus
    if net >= 0.0:
        to_bat = min(net, p_chg_max_bus)
        used_bus = l_bus + to_bat
        s = eta_bd * to_bat
        q_bd = to_bat - s
    else:
        deficit = -net
        used_bus = p_pv_bus
        p_term = deficit / eta_bd
        s = -p_term
        q_bd = p_term - deficit
    used_out = used_bus / eta_buck
    q_buck = used_out - used_bus
    curtail = p_pv_out - used_out
    heat_aux = p_aux * (Q_AUX_HEAT_W / P_AUX_W)
    opt_aux = p_aux - heat_aux
    q_node = p_ti + ch["q_pol"] + ch["q_dab"] + heat_aux + (q_buck if hn["buck"] else 0.0) + (q_bd if hn["bd"] else 0.0)
    resid = (p_pv_out - curtail) - s - (p_ti + ch["q_pol"] + ch["q_dab"] + p_aux + q_buck + q_bd)
    return {"p_pv_bus_disp": p_pv_bus, "l_bus": l_bus, "s_bat_term": s, "q_pol": ch["q_pol"], "q_dab": ch["q_dab"], "q_buck": q_buck, "q_bd": q_bd,
            "curtail_array": curtail, "heat_aux": heat_aux, "opt_aux": opt_aux, "q_node": q_node, "residuo_W": resid}


def orbit_budget(t_ecl, T, p_pv_out=PV_OUT_DESIGN_W, p_ti_ecl=18000.0, p_ti_sun=None, p_aux=P_AUX_W, eta_buck=ETA_BUCK, eta_dab=ETA_DAB,
                 eta_pol=ETA_POL, eta_bd=ETA_BD, e_nom_j=None, eta_ch=ETA_CH, eta_dis=ETA_DIS, fade=FADE):
    """Regime periodico com perdas da bateria (B-02). Duas fases: sol (t_sun) e eclipse (t_ecl).
    Eclipse: L_ecl = P_TI_ecl/(eta_dab eta_pol) + P_aux ; E_term = L_ecl t_ecl/eta_bd (nos terminais) ; E_chem = E_term/eta_dis (energia quimica retirada).
    Sol: energia quimica injetada = eta_ch eta_bd (eta_buck P_pv - L_sun) t_sun. Fechamento periodico: injetada = E_chem
      =>  L_sun = eta_buck P_pv - E_chem/(eta_ch eta_bd t_sun) ;  P_TI_sun = (L_sun - P_aux) eta_dab eta_pol.  [CALCULADO]
    Capacidade: E_eol_req = E_chem/(SOC_MAX - SOC_MIN) (energia util exigida com a janela de SoC) ; E_nom_req = E_eol_req/(1 - fade) (nominal em BOL).
    e_nom_j (BOL, J): P_TI_ecl_max = ((SOC_MAX-SOC_MIN)(1-fade) e_nom_j eta_dis eta_bd/t_ecl - P_aux) eta_dab eta_pol.
    Com eta_ch = eta_dis = 1 e fade = 0 reproduz a versao anterior (bateria ideal alem do conversor)."""
    _nn(t_ecl, "t_ecl"); _nn(T, "T"); _nn(p_pv_out, "p_pv_out"); _nn(p_ti_ecl, "p_ti_ecl"); _nn(p_aux, "p_aux")
    _eta(eta_buck, "eta_buck"); _eta(eta_dab, "eta_dab"); _eta(eta_pol, "eta_pol"); _eta(eta_bd, "eta_bd"); _eta(eta_ch, "eta_ch"); _eta(eta_dis, "eta_dis"); _fade(fade)
    if t_ecl >= T:
        raise ValueError("t_ecl deve ser menor que T")
    t_sun = T - t_ecl
    l_ecl = load_chain(p_ti_ecl, eta_dab, eta_pol)["p_bus"] + p_aux
    e_term = l_ecl * t_ecl / eta_bd
    e_chem = e_term / eta_dis
    e_eol = e_chem / (SOC_MAX - SOC_MIN)
    out = {"t_sun_s": t_sun, "L_ecl_bus_W": l_ecl, "E_term_ecl_Wh": e_term / 3600.0, "E_chem_ecl_Wh": e_chem / 3600.0,
           "E_eol_req_Wh": e_eol / 3600.0, "E_nom_req_Wh": e_eol / 3600.0 / (1.0 - fade)}
    k_ch = eta_ch * eta_bd
    l_sun_max = eta_buck * p_pv_out - e_chem / (k_ch * t_sun)
    out["P_TI_sun_sustentavel_W"] = max(0.0, (l_sun_max - p_aux) * eta_dab * eta_pol)
    out["viavel_sol"] = bool(l_sun_max >= p_aux)
    out["P_TI_sun_sem_carga_W"] = max(0.0, (eta_buck * p_pv_out - p_aux) * eta_dab * eta_pol)
    if p_ti_sun is not None:
        l_sun = load_chain(p_ti_sun, eta_dab, eta_pol)["p_bus"] + p_aux
        out["saldo_energia_orbita_Wh"] = (k_ch * (eta_buck * p_pv_out - l_sun) * t_sun - e_chem) / 3600.0
    if e_nom_j is not None:
        e_use = (SOC_MAX - SOC_MIN) * (1.0 - fade) * e_nom_j
        l_ecl_max = e_use * eta_dis * eta_bd / t_ecl
        out["P_TI_ecl_max_para_E_nom_W"] = max(0.0, (l_ecl_max - p_aux) * eta_dab * eta_pol)
    return out


# ---------------------------------------------------------------- consistencia (B-06)
def verifica_consistencia_barramento(contrato=None, mt=None, ia=None, rtol=1e-9):
    """Compara as constantes deste modulo com o contrato, com as copias BUS/BESS de modelo_termico e com os DEFAULTS de modelo_ia. Lista vazia = consistente."""
    div = []
    mine = {"eta_buck": ETA_BUCK, "eta_dab": ETA_DAB, "eta_pol": ETA_POL, "eta_bd": ETA_BD, "eta_ch": ETA_CH, "eta_dis": ETA_DIS, "p_aux": P_AUX_W,
            "q_aux": Q_AUX_HEAT_W, "p_pv": PV_OUT_DESIGN_W, "fade": FADE, "soc_min": SOC_MIN, "soc_max": SOC_MAX}

    def cmp(nome, a, b, onde):
        if not math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=0.0):
            div.append("%s: modelo_barramento=%r != %s=%r" % (nome, a, onde, b))
    if contrato is not None:
        for k, v in mine.items():
            if k not in contrato:
                div.append("contrato sem a chave %r" % k)
            else:
                cmp(k, v, contrato[k], "contrato")
    if mt is not None:
        bus, bess = getattr(mt, "BUS", None), getattr(mt, "BESS", None)
        for dic, nome, chaves in ((bus, "BUS", ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "p_pv")),
                                  (bess, "BESS", ("eta_ch", "eta_dis", "fade", "soc_min", "soc_max"))):
            if dic is None:
                div.append("modelo_termico.%s ausente" % nome)
                continue
            for k in chaves:
                if k not in dic:
                    div.append("modelo_termico.%s[%r] ausente" % (nome, k))
                else:
                    cmp(k, mine[k], dic[k], "modelo_termico." + nome)
    if ia is not None:
        d = getattr(ia, "DEFAULTS", None)
        if d is None:
            div.append("modelo_ia.DEFAULTS ausente")
        else:
            for k in ("eta_dab", "eta_pol"):
                cmp(k, mine[k], d[k], "modelo_ia")
            cmp("q_aux", Q_AUX_HEAT_W, d["q_aux_other"] + d["q_oisl"], "modelo_ia (q_aux_other + q_oisl)")
    return div


# ---------------------------------------------------------------- testes embutidos (compativeis com pytest)
def _mine_as_contract():
    return {"eta_buck": ETA_BUCK, "eta_dab": ETA_DAB, "eta_pol": ETA_POL, "eta_bd": ETA_BD, "eta_ch": ETA_CH, "eta_dis": ETA_DIS, "p_aux": P_AUX_W,
            "q_aux": Q_AUX_HEAT_W, "p_pv": PV_OUT_DESIGN_W, "fade": FADE, "soc_min": SOC_MIN, "soc_max": SOC_MAX}


def test_fechamento_aleatorio():
    rng = np.random.default_rng(12345)
    worst = 0.0
    for _ in range(2000):
        a = rng.uniform(0.0, 60e3); b = rng.uniform(0.0, 45e3)
        e = rng.uniform(0.8, 1.0, 4)
        hn = {"buck": bool(rng.integers(0, 2)), "bd": bool(rng.integers(0, 2))}
        r = bus_flow(a, b, p_aux=rng.uniform(0, 2000), eta_buck=e[0], eta_dab=e[1], eta_pol=e[2], eta_bd=e[3], p_chg_max_bus=rng.choice([float("inf"), 3000.0, 0.0]), heat_in_node=hn)
        worst = max(worst, abs(r["residuo_W"]))
        assert r["curtail_array"] >= -1e-9 and r["q_buck"] >= -1e-9 and r["q_bd"] >= -1e-9 and r["q_dab"] >= -1e-9 and r["q_pol"] >= -1e-9
    assert worst < 1e-8, worst


def test_eficiencias_unitarias_sem_perdas():
    r = bus_flow(50000.0, 30000.0, p_aux=1000.0, eta_buck=1.0, eta_dab=1.0, eta_pol=1.0, eta_bd=1.0)
    assert abs(r["q_buck"]) + abs(r["q_bd"]) + abs(r["q_dab"]) + abs(r["q_pol"]) < 1e-9
    assert abs(r["s_bat_term"] - 19000.0) < 1e-9


def test_cadeia_de_carga_composta():
    c = load_chain(10000.0, 0.95, 0.90)
    assert abs(10000.0 / c["p_bus"] - 0.95 * 0.90) < 1e-12
    assert abs(c["q_pol"] + c["q_dab"] - (c["p_bus"] - 10000.0)) < 1e-9


def test_eta_pol_padrao_1_sem_perda_no_pol():
    assert ETA_POL == 1.0
    c = load_chain(30000.0)
    assert abs(c["q_pol"]) < 1e-12 and abs(c["p_bus"] - 30000.0 / ETA_DAB) < 1e-9
    assert abs(load_chain(30000.0, ETA_DAB, 0.90)["p_bus"] / c["p_bus"] - 1.0 / 0.90) < 1e-12


def test_descarga_no_eclipse():
    r = bus_flow(0.0, 18000.0)
    deficit = r["l_bus"]
    assert abs(r["s_bat_term"] + deficit / ETA_BD) < 1e-9 and abs(r["q_bd"] - (deficit / ETA_BD - deficit)) < 1e-9 and r["q_buck"] == 0.0


def test_limite_de_carga_gera_curtailment():
    r = bus_flow(50000.0, 20000.0, p_chg_max_bus=1000.0)
    assert abs(r["s_bat_term"] - ETA_BD * 1000.0) < 1e-9 and r["curtail_array"] > 0.0 and abs(r["residuo_W"]) < 1e-9


def test_fronteira_termica_fecha():
    r = bus_flow(50000.0, 30000.0)
    used_minus_s = 50000.0 - r["curtail_array"] - r["s_bat_term"]
    assert abs(r["q_node"] + r["opt_aux"] - used_minus_s) < 1e-8
    assert abs(r["heat_aux"] + r["opt_aux"] - P_AUX_W) < 1e-9


def test_heat_in_node_e_parametro_de_sensibilidade():
    a = bus_flow(50000.0, 30000.0, heat_in_node={"buck": True, "bd": True})
    b = bus_flow(50000.0, 30000.0, heat_in_node={"buck": False, "bd": False})
    c = bus_flow(50000.0, 30000.0, heat_in_node={"buck": False, "bd": True})
    assert abs((a["q_node"] - b["q_node"]) - (a["q_buck"] + a["q_bd"])) < 1e-9
    assert abs((a["q_node"] - c["q_node"]) - a["q_buck"]) < 1e-9
    assert abs(bus_flow(50000.0, 30000.0)["q_node"] - a["q_node"]) < 1e-12
    assert abs(a["residuo_W"]) < 1e-9 and abs(b["residuo_W"]) < 1e-9


def test_orbita_fecha_periodicamente():
    o = orbit_budget(T_ECL_CONTRATO_S, T_ORB_KEPLER_S)
    chk = orbit_budget(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, p_ti_sun=o["P_TI_sun_sustentavel_W"])
    assert abs(chk["saldo_energia_orbita_Wh"]) < 1e-6
    assert orbit_budget(T_ECL_CONTRATO_S, T_ORB_KEPLER_S, p_ti_sun=o["P_TI_sun_sustentavel_W"] + 1000.0)["saldo_energia_orbita_Wh"] < 0.0


def test_orbita_sem_perdas_da_bateria_reproduz_versao_anterior():
    te, T = T_ECL_CONTRATO_S, T_ORB_KEPLER_S
    o = orbit_budget(te, T, eta_ch=1.0, eta_dis=1.0, fade=0.0)
    l_ecl = 18000.0 / (ETA_DAB * ETA_POL) + P_AUX_W
    e_term = l_ecl * te / ETA_BD
    l_sun_max = ETA_BUCK * PV_OUT_DESIGN_W - e_term / (ETA_BD * (T - te))
    assert abs(o["P_TI_sun_sustentavel_W"] - (l_sun_max - P_AUX_W) * ETA_DAB * ETA_POL) < 1e-9
    assert abs(o["E_nom_req_Wh"] - e_term / 3600.0 / (SOC_MAX - SOC_MIN)) < 1e-9
    assert o["P_TI_sun_sustentavel_W"] > orbit_budget(te, T)["P_TI_sun_sustentavel_W"]       # perdas da bateria reduzem a potencia sustentavel


def test_monotonia_em_eficiencia_e_fade():
    te, T = T_ECL_CONTRATO_S, T_ORB_KEPLER_S
    base = orbit_budget(te, T)
    assert orbit_budget(te, T, eta_pol=0.95)["P_TI_sun_sustentavel_W"] < base["P_TI_sun_sustentavel_W"]
    assert orbit_budget(te, T, eta_buck=0.95)["P_TI_sun_sustentavel_W"] > base["P_TI_sun_sustentavel_W"]
    assert orbit_budget(te, T, eta_ch=0.95)["P_TI_sun_sustentavel_W"] < base["P_TI_sun_sustentavel_W"]
    assert orbit_budget(te, T, eta_dis=0.90)["P_TI_sun_sustentavel_W"] < base["P_TI_sun_sustentavel_W"]
    assert orbit_budget(2023.33, T)["P_TI_sun_sustentavel_W"] < base["P_TI_sun_sustentavel_W"]
    f0, f3 = orbit_budget(te, T, fade=0.0), orbit_budget(te, T, fade=0.30)
    assert f0["P_TI_sun_sustentavel_W"] == f3["P_TI_sun_sustentavel_W"]                       # fade nao muda P_TI, so a capacidade nominal
    assert abs(f3["E_nom_req_Wh"] / f0["E_nom_req_Wh"] - 1.0 / 0.70) < 1e-12


def test_regressao_contrato_latex():
    te, T, R = T_ECL_CONTRATO_S, T_ORB_KEPLER_S, REF_CONTRATO
    o = orbit_budget(te, T)
    assert abs(o["L_ecl_bus_W"] - R["L_ecl_bus_W"]) < 0.01, o["L_ecl_bus_W"]
    assert abs(o["P_TI_sun_sustentavel_W"] - R["P_TI_sun_sustentavel_W"]) < 0.02, o["P_TI_sun_sustentavel_W"]
    assert abs(o["E_nom_req_Wh"] - R["E_nom_req_Wh"]) < 0.1, o["E_nom_req_Wh"]
    fs = bus_flow(PV_OUT_DESIGN_W, o["P_TI_sun_sustentavel_W"])
    assert abs(fs["q_buck"] - R["Q_buck_sol_W"]) < 1e-6 and abs(fs["curtail_array"]) < 1e-6
    assert abs(fs["q_dab"] - R["Q_dab_sol_W"]) < 0.02 and abs(fs["q_node"] - R["q_node_sol_W"]) < 0.05, (fs["q_dab"], fs["q_node"])
    fe = bus_flow(0.0, 18000.0)
    assert abs(fe["q_node"] - R["q_node_ecl_W"]) < 0.02, fe["q_node"]


def test_dominio():
    for bad in (lambda: load_chain(-1.0), lambda: bus_flow(1.0, 1.0, eta_buck=0.0), lambda: orbit_budget(6000.0, 5926.0), lambda: bus_flow(float("nan"), 1.0),
                lambda: orbit_budget(1000.0, 5926.0, fade=1.0), lambda: orbit_budget(1000.0, 5926.0, eta_ch=0.0), lambda: orbit_budget(1000.0, 5926.0, eta_dis=1.2),
                lambda: bus_flow(1.0, 1.0, heat_in_node={"x": 1}), lambda: bus_flow(1.0, 1.0, heat_in_node={"buck": 1, "bd": True}), lambda: load_chain(True),
                lambda: bus_flow(1.0, 1.0, p_chg_max_bus=-1.0), lambda: orbit_budget(1000.0, 5926.0, p_ti_ecl=-5.0)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("deveria recusar entrada invalida")


def test_reprodutibilidade():
    assert orbit_budget(T_ECL_CONTRATO_S, T_ORB_KEPLER_S) == orbit_budget(T_ECL_CONTRATO_S, T_ORB_KEPLER_S)


def test_consistencia_com_stubs():
    c = _mine_as_contract()
    mt = types.SimpleNamespace(BUS={k: c[k] for k in ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "p_pv")},
                               BESS={k: c[k] for k in ("eta_ch", "eta_dis", "fade", "soc_min", "soc_max")})
    ia = types.SimpleNamespace(DEFAULTS={"eta_dab": c["eta_dab"], "eta_pol": c["eta_pol"], "q_aux_other": 560.0, "q_oisl": 343.2})
    assert verifica_consistencia_barramento(c, mt, ia) == []
    c2 = dict(c, eta_dab=0.95)
    assert verifica_consistencia_barramento(c2) != []
    mt2 = types.SimpleNamespace(BUS=dict(mt.BUS, eta_pol=0.90), BESS=mt.BESS)
    assert any(x.startswith("eta_pol") for x in verifica_consistencia_barramento(None, mt2))
    assert any("ausente" in x for x in verifica_consistencia_barramento(None, types.SimpleNamespace()))
    assert any(x.startswith("eta_pol") for x in verifica_consistencia_barramento(None, None, types.SimpleNamespace(DEFAULTS=dict(ia.DEFAULTS, eta_pol=0.90))))


TESTS = [test_fechamento_aleatorio, test_eficiencias_unitarias_sem_perdas, test_cadeia_de_carga_composta, test_eta_pol_padrao_1_sem_perda_no_pol, test_descarga_no_eclipse,
         test_limite_de_carga_gera_curtailment, test_fronteira_termica_fecha, test_heat_in_node_e_parametro_de_sensibilidade, test_orbita_fecha_periodicamente,
         test_orbita_sem_perdas_da_bateria_reproduz_versao_anterior, test_monotonia_em_eficiencia_e_fade, test_regressao_contrato_latex, test_dominio,
         test_reprodutibilidade, test_consistencia_com_stubs]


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
    return res


def run_report(T=T_ORB_KEPLER_S, t_ecl=T_ECL_CONTRATO_S):
    out = {"parametros": {"eta_buck": ETA_BUCK, "eta_dab": ETA_DAB, "eta_pol": ETA_POL, "eta_bd": ETA_BD, "eta_ch": ETA_CH, "eta_dis": ETA_DIS, "fade": FADE,
                          "eta_cadeia_carga": ETA_DAB * ETA_POL, "P_aux_W": P_AUX_W, "P_pv_out_W": PV_OUT_DESIGN_W, "T_s": T, "t_ecl_s": t_ecl}}
    base = orbit_budget(t_ecl, T)
    ps = base["P_TI_sun_sustentavel_W"]
    out["base"] = base
    out["fluxo_sol_P_TI_sustentavel_[W]"] = bus_flow(PV_OUT_DESIGN_W, ps)
    out["fluxo_eclipse_18kW_TI_[W]"] = bus_flow(0.0, 18000.0)
    out["TI_maximo_sol_sem_carregar_BESS_W"] = base["P_TI_sun_sem_carga_W"]
    out["comparacao_com_a_versao_anterior_[caso | P_TI_sol_W | E_nom_req_Wh]"] = [
        ["codigo anterior (eta_pol 0.90, bateria ideal, sem fade)", orbit_budget(t_ecl, T, eta_pol=0.90, eta_ch=1.0, eta_dis=1.0, fade=0.0)["P_TI_sun_sustentavel_W"],
         orbit_budget(t_ecl, T, eta_pol=0.90, eta_ch=1.0, eta_dis=1.0, fade=0.0)["E_nom_req_Wh"]],
        ["eta_pol 1.0, bateria ideal, sem fade", orbit_budget(t_ecl, T, eta_ch=1.0, eta_dis=1.0, fade=0.0)["P_TI_sun_sustentavel_W"],
         orbit_budget(t_ecl, T, eta_ch=1.0, eta_dis=1.0, fade=0.0)["E_nom_req_Wh"]],
        ["contrato completo (novo padrao)", ps, base["E_nom_req_Wh"]]]
    sens = []
    for nome, kw in (("eta_buck 0.88", {"eta_buck": 0.88}), ("eta_buck 0.94", {"eta_buck": 0.94}), ("eta_buck 0.96", {"eta_buck": 0.96}), ("eta_dab 0.95", {"eta_dab": 0.95}),
                     ("eta_dab 0.98", {"eta_dab": 0.98}), ("eta_pol 0.90 (legado)", {"eta_pol": 0.90}), ("eta_bd 0.95", {"eta_bd": 0.95}), ("eta_bd 0.99", {"eta_bd": 0.99}),
                     ("eta_ch 0.98", {"eta_ch": 0.98}), ("eta_dis 0.95", {"eta_dis": 0.95}), ("fade 0.10", {"fade": 0.10}), ("fade 0.30", {"fade": 0.30}),
                     ("P_pv -5%", {"p_pv_out": 0.95 * PV_OUT_DESIGN_W}), ("P_pv +5%", {"p_pv_out": 1.05 * PV_OUT_DESIGN_W}), ("P_aux 500 W", {"p_aux": 500.0}),
                     ("P_aux 1500 W", {"p_aux": 1500.0}), ("P_TI_ecl 10 kW", {"p_ti_ecl": 10000.0}), ("P_TI_ecl 25 kW", {"p_ti_ecl": 25000.0})):
        o = orbit_budget(t_ecl, T, **kw)
        sens.append([nome, o["P_TI_sun_sustentavel_W"], o["P_TI_sun_sustentavel_W"] - ps, o["E_nom_req_Wh"], o["E_nom_req_Wh"] - base["E_nom_req_Wh"]])
    out["sensibilidade_OAT_[caso | P_TI_sol_W | dP_W | E_nom_req_BOL_Wh | dE_Wh]"] = sens
    hn = {}
    for nome, h in (("buck+bd", {"buck": True, "bd": True}), ("so buck", {"buck": True, "bd": False}), ("so bd", {"buck": False, "bd": True}), ("nenhum", {"buck": False, "bd": False})):
        hn[nome] = {"q_node_sol_W": bus_flow(PV_OUT_DESIGN_W, ps, heat_in_node=h)["q_node"], "q_node_ecl_W": bus_flow(0.0, 18000.0, heat_in_node=h)["q_node"]}
    out["fronteira_termica_B04"] = hn
    nod = orbit_budget(T_ECL_NODAL_S, T_ORB_NODAL_S)
    out["periodo_nodal_Modulo2_(valores arredondados)"] = {"P_TI_sol_W": nod["P_TI_sun_sustentavel_W"], "dif_vs_base_W": nod["P_TI_sun_sustentavel_W"] - ps,
                                                           "E_nom_req_Wh": nod["E_nom_req_Wh"], "dE_Wh": nod["E_nom_req_Wh"] - base["E_nom_req_Wh"]}
    out["corrente_barramento_A_(50kW_400V)"] = PV_OUT_DESIGN_W / V_BUS
    out["perda_ohmica_por_miliohm_W_[R_DADO_AUSENTE]"] = (PV_OUT_DESIGN_W / V_BUS) ** 2 * 1e-3
    return out


if __name__ == "__main__":
    tests = run_selftests()
    falhas = {k: v for k, v in tests.items() if v != "PASS"}
    if falhas:
        raise RuntimeError("TESTES FALHARAM: " + json.dumps(falhas, ensure_ascii=False))
    print(json.dumps({"testes": tests, "relatorio": run_report()}, indent=1, default=float, ensure_ascii=False))
