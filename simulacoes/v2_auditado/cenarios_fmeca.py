"""cenarios_fmeca.py -- Fase 5: Cenarios concretos de FMECA (F1-F12), criterios e exportacao."""
import json
from contrato_parametros import FMECA_BASE, GAVETA_FMECA
import marco5_tems as m5

CRITERIOS_PADRAO = {
    "tj_max_C": {"limite": 80.0, "modo": "le"},
    "soc_min": {"limite": 0.70 - 1e-3, "modo": "ge"},
    "aux_shed_Wh": {"limite": 0.0, "modo": "le"},
    "t_above_80_s": {"limite": 0.0, "modo": "le"},
    "t_soc_below_min_s": {"limite": 0.0, "modo": "le"},
}

CRITERIOS_TENSAO = {
    "V_cell_min": {"limite": 2.70, "modo": "ge"},
    "V_cell_max": {"limite": 4.10, "modo": "le"},
}


def _crit(**extra):
    c = dict(CRITERIOS_PADRAO)
    c.update(extra)
    return c


CENARIOS_FMECA = {
    "F1": {
        "desc": "Eclipse longo (t_ecl=2400 s)",
        "events": [{"id": "F1_ecl", "t_ini": 0.0, "dur": 12000.0, "rampa": 0.0,
                    "alvo": "t_ecl", "modo": "set", "valor": 2400.0, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 5,
    },
    "F2": {
        "desc": "Albedo quente (+20%)",
        "events": [{"id": "F2_alb", "t_ini": 300.0, "dur": 1800.0, "rampa": 30.0,
                    "alvo": "albedo", "modo": "scale", "valor": 1.20, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F3": {
        "desc": "Degradacao de radiador (-20% a_pl)",
        "events": [{"id": "F3_apl", "t_ini": 300.0, "dur": 600.0, "rampa": 60.0,
                    "alvo": "a_pl", "modo": "scale", "valor": 0.80, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F4": {
        "desc": "String BESS aberta (n_par=18)",
        "events": [{"id": "F4_npar", "t_ini": 300.0, "dur": 3600.0, "rampa": 0.0,
                    "alvo": "n_par", "modo": "set", "valor": 18.0, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F5": {
        "desc": "R_bus aumenta 10x",
        "events": [{"id": "F5_rbus", "t_ini": 300.0, "dur": 600.0, "rampa": 30.0,
                    "alvo": "r_bus_mohm", "modo": "scale", "valor": 10.0, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F6": {
        "desc": "Sensor Tj com vies (+2 K)",
        "events": [{"id": "F6_vies", "t_ini": 300.0, "dur": 1800.0, "rampa": 0.0,
                    "alvo": "vies_tj", "modo": "add", "valor": 2.0, "camada": "sensor", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F7": {
        "desc": "Sensor Tj travado (stuck 350 K)",
        "events": [{"id": "F7_stuck", "t_ini": 300.0, "dur": 600.0, "rampa": 0.0,
                    "alvo": "stuck_tj", "modo": "set", "valor": 350.0, "camada": "sensor", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F8": {
        "desc": "Estimador otimista (nca18650_ocv)",
        "events": [{"id": "F8_ocv", "t_ini": 0.0, "dur": 12000.0, "rampa": 0.0,
                    "alvo": "ocv_profile", "modo": "set", "valor": "nca18650_ocv", "camada": "estimador", "ativo": True}],
        "criterios": _crit(**CRITERIOS_TENSAO),
        "n_orb": 3,
    },
    "F9": {
        "desc": "Perda de modulos IA (n_mod=90)",
        "events": [{"id": "F9_nmod", "t_ini": 300.0, "dur": 3600.0, "rampa": 0.0,
                    "alvo": "n_mod", "modo": "set", "valor": 90.0, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F10": {
        "desc": "Falha parcial PV (-30% p_pv)",
        "events": [{"id": "F10_pv", "t_ini": 300.0, "dur": 1200.0, "rampa": 10.0,
                    "alvo": "p_pv", "modo": "scale", "valor": 0.70, "camada": "planta", "ativo": True}],
        "criterios": _crit(),
        "n_orb": 5,
    },
    "F11": {
        "desc": "Degradacao de conversor DAB/BD (-5%)",
        "events": [
            {"id": "F11_dab", "t_ini": 300.0, "dur": 1800.0, "rampa": 30.0,
             "alvo": "eta_dab", "modo": "scale", "valor": 0.95, "camada": "planta", "ativo": True},
            {"id": "F11_bd", "t_ini": 300.0, "dur": 1800.0, "rampa": 30.0,
             "alvo": "eta_bd", "modo": "scale", "valor": 0.95, "camada": "planta", "ativo": True},
        ],
        "criterios": _crit(),
        "n_orb": 3,
    },
    "F12": {
        "desc": "Falha composta (albedo + a_pl + vies_tj)",
        "events": [
            {"id": "F12_alb", "t_ini": 300.0, "dur": 1800.0, "rampa": 30.0,
             "alvo": "albedo", "modo": "scale", "valor": 1.20, "camada": "planta", "ativo": True},
            {"id": "F12_apl", "t_ini": 300.0, "dur": 1800.0, "rampa": 60.0,
             "alvo": "a_pl", "modo": "scale", "valor": 0.85, "camada": "planta", "ativo": True},
            {"id": "F12_vies", "t_ini": 300.0, "dur": 1800.0, "rampa": 0.0,
             "alvo": "vies_tj", "modo": "add", "valor": 1.5, "camada": "sensor", "ativo": True},
        ],
        "criterios": _crit(),
        "n_orb": 5,
    },
}


def avaliar_criterio(cenario, res):
    """Avalia criterios de aceitacao de um cenario FMECA contra um dict de resultado."""
    crits = cenario["criterios"]
    detalhes = {}
    ok_all = True
    for k, regra in crits.items():
        if k not in res:
            detalhes[k] = {"valor": None, "limite": regra["limite"], "ok": False}
            ok_all = False
            continue
        v = res[k]
        lim = regra["limite"]
        ok = (v <= lim + 1e-9) if regra["modo"] == "le" else (v >= lim - 1e-9)
        detalhes[k] = {"valor": v, "limite": lim, "ok": bool(ok)}
        if not ok:
            ok_all = False
    return {"aprovado": ok_all, "detalhes": detalhes}


def run_fmeca(cenario_id, seeds=(2000, 2001, 2002), contrato_base=FMECA_BASE, ctrl="R", n_orb=None):
    """Executa um cenario FMECA para as sementes da GAVETA_FMECA e avalia criterios."""
    cen = CENARIOS_FMECA[cenario_id]
    runs = []
    for s in seeds:
        if not (GAVETA_FMECA[0] <= s <= GAVETA_FMECA[1]):
            raise ValueError("seed %d fora de GAVETA_FMECA %r" % (s, GAVETA_FMECA))
        cfg = {
            "contrato": dict(contrato_base),
            "ctrl": ctrl,
            "seed": s,
            "n_orb": cen["n_orb"] if n_orb is None else n_orb,
            "fault_events": cen["events"],
        }
        res = m5.run_closed_loop(cfg)
        aval = avaliar_criterio(cen, res)
        runs.append({"seed": s, "res": res, "avaliacao": aval})
    aprovado = all(r["avaliacao"]["aprovado"] for r in runs)
    return {"id": cenario_id, "desc": cen["desc"], "aprovado": aprovado, "runs": runs}


def exportar_fmeca_markdown(resultados):
    """Gera tabela Markdown pronta para a dissertacao a partir de lista de saidas de run_fmeca."""
    linhas = [
        "| ID | Descricao | Tj_max (C) | SoC_min | Aux_shed (Wh) | P_bus_loss_max (W) | Status |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for r in resultados:
        tj_m = max(x["res"]["tj_max_C"] for x in r["runs"])
        soc_m = min(x["res"]["soc_min"] for x in r["runs"])
        aux_m = max(x["res"]["aux_shed_Wh"] for x in r["runs"])
        pbl_m = max(x["res"].get("p_bus_loss_max_W", 0.0) for x in r["runs"])
        st = "OK" if r["aprovado"] else "FALHA"
        linhas.append("| %s | %s | %.2f | %.4f | %.3f | %.2f | %s |" % (
            r["id"], r["desc"], tj_m, soc_m, aux_m, pbl_m, st))
    return "\n".join(linhas)


def exportar_fmeca_json(resultados, path="saida_fmeca.json"):
    """Salva resumo dos resultados FMECA em JSON."""
    payload = []
    for r in resultados:
        payload.append({
            "id": r["id"],
            "desc": r["desc"],
            "aprovado": r["aprovado"],
            "runs": [
                {
                    "seed": x["seed"],
                    "tj_max_C": x["res"]["tj_max_C"],
                    "soc_min": x["res"]["soc_min"],
                    "aux_shed_Wh": x["res"]["aux_shed_Wh"],
                    "p_bus_loss_max_W": x["res"].get("p_bus_loss_max_W", 0.0),
                    "aprovado": x["avaliacao"]["aprovado"],
                }
                for x in r["runs"]
            ],
        })
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    return path
