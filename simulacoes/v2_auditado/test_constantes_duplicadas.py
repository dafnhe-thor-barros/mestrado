"""test_constantes_duplicadas.py -- Gate Final: verifica igualdade de constantes duplicadas entre modulos."""
import importlib
import math

import contrato_parametros as cp

MODS = {}
for nome in ("modelo_bess", "janela_pue", "rodar_campanha_marco5", "sintonia_reativo", "gerar_figuras_marco5"):
    try:
        MODS[nome] = importlib.import_module(nome)
    except Exception as e:
        MODS[nome] = e


def _check_num(label, a, b, rtol=1e-9):
    ok = math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=1e-12)
    print("%-48s %s (a=%r, b=%r)" % (label, "OK" if ok else "DIFERE", a, b))
    return ok


def main():
    ok_all = True
    mb = MODS["modelo_bess"]
    jp = MODS["janela_pue"]
    rc = MODS["rodar_campanha_marco5"]
    sr = MODS["sintonia_reativo"]
    gf = MODS["gerar_figuras_marco5"]

    # T_ORB e T_ECL
    ok_all &= _check_num("T_ORB: modelo_bess vs gerar_figuras_marco5", mb.T_ORB_KEPLER_S, gf.T_ORB, rtol=1e-6)
    ok_all &= _check_num("T_ECL: modelo_bess vs gerar_figuras_marco5", mb.T_ECL_CONTRATO_S, gf.T_ECL, rtol=1e-6)
    # LIM_PUE
    ok_all &= _check_num("LIM_PUE: janela_pue vs rodar_campanha_marco5", jp.LIM_PUE, rc.LIM_PUE, rtol=1e-12)
    # LIM_TJ
    ok_all &= _check_num("LIM_TJ: contrato PROJETO_1P0 vs rodar_campanha", cp.PROJETO_1P0["tj_lim_c"], rc.LIM_TJ, rtol=1e-12)
    # SEEDS_CAL
    eq_seeds = tuple(rc.SEEDS_CAL) == tuple(sr.SEEDS_CAL_DEFAULT)
    print("%-48s %s (rc=%r, sr=%r)" % ("SEEDS_CAL: rodar_campanha vs sintonia_reativo", "OK" if eq_seeds else "DIFERE", tuple(rc.SEEDS_CAL), tuple(sr.SEEDS_CAL_DEFAULT)))
    ok_all &= eq_seeds

    if not ok_all:
        raise SystemExit(1)
    print("TODAS AS CONSTANTES DUPLICADAS CONSISTENTES")


if __name__ == "__main__":
    main()
