"""modelo_conversor.py -- Fase 7: Modelo de conversor (regulated vs mppt) e criterio de estabilidade de Middlebrook.
Bibliografia:
  [2] R. D. Middlebrook, "Input Filter Considerations in Design and Application of Switching Regulators," IEEE IAS, 1976.
  [3] R. W. Erickson and D. Maksimovic, "Fundamentals of Power Electronics," 2nd ed., Springer, 2001.
  [4] P. T. Krein, "Elements of Power Electronics," 2nd ed., Oxford, 2015.
"""
import math


def converter_current(p_net_W, v_bus, v_ref=400.0, mode="regulated", kp_reg=0.5):
    """Retorna corrente equivalente injetada no capacitor do barramento [A].
    - regulated: malha proporcional mantem v_bus ~ v_ref dentro da banda permitida.
    - mppt: conversor segue ponto de maxima potencia do PV, permitindo v_bus variar conforme balanco de potencia.
    """
    v_eff = max(float(v_bus), 100.0)
    if mode == "regulated":
        return (p_net_W / v_eff) + kp_reg * (v_ref - v_eff)
    if mode == "mppt":
        return p_net_W / v_eff
    raise ValueError("converter_mode deve ser 'regulated' ou 'mppt' (recebido %r)" % (mode,))


def middlebrook_margin(L_H, C_bus_F, R_bus_ohm, P_load_W, V_bus_V=400.0, margin_req_dB=6.0):
    """Criterio de estabilidade de Middlebrook para carga de potencia constante (CPL):
      |Z_out(s)|_max ~ L / (C * R_damp)  (pico de impedancia do filtro LC de entrada; R_damp = max(R_bus, 0.05 Ohm))
      |Z_in|         = V_bus^2 / P_load  (impedancia incremental da CPL)
      Margem [dB]    = 20 * log10(|Z_in| / |Z_out|_max)
    Estavel se margem >= margin_req_dB (6 dB <=> |Z_out / Z_in| <= 0.5).
    """
    r_damp = max(float(R_bus_ohm), 0.05)
    z_out_max = float(L_H) / max(float(C_bus_F) * r_damp, 1e-12)
    p_eff = max(float(P_load_W), 1.0)
    z_in_min = (float(V_bus_V) ** 2) / p_eff
    ratio = z_out_max / max(z_in_min, 1e-12)
    margin_dB = 20.0 * math.log10(max(z_in_min / max(z_out_max, 1e-12), 1e-12))
    return {
        "z_out_max_ohm": z_out_max,
        "z_in_min_ohm": z_in_min,
        "ratio": ratio,
        "margin_dB": margin_dB,
        "estavel": bool(margin_dB >= margin_req_dB),
    }
