"""modelo_constelacao.py -- Fase 8: Modelagem estatistica de constelacao 20+2 nos com OISL (sem 22 EDOs).
Todos os nos sao replicas estatisticas do no representativo de 50 kW (fases orbitais complementares).
"""
import math
from dataclasses import dataclass, field


@dataclass
class ConstellationNode:
    """Representacao estatistica de um no identico de 50 kW."""
    node_id: int
    phase_rad: float = 0.0
    available: bool = True
    is_spare: bool = False
    soc: float = 0.85
    tj_c: float = 65.0
    load_frac: float = 0.70
    max_tops: float = 62400.0  # 100 modulos x 624 TOPS

    def in_eclipse(self, t, t_orb=5801.0, t_ecl=1131.6):
        tau = (t + self.phase_rad / (2.0 * math.pi) * t_orb) % t_orb
        return abs(tau - 0.5 * t_orb) < 0.5 * t_ecl


@dataclass
class OISLNetwork:
    """Topologia da constelacao: 20 nos ativos + 2 reservas; OISL 100 Gbps - 1 Tbps."""
    n_active: int = 20
    n_spare: int = 2
    link_capacity_gbps: float = 100.0
    p_oisl_w: float = 440.0
    tau_oisl_s: float = 0.015  # ~15 ms entre nos vizinhos (~4500 km / c + processamento)
    nodes: list = field(default_factory=list)

    def __post_init__(self):
        if not self.nodes:
            total = self.n_active + self.n_spare
            for i in range(total):
                self.nodes.append(ConstellationNode(
                    node_id=i,
                    phase_rad=2.0 * math.pi * i / total,
                    available=True,
                    is_spare=(i >= self.n_active),
                    soc=0.85,
                    tj_c=65.0,
                    load_frac=0.0 if i >= self.n_active else 0.65,
                ))


def estimate_constellation_capacity(t, nodes, t_orb=5801.0, t_ecl=1131.6):
    """Capacidade agregada disponivel (TOPS) de nos fora de eclipse (ou com SoC >= 0.80) e Tj < 76 C."""
    cap = 0.0
    n_ready = 0
    for nd in nodes:
        if not nd.available:
            continue
        ecl = nd.in_eclipse(t, t_orb, t_ecl)
        if (not ecl or nd.soc >= 0.80) and nd.tj_c < 76.0:
            headroom = max(0.0, 1.0 - nd.load_frac)
            cap += headroom * nd.max_tops
            n_ready += 1
    return {"cap_tops": cap, "n_ready_nodes": n_ready}


def oisl_energy_cost(data_bits, distance_km=2000.0, link_capacity_gbps=100.0, p_oisl_w=440.0):
    """Energia [Wh] e latencia [s] para transmitir data_bits via OISL."""
    t_tx = float(data_bits) / max(link_capacity_gbps * 1e9, 1.0)
    t_prop = float(distance_km) / 299792.458
    e_wh = p_oisl_w * t_tx / 3600.0
    return {"energy_Wh": e_wh, "latency_s": t_tx + t_prop, "t_tx_s": t_tx, "t_prop_s": t_prop}


def offload_decision(local_state, nodes, horizon_s=600.0, t=0.0, t_orb=5801.0, t_ecl=1131.6):
    """Decide fracao de carga local alpha_local em [0, 1] (1 - alpha_local e offloaded via OISL).
    Se o no local esta em eclipse ou com SoC < 0.78 ou Tj > 77 C e ha capacidade na constelacao, reduz alpha_local.
    """
    soc = float(local_state.get("soc", 0.85))
    tj_c = float(local_state.get("tj_c", 65.0))
    in_ecl = bool(local_state.get("in_eclipse", False))
    cap = estimate_constellation_capacity(t, nodes, t_orb, t_ecl)
    if cap["n_ready_nodes"] == 0:
        return {"alpha_local": 1.0, "offload_frac": 0.0, "n_ready_nodes": 0}
    alpha = 1.0
    if in_ecl and soc < 0.82:
        alpha = min(alpha, 0.25 if soc < 0.75 else 0.50)
    if tj_c > 77.0:
        alpha = min(alpha, 0.70)
    return {"alpha_local": alpha, "offload_frac": 1.0 - alpha, "n_ready_nodes": cap["n_ready_nodes"]}


def constellation_fault_mitigation(failed_node_id, nodes):
    """Marca no como falho e promove 1 no reserva (se disponivel), redistribuindo a carga."""
    activated_spare = None
    for nd in nodes:
        if nd.node_id == failed_node_id:
            nd.available = False
            nd.load_frac = 0.0
    for nd in nodes:
        if nd.is_spare and nd.available and nd.load_frac == 0.0:
            nd.is_spare = False
            nd.load_frac = 0.65
            activated_spare = nd.node_id
            break
    n_avail = sum(1 for nd in nodes if nd.available)
    return {"failed_node_id": failed_node_id, "activated_spare": activated_spare, "n_available_nodes": n_avail}


# --- Item 1.4: Fisica do OISL (apontamento, atenuacao atmosferica, handover, energia/bit) ---
def pointing_loss_db(az_err_urad, el_err_urad, wavelength_um=1.55, beam_divergence_urad=20.0):
    """Perda por erro de apontamento gaussiano [dB]: L_p = 4.343 * (theta_err / (theta_div/2))^2."""
    theta_err = math.hypot(float(az_err_urad), float(el_err_urad))
    w0 = max(float(beam_divergence_urad) * 0.5, 1e-6)
    return 4.342944819 * (theta_err / w0) ** 2


def atmospheric_loss_db(elevation_deg):
    """Atenuacao atmosferica [dB] para enlace espaco-solo (OISL inter-satelite no vacuo = 0 dB se elevation_deg >= 90)."""
    el = float(elevation_deg)
    if el >= 90.0:
        return 0.0  # enlace puramente exoatmosferico (vacuo)
    el_clamped = max(5.0, el)
    # Modelo secante simplificado em 1550 nm (ceu claro ~0.3 dB no zenite)
    return 0.3 / math.sin(math.radians(el_clamped))


def handover_time_s(relative_velocity_m_s, overlap_angle_deg, distance_km=2000.0):
    """Janela disponivel / tempo de handover optico [s] entre planos/nos vizinhos."""
    v_rel = max(abs(float(relative_velocity_m_s)), 1e-3)
    arc_m = float(distance_km) * 1e3 * math.radians(max(float(overlap_angle_deg), 1e-3))
    return arc_m / v_rel


def oisl_energy_per_bit_J(bit_rate_bps=100e9, distance_km=2000.0, tx_power_W=440.0):
    """Energia por bit [J/bit] do terminal OISL (inclui overhead optico/eletrico de tx_power_W)."""
    return float(tx_power_W) / max(float(bit_rate_bps), 1.0)
