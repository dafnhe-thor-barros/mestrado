"""marco5_tems.py -- Marco 5: malha fechada TEMS (DVFS-only) sobre a planta do Marco 3.
Controladores: S0 (40 kW continuo), S1 (estatico energeticamente viavel), R (PI reativo), TEMS com preditor RC3 (Euler / Radau), SOLVER (oraculo) ou PINN.
Planta "verdadeira" = Plant (modelo_termico.py, N = 40). O controlador so ve sensores (T_j, T_raiz) com ruido/vies do contrato.
Requer: numpy, scipy (so RC3 Radau), modelo_termico.py e contrato_parametros.py na mesma pasta. torch + modelo_pinn.py SO para o preditor PINN.
Uso:  python marco5_tems.py --scenarios nominal burst --ctrls S0 S1 R TEMS_RC3 --seeds 0 1 --sensor sem_calibracao --norb 3 --out saida.json

REVISAO MODULO #10 (02/12/2026), decisoes do usuario. PRINCIPIO: os PADROES reproduzem os resultados anteriores (mesmas equacoes, mesmas sementes); o que e novo e opt-in
ou entra em CHAVES NOVAS do JSON. Este arquivo era tratado como 'congelado'; as mudancas ficaram restritas ao que segue.
 M-02  PINNPred.domain_distance usa mp.DOMINIOS[model.dominio] (caixa de treino do proprio checkpoint). Para a v2c.pt e identico a antes (mp.RNG_, mp.DJR).
 M-03  margem do fallback: PADRAO inalterado (m_pred = max(m_pred, M_PRED_K_RC3); para o TEMS_PINN isso e a margem da PINN, 1,09 K, conservadora). O comentario antigo dizia
       o contrario ('usa a margem do RC3'). Opcao --fallback-margem rc3 usa M_PRED_K_RC3 (0,33 K). Descontinuidade: no corte d = OOD_CORTES[1] a margem de m_pred cai de
       M_PRED_K + M_OOD_MAX_K (4,09 K) para a do fallback (1,09 K no padrao; 0,33 K com rc3).
 M-04  M_OOD_MAX_K e SOMADO a m_pred (rampa entre os dois cortes): em d = 0,35 a margem e M_PRED_K + M_OOD_MAX_K, nao M_OOD_MAX_K. O texto deve dizer 'acrescenta ate'.
 M-01  RC3 do TEMS_RC3 = Euler implicito com passo ate 15 s; M_PRED_K_RC3 foi calibrado com Radau (auditoria). PADRAO inalterado; --rc3-metodo {euler,radau} e --rc3-dt SEGUNDOS
       sao opcoes (valem para TEMS_RC3 e para o fallback do TEMS_PINN; --rc3-dt so para os preditores RC3). A recalibracao fica para o Gate Final.
 M-07  --verificar-pinn: mp.load(ckpt, verificar=True) (planta, area e janela do checkpoint). Opt-in; verify_checkpoint (hash do arquivo) continua como antes.
 JSON: chaves novas por linha (ood_dist_max, ood_dist_media, n_dec_ood_gt_015, n_dec_ood_gt_035, m_total_K_max, m_total_K_media) e, no payload, versao_tems e opcoes_tems.
 verifica_consistencia_tems(contrato, mt, mp, cp): confere as constantes que este arquivo usa contra o contrato, modelo_termico e modelo_pinn (lista vazia = consistente).
 NAO ALTERADO: M_PRED_K, M_PRED_K_RC3, OOD_CORTES, M_OOD_MAX_K, m_sensor (cobre so o vies do sensor, nao o ruido sigma = 0,5 K), env_q_abs (ambiente legado), q_rest_model.
"""
import argparse
import json
import math
import time

import numpy as np

from modelo_termico import (T0K, SIGMA, T_ORB, T_ECL, IA, Plant, static_drive, _merge, optics,
                            ia_p, ia_f_for_power, size_bess, analytic_orbit, orbit_breaks)
from contrato_parametros import (A_PL_PROJETO, PROJETO_1P0, LEGADO_2B_0P90, M_PRED_K, M_PRED_K_RC3, M_OOD_MAX_K, OOD_CORTES, DTIP_PRIOR, DTIP_RANGE,
                                 SENSOR_MARGEM_K, sensor_cfg, contract_hash, sha256_file, verify_checkpoint)
from modelo_bess import apply_n_par_fault, cell_voltage_limits, resolve_life_profile, terminal_fade_factor

FAULT_EVENT_SCHEMA = {
    "id": str,
    "t_ini": float,
    "dur": float,
    "rampa": float,
    "alvo": str,
    "modo": str,   # "set", "scale", "add"
    "valor": float,
    "camada": str, # "planta", "sensor", "estimador", "atuador"
    "ativo": bool,
}

FAULT_ALVOS_PERMITIDOS = {
    # planta
    "albedo", "olr", "G", "beta_deg", "a_pl", "eps", "p_aux", "q_aux",
    "fade", "r_int_factor", "n_par", "ecap", "eta_dab", "eta_bd",
    "r_bus_mohm", "f_max", "n_mod", "t_ecl",
    # sensor
    "vies_tj", "vies_tr", "stuck_tj",
    # estimador
    "ocv_profile",
}

_PLANT_KEY_MAP = {"albedo": "albedo", "olr": "q_ir", "G": "g_sun", "beta_deg": "beta_deg", "t_ecl": "t_ecl"}


def _event_factor(t, t_ini, dur, rampa):
    """Fator de ativacao do evento: 0 fora, 1 dentro, rampa linear."""
    if t < t_ini:
        return 0.0
    if dur > 0.0 and t >= t_ini + dur:
        return 0.0
    if rampa <= 0.0:
        return 1.0
    t_ramp_end = t_ini + rampa
    if t >= t_ramp_end:
        return 1.0
    return (t - t_ini) / rampa


def apply_fault_events(t, c, cfg, bess=None, sensor_state=None, estimator_state=None, p_true=None):
    """Aplica eventos de falha no instante t. Retorna (c_mod, bess_mod, sensor_mod, est_mod)."""
    events = cfg.get("fault_events") if cfg else None
    if not events:
        return None, None, None, None
    c_mod = None
    bess_mod = None
    sensor_mod = None
    est_mod = None
    for ev in events:
        if not ev.get("ativo", True):
            continue
        f = _event_factor(t, ev["t_ini"], ev.get("dur", 0.0), ev.get("rampa", 0.0))
        if f <= 0.0:
            continue
        alvo = ev["alvo"]
        modo = ev["modo"]
        valor = ev["valor"]
        camada = ev.get("camada", "planta")
        if modo == "set":
            v_eff = valor
        elif modo == "scale":
            v_eff = 1.0 + f * (valor - 1.0)
        elif modo == "add":
            v_eff = f * valor
        else:
            continue
        if camada == "planta":
            if c_mod is None:
                c_mod = dict(c)
            if alvo == "n_par" and bess is not None:
                if bess_mod is None:
                    bess_mod = dict(bess)
                bess_mod = apply_n_par_fault(bess_mod, int(round(v_eff)))
            elif alvo in _PLANT_KEY_MAP and alvo not in c_mod:
                pk = _PLANT_KEY_MAP[alvo]
                ant = p_true[pk] if (p_true is not None and pk in p_true) else None
                if modo == "set":
                    c_mod[alvo] = v_eff
                elif modo == "scale" and ant is not None:
                    c_mod[alvo] = ant * v_eff
                elif modo == "add" and ant is not None:
                    c_mod[alvo] = ant + v_eff
            else:
                if alvo not in c_mod:
                    continue
                ant = c_mod[alvo]
                if modo == "set":
                    c_mod[alvo] = v_eff
                elif modo == "scale":
                    c_mod[alvo] = ant * v_eff
                elif modo == "add":
                    c_mod[alvo] = ant + v_eff
        elif camada == "sensor":
            if sensor_mod is None:
                sensor_mod = {} if sensor_state is None else dict(sensor_state)
            if modo == "set":
                sensor_mod[alvo] = v_eff
            elif modo == "add":
                sensor_mod[alvo] = sensor_mod.get(alvo, 0.0) + v_eff
            elif modo == "scale":
                sensor_mod[alvo] = sensor_mod.get(alvo, 1.0) * v_eff
        elif camada == "estimador":
            if est_mod is None:
                est_mod = {} if estimator_state is None else dict(estimator_state)
            if modo == "set":
                est_mod[alvo] = v_eff
    return c_mod, bess_mod, sensor_mod, est_mod


_TB = 1e-6   # tolerancia de fronteira de orbita [s]: os instantes da malha de eventos sao arredondados a 1e-6 s (run_closed_loop), entao a tolerancia tem de ser >= 5e-7
VERSAO_TEMS = 2   # 1 = versao anterior ao Modulo #10; 2 = Modulo #10 (opcoes M-01/M-03/M-07, M-02 e chaves novas no JSON)


def _now():
    return time.perf_counter()


def _r(o, nd=7):
    if isinstance(o, (float, np.floating)):
        o = float(o)
        return float("%.*g" % (nd, o)) if math.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, dict):
        return {k: _r(v, nd) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_r(v, nd) for v in o]
    if isinstance(o, np.ndarray):
        return _r(o.tolist(), nd)
    return o


def ceil_div(a, b):
    return max(1, int(math.ceil(a / b - 1e-9)))


def bisect_max(ok, lo, hi, n=10):
    """Maior f em [lo, hi] com ok(f) verdadeiro, assumindo ok monotono decrescente em f e ok(lo) verdadeiro.
    AUDITORIA (M6): n=10 iteracoes -> resolucao (1410-300)/2^10 = 1.08 MHz (antes n=7 -> 8.67 MHz)."""
    if ok(hi):
        return hi
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        if ok(mid):
            lo = mid
        else:
            hi = mid
    return lo


def plant_par(c, extra=None):
    d = {"n_mod": c["n_mod"], "kappa_dab": 1.0 / (c["eta_dab"] * c["eta_pol"]) - 1.0}
    if extra:
        d.update(extra)
    return d


def _bess_kw(c):
    kw = {k: c[k] for k in ("eta_buck", "eta_dab", "eta_pol", "eta_bd", "p_aux", "eta_ch", "eta_dis", "fade", "n_ser", "e_cell", "soc_min", "soc_max")}
    kw["p_pv"] = c["p_pv"]
    return kw


def battery_for(c):
    s = size_bess(T_ECL, T_ORB, 18000.0, **_bess_kw(c))
    cyc = float(c.get("cycles_equivalent", 0.0))
    lp = c.get("life_profile")
    if cyc > 0.0:
        cap_rem, _ = terminal_fade_factor(cyc, life_profile=lp)
        return s, s["n_cells"] * c["e_cell"] * cap_rem
    return s, s["n_cells"] * c["e_cell"] * (1.0 - c["fade"])


def sun_cap(c):
    return analytic_orbit(T_ECL, T_ORB, 18000.0, **_bess_kw(c))["P_TI_sun_sust_W"]


def env_eclipse(t, p):
    T, te = p["t_orb"], p["t_ecl"]
    return abs((t % T) - 0.5 * T) < 0.5 * te


def env_q_abs(t, p):
    """Absorvido por area de planta (2 faces): albedo (alpha G a F mu) + IR terrestre; opcao 1 (phi = 90 graus, sem Sol direto)."""
    alpha, eps = optics(p)
    T = p["t_orb"]
    mu = max(0.0, math.cos(math.radians(p["beta_deg"])) * math.cos(2.0 * math.pi * (t % T) / T))
    return 2.0 * (alpha * p["g_sun"] * p["albedo"] * p["f_view"] * mu + eps * p["q_ir"] * p["f_view"])


def orbit_break_times(p, t0, t1):
    nb = int(t1 / p["t_orb"]) + 2
    return [b for b in orbit_breaks(p, nb) if t0 + 1e-6 < b < t1 - 1e-6]


def bus_step(c, pv_out, p_ti, dt, E, ecap, floor):
    """Balanco do barramento num passo dt [s]. E em Wh quimicos. floor = fracao minima de SoC que a protecao respeita.
    Retorna a TI efetivamente servida (reduzida se o BESS nao cobre), o calor externo ao no (q_rest) e o residuo de balanco."""
    chain = c["eta_dab"] * c["eta_pol"]
    l_req = p_ti / chain + c["p_aux"]
    r_bus = c.get("r_bus_mohm", 0.0) * 1e-3
    v_bus = c.get("v_bus", 400.0)
    p_bus_loss = r_bus * (l_req / v_bus) ** 2 if r_bus > 0.0 else 0.0
    pv_bus = c["eta_buck"] * pv_out
    net = pv_bus - (l_req + p_bus_loss)
    e_max, e_min = c["soc_max"] * ecap, floor * ecap
    ti, chem_in, chem_out, q_bd, q_bat = p_ti, 0.0, 0.0, 0.0, 0.0
    aux = c["p_aux"]      # AUDITORIA: com o BESS no piso e PV insuficiente, a carga auxiliar tambem cai (antes: resid = P_aux, energia criada do nada)
    if net >= 0.0:
        head = max(0.0, e_max - E) * 3600.0 / dt
        to_bat = min(net, head / (c["eta_ch"] * c["eta_bd"]))
        s = c["eta_bd"] * to_bat
        chem_in = c["eta_ch"] * s
        q_bd, q_bat = to_bat - s, s - chem_in
        used_bus = l_req + p_bus_loss + to_bat
    else:
        avail = max(0.0, E - e_min) * 3600.0 / dt
        deficit = -net
        dmax = avail * c["eta_dis"] * c["eta_bd"]
        if deficit > dmax:
            deficit = dmax
            p_tot = pv_bus + deficit
            if p_tot < p_bus_loss:
                p_bus_loss = p_tot
                aux, ti = 0.0, 0.0
            else:
                p_avail = p_tot - p_bus_loss
                aux = min(aux, p_avail)
                ti = max(0.0, (p_avail - aux) * chain)
        s = deficit / c["eta_bd"]
        chem_out = s / c["eta_dis"]
        q_bd, q_bat = s - deficit, chem_out - s
        used_bus = pv_bus
    used_out = used_bus / c["eta_buck"]
    q_buck = used_out - used_bus
    q_rest = c["q_aux"] * aux / c["p_aux"] + q_buck + q_bd + (q_bat if c["bat_losses_in_qrest"] else 0.0) + p_bus_loss
    resid = used_out - (q_buck + ti / chain + aux + p_bus_loss + q_bd + q_bat + chem_in - chem_out)
    return {"ti": ti, "E": E + (chem_in - chem_out) * dt / 3600.0, "q_rest": q_rest, "used_out": used_out,
            "curtail": pv_out - used_out, "resid": resid, "p_bus_loss_W": p_bus_loss,
            "aux_demanded_W": c["p_aux"], "aux_served_W": aux, "aux_shed_W": max(0.0, c["p_aux"] - aux)}


def q_rest_model(c, ecap, pv_on, p_ti, E=None, floor=None):
    """Modelo do controlador para o calor externo ao no.
    AUDITORIA (M8): propaga o estado real E do BESS e o piso soc_min quando fornecidos (fallback 0.825*ecap se E=None)."""
    e_use = 0.825 * ecap if E is None else float(E)
    fl_use = 0.0 if floor is None else float(floor)
    return bus_step(c, c["p_pv"] if pv_on else 0.0, p_ti, 60.0, e_use, ecap, fl_use)["q_rest"]


class Sensors:
    def __init__(self, cfg, seed):
        self.c = dict(cfg)
        self.rng = np.random.default_rng(10007 + int(seed))

    def read(self, tj_k, tr_k):
        c = self.c
        z = self.rng.standard_normal(2)
        tj = tj_k + c["bias_sign_tj"] * c["bias_tj"] + c["sigma_tj"] * z[0]
        tr = tr_k + c["bias_sign_rtd"] * c["bias_rtd"] + c["sigma_rtd"] * z[1]
        qm = c.get("quant_mode")
        if qm:
            x = (tj - T0K) / c["quant_step"]
            tj = (np.round(x) if qm == "round" else np.floor(x)) * c["quant_step"] + T0K
        return float(tj), float(tr)


def quad_profile(N, tr, dtip):
    xi = np.linspace(0.0, 1.0, N + 1)
    tt = tr - dtip
    return tt + (tr - tt) * (1.0 - xi) ** 2


# ---------------- preditores
class PredictorBase:
    uses_truth = False
    name = "BASE"

    def domain_distance(self, case):
        return 0.0

    def estimate(self, obs, f, qa, qr, tj0, tr0, sj, sr, grid=None):
        """Minimos quadrados ponderados de Delta_ponta no inicio da janela; o modelo direto e o proprio preditor."""
        grid = np.linspace(0.0, 15.0, 31) if grid is None else np.asarray(grid, float)
        dur = float(obs["t"][-1])
        n = len(obs["t"]) - 1
        best = None
        for d in grid:
            w = self.window(self.init_state(tj0, tr0, float(d), None), f, qa, qr, dur, dur / n)
            m = min(len(w["tj"]), n + 1)
            cost = np.sum((obs["tj"][:m] - w["tj"][:m]) ** 2) / sj ** 2 + np.sum((obs["tr"][:m] - w["tr"][:m]) ** 2) / sr ** 2
            if best is None or cost < best[0]:
                best = (cost, float(d))
        return best[1]


class RC3(PredictorBase):
    """RC de 3 nos (juncao, coletor/raiz, aleta com temperatura MEDIA de perfil parabolico). Parametros = constantes diretas do Marco 3, sem ajuste.
    G_fin = ell k delta / (L/3). Tm = T_raiz - (2/3) Delta_ponta."""

    def __init__(self, par, a_pl, method="euler", dt_cap=None):
        if method not in ("euler", "radau"):
            raise ValueError("method deve ser 'euler' ou 'radau' (recebido %r)" % (method,))
        if dt_cap is not None and not (isinstance(dt_cap, (int, float)) and not isinstance(dt_cap, bool) and math.isfinite(dt_cap) and dt_cap > 0.0):
            raise ValueError("dt_cap deve ser numero finito > 0 (recebido %r)" % (dt_cap,))
        p = _merge(par)
        alpha, eps = optics(p)
        ell = a_pl / p["L"]
        self.dt_cap = None if dt_cap is None else float(dt_cap)       # M-01 (opt-in): teto do passo do RC3 [s]; None = o passo que o controlador pedir (dt_pred = 15 s)
        self.method, self.name = method, "RC3_" + method
        self.n, self.kap, self.ts, self.a_pl = p["n_mod"], p["kappa_dab"], p["t_space"], a_pl
        self.cj, self.gj = p["n_mod"] * p["c_mod"], p["n_mod"] / p["r_int"]
        self.c0, self.cm = p["c_fluid"], p["c_area"] * a_pl
        self.gf, self.esa = 3.0 * ell * p["k"] * p["delta"] / p["L"], 2.0 * eps * SIGMA * a_pl

    def init_state(self, tj, tr, dtip, y):
        return np.array([tj, tr, tr - (2.0 / 3.0) * dtip], float)

    def dtip_of(self, s):
        return float(1.5 * (s[1] - s[2]))

    def _rhs(self, x, f, qa, qr):
        tj, t0, tm = x
        pm, pl = ia_p(f, tj - T0K)
        P = self.n * pm
        g = self.gj * (tj - t0)
        q = self.gf * (t0 - tm)
        v = np.array([(P - g) / self.cj, (g + self.kap * P + qr - q) / self.c0,
                      (q - self.esa * (tm ** 4 - self.ts ** 4) + qa * self.a_pl) / self.cm])
        return v, self.n * IA["beta"] * pl

    def _step(self, x0, h, f, qa, qr):
        x = x0.copy()
        for _ in range(30):
            fv, dP = self._rhs(x, f, qa, qr)
            J = np.eye(3) - h * np.array([
                [(dP - self.gj) / self.cj, self.gj / self.cj, 0.0],
                [(self.gj + self.kap * dP) / self.c0, (-self.gj - self.gf) / self.c0, self.gf / self.c0],
                [0.0, self.gf / self.cm, (-self.gf - 4.0 * self.esa * x[2] ** 3) / self.cm]])
            dx = np.linalg.solve(J, -(x - x0 - h * fv))
            x = x + dx
            if float(np.max(np.abs(dx))) < 1e-9:
                return x
        raise RuntimeError("RC3: Newton nao convergiu")

    def estimate(self, *args, **kw):
        """M-01: o estimador de Delta_ponta compara a janela do RC3 com as observacoes PELO INDICE (passo = duracao/n_obs, 5 s). O teto dt_cap (opt-in) mudaria o numero
        de pontos da janela e desalinharia as duas series; por isso o teto fica desligado so durante a estimativa. Sem dt_cap nada muda."""
        cap, self.dt_cap = self.dt_cap, None
        try:
            return super().estimate(*args, **kw)
        finally:
            self.dt_cap = cap

    def window(self, state, f, qa, qr, dur, dt_max):
        x0 = np.array(state, float)
        dt_use = dt_max if self.dt_cap is None else min(dt_max, self.dt_cap)      # M-01 (opt-in): sem dt_cap, dt_use = dt_max (padrao anterior)
        n = ceil_div(dur, dt_use)
        if self.method == "radau":
            from scipy.integrate import solve_ivp
            sol = solve_ivp(lambda t, x: self._rhs(x, f, qa, qr)[0], (0.0, dur), x0, method="Radau",
                            t_eval=np.linspace(0.0, dur, n + 1), rtol=1e-8, atol=1e-6)
            if not sol.success or sol.y.shape[1] != n + 1:
                raise RuntimeError("RC3: Newton nao convergiu (Radau: %s)" % sol.message)
            Y = sol.y.T
        else:
            h, x, xs = dur / n, x0, [x0]
            for _ in range(n):
                x = self._step(x, h, f, qa, qr)
                xs.append(x)
            Y = np.array(xs)
        return {"tj": Y[:, 0], "tr": Y[:, 1], "end": Y[-1].copy()}


class SolverPred(PredictorBase):
    """Oraculo: o proprio solver do Marco 3 (N = 40) com passo dt_max; recebe o estado COMPLETO da planta."""
    uses_truth = True
    name = "SOLVER"

    def __init__(self, par, a_pl, n_nodes=40):
        p = dict(par)
        p["n_nodes"] = n_nodes
        self.pl = Plant(a_pl, p, static_drive(1000.0, 0.0, 0.0))
        self.N = self.pl.N

    def init_state(self, tj, tr, dtip, y):
        if y is not None:
            return np.array(y, float)
        return np.concatenate(([tj], quad_profile(self.N, tr, dtip)))

    def dtip_of(self, y):
        return float(y[1] - y[-1])

    def window(self, state, f, qa, qr, dur, dt_max):
        self.pl.drive = static_drive(f, qa, qr)
        n = ceil_div(dur, dt_max)
        h = dur / n
        y = np.array(state, float)
        tj, tr = [y[0]], [y[1]]
        for k in range(n):
            ta, tb = k * h, (k + 1) * h
            if k == 0:
                y, _ = self.pl.step(y, ta, 0.5 * (ta + tb), 1.0)
                y, _ = self.pl.step(y, 0.5 * (ta + tb), tb, 1.0)
            else:
                y, _ = self.pl.step(y, ta, tb, 0.5)
            tj.append(y[0])
            tr.append(y[1])
        return {"tj": np.array(tj), "tr": np.array(tr), "end": y}


class PINNPred(PredictorBase):
    """PINN v2 (modelo_pinn.py) como preditor.
    Auditoria 22/11/2026: os nomes da API de modelo_pinn usados abaixo (load, W_S, predict_state, estimate_dtip, RNG_, DJR) foram conferidos contra o arquivo
    (assinaturas e ordem PNAMES compativeis). Execucao com torch continua dependendo de test_marco5.py::test_pinn_api_presente na maquina do autor.
    Estado = (T_j, T_raiz, Delta_ponta)."""
    name = "PINN"

    def __init__(self, ckpt, verify=True, verificar=False):
        import torch
        import modelo_pinn
        self.torch, self.mp = torch, modelo_pinn
        if verify:
            verify_checkpoint(ckpt)
        # M-07 (opt-in): verificar=True confere planta_sha256, a_pl e w_s do checkpoint (modelo_pinn.load revisado no Modulo #8). Padrao: load(ckpt) como antes.
        self.model = self.mp.load(ckpt, verificar=True) if verificar else self.mp.load(ckpt)
        self.W = self.mp.W_S

    def init_state(self, tj, tr, dtip, y):
        return np.array([tj, tr, min(max(dtip, 0.0), 15.0)], float)

    def dtip_of(self, s):
        return float(s[2])

    def window(self, state, f, qa, qr, dur, dt_max):
        if dur > self.W + 1e-9:
            raise ValueError("janela maior que W")
        n = min(max(ceil_div(dur, dt_max), 4), 32)
        taus = self.torch.linspace(0.0, dur / self.W, n + 1)
        case = self.torch.tensor([f, qa, qr, state[0], state[1], state[2]], dtype=self.torch.float32)
        tj, tr, tt = self.mp.predict_state(self.model, case, taus)
        tj, tr, tt = tj.numpy().astype(float), tr.numpy().astype(float), tt.numpy().astype(float)
        end = np.array([tj[-1], tr[-1], min(max(tr[-1] - tt[-1], 0.0), 15.0)])
        return {"tj": tj, "tr": tr, "end": end}

    def estimate(self, obs, f, qa, qr, tj0, tr0, sj, sr, grid=None):
        taus = np.asarray(obs["t"], float) / self.W
        return float(self.mp.estimate_dtip(self.model, (f, qa, qr, tj0, tr0), taus, obs["tj"], obs["tr"], sj, sr,
                                           np.linspace(0.0, 15.0, 61) if grid is None else grid)["dtip"])

    def domain_distance(self, case):
        """Distancia euclidiana (L2) normalizada a caixa de treino da v2 — alinhada exatamente com auditoria_marco4_robusta.box_distance_v2."""
        f, qa, qr, tj0, tr0, dtip = case
        mp = self.mp
        # M-02: caixa de treino do PROPRIO checkpoint (model.dominio). Para a v2c.pt, DOMINIOS["v2c"] aponta para os mesmos RNG_ e DJR de antes: resultado identico.
        doms = getattr(mp, "DOMINIOS", None)
        dom = doms[getattr(self.model, "dominio", "v2c")] if doms else {"RNG_": mp.RNG_, "DJR": mp.DJR}
        rng_, djr = dom["RNG_"], dom["DJR"]
        ex = [max(0.0, lo - v, v - hi) / (hi - lo) for v, (lo, hi) in
              ((f, rng_["f"]), (qa, rng_["q_abs"]), (qr, rng_["q_rest"]), (tr0, rng_["tr0"]), (dtip, rng_["dtip"]), (tj0 - tr0, djr))]
        return float(math.sqrt(sum(e * e for e in ex)))


# ---------------- controlador
class Controller:
    def __init__(self, cfg, c, p_nom, a_pl, ecap):
        self.cfg, self.c, self.p, self.a_pl, self.ecap = cfg, c, p_nom, a_pl, ecap
        self.kind = cfg.get("ctrl", "TEMS")
        self.sup = cfg.get("supervisor", self.kind in ("R", "TEMS"))
        self.floor = c["soc_min"] if self.sup else 0.0
        self.dtc, self.W = c["dt_ctrl"], c["w_s"]
        self.pred, self.fb = cfg.get("pred"), cfg.get("fallback")
        m_pred_pad = M_PRED_K_RC3 if (M_PRED_K_RC3 is not None and getattr(cfg.get("pred"), "name", "").startswith("RC3")) else M_PRED_K
        self.m_pred, self.m_sensor, self.m_total = cfg.get("m_pred", m_pred_pad), cfg.get("m_sensor", 0.0), cfg.get("m_total")
        self.boost, self.dt_pred = cfg.get("boost", False), cfg.get("dt_pred", 15.0)
        scfg = cfg.get("sensors") or sensor_cfg("ideal")
        self.sj, self.sr = max(scfg["sigma_tj"], 0.05), max(scfg["sigma_rtd"], 0.01)
        self.sun = sun_cap(c)
        n = c["n_mod"]
        self.f_s1 = (ia_f_for_power(self.sun / n, c["tj_lim_c"])[0], ia_f_for_power(18000.0 / n, c["tj_lim_c"])[0])
        self.kp, self.ki, self.r_margin = cfg.get("r_kp", 20.0), cfg.get("r_ki", 0.5), cfg.get("r_margin", 1.0)
        self.f_r, self.e_prev = c["f_max"], None
        self.win, self.f_prev_applied, self.dtip = [], None, DTIP_PRIOR
        self.pending, self.pred_err = None, []
        self.pred_err_t, self.infeasible_t = [], []
        self.infeasible_diag = []
        self.n_dec = self.n_infeasible = self.n_fallback = 0
        self.decision_ms = []
        self.fb_margem = cfg.get("fb_margem", "pinn")      # M-03 (opt-in): 'pinn' (padrao, = comportamento anterior) | 'rc3'
        if self.fb_margem not in ("pinn", "rc3"):
            raise ValueError("fb_margem deve ser 'pinn' ou 'rc3' (recebido %r)" % (self.fb_margem,))
        self.ood_d, self.m_tot_hist = [], []               # registro por decisao do TEMS (distancia OOD e margem total aplicada)

    def push(self, t, tj, tr):
        self.win.append((t, tj, tr))

    def power_cap(self, t, E):
        if not self.sup:
            return 1e12
        c, p = self.c, self.p
        if env_eclipse(t + 1e-6, p):
            tau = t % p["t_orb"]
            t_rem = max(0.5 * p["t_orb"] + 0.5 * p["t_ecl"] - tau, 1.0)
            avail = max(0.0, E - c["soc_min"] * self.ecap) * 3600.0 / t_rem
            return max(0.0, (avail * c["eta_dis"] * c["eta_bd"] - c["p_aux"]) * c["eta_dab"] * c["eta_pol"])
        return self.sun

    def decide(self, t, y_true, E, f_prev, f_dem, is_ctrl):
        c, n = self.c, self.c["n_mod"]
        if self.kind == "S0":
            return c["f_max"]
        if self.kind == "S1":
            return self.f_s1[1] if env_eclipse(t + 1e-6, self.p) else self.f_s1[0]
        if not is_ctrl:
            return f_prev
        t0 = _now()
        tj_k, tr_k = self.win[-1][1], self.win[-1][2]
        tj_c = tj_k - T0K
        if self.pending is not None:
            self.pred_err.append(self.pending - float(y_true[0]))   # > 0: superestimou T_j (lado seguro); < 0: subestimou
            self.pred_err_t.append(float(t))
            self.pending = None
        cap = self.power_cap(t, E)
        f_cap = ia_f_for_power(cap / n, tj_c)[0] if cap < 1e11 else c["f_max"]
        f_hi = float(max(c["f_min"], min(c["f_max"], f_dem, f_cap)))
        if self.kind == "R":
            e = (c["tj_lim_c"] - self.r_margin) - tj_c
            df = self.ki * self.dtc * e + (self.kp * (e - self.e_prev) if self.e_prev is not None else 0.0)
            f = float(min(max(self.f_r + df, c["f_min"]), f_hi))
            self.f_r, self.e_prev = f, e
        else:
            f = self.tems(t, y_true, E, f_hi, tj_k, tr_k)
        self.n_dec += 1
        self.f_prev_applied = min(f, f_dem)
        self.win = [self.win[-1]]
        self.decision_ms.append((_now() - t0) * 1e3)
        return f

    def estimate_now(self, pr, t, E=None):
        c = self.c
        if pr.uses_truth or self.f_prev_applied is None or len(self.win) < 3:
            return self.dtip
        t0w, tj0, tr0 = self.win[0]
        if orbit_break_times(self.p, t0w, t):
            return self.dtip
        obs = {"t": np.array([s[0] - t0w for s in self.win]), "tj": np.array([s[1] for s in self.win]), "tr": np.array([s[2] for s in self.win])}
        tm = 0.5 * (t0w + t)
        qa = env_q_abs(tm, self.p)
        qr = q_rest_model(c, self.ecap, not env_eclipse(tm, self.p), c["n_mod"] * ia_p(self.f_prev_applied, tj0 - T0K)[0], E=E, floor=c["soc_min"])
        d0 = pr.estimate(obs, self.f_prev_applied, qa, qr, tj0, tr0, self.sj, self.sr)
        w = pr.window(pr.init_state(tj0, tr0, d0, None), self.f_prev_applied, qa, qr, t - t0w, (t - t0w) / (len(obs["t"]) - 1))
        self.dtip = float(min(max(pr.dtip_of(w["end"]), DTIP_RANGE[0]), DTIP_RANGE[1]))
        return self.dtip

    def horizon(self, pr, state, t0, f1, f2, tj_c, E=None):
        c, p, W = self.c, self.p, self.W
        d1 = min(self.dtc, W)
        cuts = sorted(set([t0, t0 + W, t0 + d1] + orbit_break_times(p, t0, t0 + W)))
        peak, tjn = float(state[0]), None
        e_cur = E
        for a, b in zip(cuts[:-1], cuts[1:]):
            if b - a < 1e-6:
                continue
            f = f1 if a < t0 + d1 - 1e-6 else f2
            tm = 0.5 * (a + b)
            pv_on = not env_eclipse(tm, p)
            p_ti = c["n_mod"] * ia_p(f, tj_c)[0]
            if e_cur is not None:
                bs = bus_step(c, c["p_pv"] if pv_on else 0.0, p_ti, b - a, e_cur, self.ecap, c["soc_min"])
                qr, e_cur = bs["q_rest"], bs["E"]
            else:
                qr = q_rest_model(c, self.ecap, pv_on, p_ti)
            w = pr.window(state, f, env_q_abs(tm, p), qr, b - a, self.dt_pred)
            peak = max(peak, float(np.max(w["tj"])))
            state = w["end"]
            if abs(b - (t0 + d1)) < 1e-6:
                tjn = float(w["tj"][-1])
        return peak, tjn

    def tems(self, t, y_true, E, f_hi, tj_k, tr_k):
        c, pr = self.c, self.pred
        f_lo, tj_c = c["f_min"], tj_k - T0K
        if f_hi <= f_lo + 1e-9:
            return f_lo
        dtip = self.estimate_now(pr, t, E=E)
        tm = t + 0.5 * self.dtc
        qa = env_q_abs(tm, self.p)
        qr = q_rest_model(c, self.ecap, not env_eclipse(tm, self.p), c["n_mod"] * ia_p(f_hi, tj_c)[0], E=E, floor=c["soc_min"])
        d = pr.domain_distance((f_hi, qa, qr, tj_k, tr_k, dtip))
        self.ood_d.append(float(d))                    # registro (chave nova no JSON): distancia a caixa de treino em cada decisao
        m_pred = self.m_pred
        if d > OOD_CORTES[1] and self.fb is not None:
            pr = self.fb
            self.n_fallback += 1
            dtip = self.estimate_now(pr, t, E=E)
            if M_PRED_K_RC3 is not None:
                # M-03. PADRAO (fb_margem='pinn'): m_pred = max(m_pred, M_PRED_K_RC3). Para o TEMS_PINN isso e a margem da PINN (1,09 K), conservadora;
                # o comentario anterior dizia 'usa a margem do RC3', o que o codigo NAO faz. Opt-in (fb_margem='rc3'): usa M_PRED_K_RC3 (0,33 K).
                m_pred = M_PRED_K_RC3 if self.fb_margem == "rc3" else max(m_pred, M_PRED_K_RC3)
        elif d > OOD_CORTES[0]:
            m_pred += M_OOD_MAX_K * min(1.0, (d - OOD_CORTES[0]) / (OOD_CORTES[1] - OOD_CORTES[0]))   # M-04: SOMA ate M_OOD_MAX_K (em d = 0,35: M_PRED_K + M_OOD_MAX_K)
        state = pr.init_state(tj_k, tr_k, dtip, y_true)
        m_tot = self.m_total if self.m_total is not None else m_pred + self.m_sensor
        self.m_tot_hist.append(float(m_tot))
        limit = T0K + c["tj_lim_c"] - m_tot

        def hp(f1, f2):
            return self.horizon(pr, state, t, f1, f2, tj_c, E=E)
        pk_lo = hp(f_lo, f_lo)[0]
        if pk_lo > limit:
            self.n_infeasible += 1
            self.infeasible_t.append(float(t))
            self.infeasible_diag.append({"t_s": float(t), "tau_orbita_s": float(t % self.p["t_orb"]), "tj_medido_C": float(tj_c), "tj_real_C": float(y_true[0] - T0K),
                                         "tr_medido_C": float(tr_k - T0K), "dtip_est_K": float(dtip), "pico_previsto_fmin_C": float(pk_lo - T0K), "limite_C": float(limit - T0K),
                                         "m_total_K": float(m_tot), "f_hi_MHz": float(f_hi), "dist_dominio": float(d), "preditor": pr.name})
            return f_lo
        f1 = bisect_max(lambda f: hp(f, f)[0] <= limit, f_lo, f_hi)
        if self.boost and f1 < f_hi:
            best = (f1 * self.dtc + f1 * (self.W - self.dtc), f1)
            for fc in np.linspace(f1, f_hi, 4)[1:]:
                if hp(fc, f_lo)[0] > limit:
                    continue
                f2c = bisect_max(lambda f: hp(fc, f)[0] <= limit, f_lo, f_hi, 5)
                if fc * self.dtc + f2c * (self.W - self.dtc) > best[0]:
                    best = (fc * self.dtc + f2c * (self.W - self.dtc), fc)
            f1 = best[1]
        self.pending = hp(f1, f1)[1]
        return float(f1)


# ---------------- malha fechada
def advance(pl, y, ta, tb, d, theta, first):
    pl.drive = static_drive(d["f"], d["q_abs"], d["q_rest"], 1.0)
    subs = [(ta, 0.5 * (ta + tb), 1.0), (0.5 * (ta + tb), tb, 1.0)] if first else [(ta, tb, theta)]
    res = fabs = 0.0
    its = 0
    for sa, sb, th in subs:
        y1, it = pl.step(y, sa, sb, th)
        qi0, qo0, _ = pl._flows(y, sa + 1e-7)
        qi1, qo1, _ = pl._flows(y1, sb - 1e-7)
        flow = (sb - sa) * (th * (qi1 - qo1) + (1.0 - th) * (qi0 - qo0))
        res += (pl._stored(y1) - pl._stored(y)) - flow
        fabs += abs(flow)
        y, its = y1, its + it
    return y, res, fabs, its


def run_closed_loop(cfg):
    c = cfg.get("contrato", PROJETO_1P0)
    par_true, par_nom = plant_par(c, cfg.get("plant_par")), plant_par(c)
    p_true, p_nom = _merge(par_true), _merge(par_nom)
    a_pl = cfg.get("a_pl", A_PL_PROJETO)
    n, dt, dtc, T = c["n_mod"], c["dt_sim"], c["dt_ctrl"], p_true["t_orb"]
    t_end = float(cfg.get("t_end", cfg.get("n_orb", 3) * T))
    s_bess, ecap = battery_for(c)
    pl = Plant(a_pl, par_true, static_drive(c["f_max"], 0.0, 0.0))
    y = np.array(cfg["y0"], float) if cfg.get("y0") is not None else np.concatenate(([320.0], np.full(pl.N + 1, 300.0)))
    soc0 = cfg.get("soc0", c["soc_max"])
    E = soc0 * ecap
    sens = Sensors(cfg.get("sensors") or sensor_cfg("ideal"), cfg.get("seed", 0))
    ctrl = Controller(cfg, c, p_nom, a_pl, ecap)
    dem = cfg.get("demand")
    ev = [0.0, t_end]
    ev += [x for x in np.arange(0.0, t_end, dtc)]
    ev += [b for b in orbit_breaks(p_true, int(t_end / T) + 2) if b < t_end]
    ev += [x for x in cfg.get("event_times", ()) if 0.0 < x < t_end]
    # FASE 4: adicionar instantes dos eventos de falha
    for fev in cfg.get("fault_events", ()):
        if fev.get("ativo", True):
            ev_t0 = fev["t_ini"]
            ev_t1 = ev_t0 + fev.get("rampa", 0.0)
            ev_t2 = ev_t0 + fev.get("dur", 0.0)
            for et in (ev_t0, ev_t1, ev_t2):
                if 0.0 < et < t_end:
                    ev.append(et)
    ev = sorted(set(round(float(x), 6) for x in ev))
    ctrl.push(0.0, *sens.read(y[0], y[1]))
    rec = {k: [] for k in ("t", "h", "tj", "tr", "tt", "soc", "f", "p_ti", "pv_used", "shed", "aux_shed")}
    f_cmd, max_res, sum_abs, steps = c["f_max"], 0.0, 0.0, 0
    bres = 0.0
    p_bus_loss_max = 0.0
    v_cell_min, v_cell_max = float("inf"), float("-inf")
    has_ocv = c.get("ocv_profile") is not None
    dyn_bus = c.get("bus_model", "static") == "dynamic"
    v_bus_cur = float(c.get("V_bus_ref_V", 400.0))
    i_L_cur = 0.0
    v_bus_min, v_bus_max = v_bus_cur, v_bus_cur
    mb_min_dB = float("inf")
    use_const = bool(c.get("use_constellation", False))
    oisl_net = None
    alpha_hist = []
    if use_const:
        from modelo_constelacao import OISLNetwork, offload_decision
        oisl_net = OISLNetwork()
    if dyn_bus:
        from modelo_barramento import bus_step_dynamic
    for a, b in zip(ev[:-1], ev[1:]):
        is_ctrl = abs(a / dtc - round(a / dtc)) < 1e-9
        f_dem = float(dem(a + 1e-6)) if dem else c["f_max"]
        f_cmd = ctrl.decide(a, y, E, f_cmd, f_dem, is_ctrl)
        ns = ceil_div(b - a, dt)
        h = (b - a) / ns
        for i in range(ns):
            ta, tb = a + i * h, a + (i + 1) * h
            tm = 0.5 * (ta + tb)
            c_t, bess_t, sensor_t, est_t = apply_fault_events(tm, c, cfg, bess=s_bess, p_true=p_true)
            c_step = c_t if c_t is not None else c
            if dyn_bus:
                c_step = dict(c_step, v_bus=v_bus_cur)
            p_step = p_true
            if c_t is not None:
                p_over = {_PLANT_KEY_MAP[k]: c_t[k] for k in _PLANT_KEY_MAP if k in c_t}
                if p_over:
                    p_step = dict(p_true, **p_over)
            f_dem = float(dem(tm)) if dem else c_step["f_max"]
            ecl = env_eclipse(tm, p_step)
            tjc = y[0] - T0K
            alpha_local = 1.0
            if use_const:
                od = offload_decision({"soc": E / ecap, "tj_c": tjc, "in_eclipse": ecl}, oisl_net.nodes, c_step["w_s"], tm, T, p_step["t_ecl"])
                alpha_local = od["alpha_local"]
                alpha_hist.append(alpha_local)
            f_set = float(min(max(min(f_cmd, f_dem), c_step["f_min"]), c_step["f_max"]))
            p_req = alpha_local * n * ia_p(f_set, tjc)[0]
            bs = bus_step(c_step, 0.0 if ecl else c_step["p_pv"], p_req, h, E, ecap, ctrl.floor)
            if dyn_bus:
                p_bess_net = (E - bs["E"]) * 3600.0 / max(h, 1e-9)
                dyn = bus_step_dynamic(
                    v_bus_cur, i_L_cur, bs["used_out"] * c_step["eta_buck"], p_bess_net,
                    bs["ti"] / (c_step["eta_dab"] * c_step["eta_pol"]), bs["aux_served_W"], h,
                    C_bus_F=c_step.get("C_bus_F", 5e-3), L_H=c_step.get("L_H", 1e-4),
                    R_bus_ohm=c_step.get("r_bus_mohm", 10.0) * 1e-3, V_bus_ref=c_step.get("V_bus_ref_V", 400.0),
                    converter_mode=c_step.get("converter_mode", "regulated"),
                    margin_req_dB=c_step.get("middlebrook_margin_dB", 6.0),
                )
                v_bus_cur, i_L_cur = dyn["v_bus"], dyn["i_L"]
                v_bus_min = min(v_bus_min, v_bus_cur)
                v_bus_max = max(v_bus_max, v_bus_cur)
                mb_min_dB = min(mb_min_dB, dyn["middlebrook_margin_dB"])
            bres = max(bres, abs(bs["resid"]))
            p_bus_loss_max = max(p_bus_loss_max, bs["p_bus_loss_W"])
            f_eff = f_set if bs["ti"] >= p_req - 1e-6 else float(ia_f_for_power(bs["ti"] / n, tjc)[0])
            d = {"f": f_eff, "q_abs": env_q_abs(tm, p_step), "q_rest": bs["q_rest"]}
            y, res, fabs, its = advance(pl, y, ta, tb, d, 0.5, i == 0)
            E = bs["E"]
            if has_ocv or (est_t is not None and "ocv_profile" in est_t):
                ocv_p = est_t["ocv_profile"] if (est_t and "ocv_profile" in est_t) else c_step.get("ocv_profile")
                _, r_fac = resolve_life_profile(c_step) if "r_int_factor" in c_step else (c_step["fade"], 1.0)
                r_eff = c_step.get("r_int_mohm", 0.0) * r_fac
                _, v_term = cell_voltage_limits(E, ecap, ocv_p, i_cell=0.0, r_int_mohm=r_eff)
                v_cell_min = min(v_cell_min, v_term)
                v_cell_max = max(v_cell_max, v_term)
            max_res, sum_abs, steps = max(max_res, abs(res)), sum_abs + fabs, steps + 1
            tj_m, tr_m = sens.read(y[0], y[1])
            if sensor_t is not None:
                if "vies_tj" in sensor_t:
                    tj_m += sensor_t["vies_tj"]
                if "vies_tr" in sensor_t:
                    tr_m += sensor_t["vies_tr"]
                if "stuck_tj" in sensor_t:
                    tj_m = sensor_t["stuck_tj"]
            ctrl.push(tb, tj_m, tr_m)
            for k, v in (("t", tb), ("h", h), ("tj", y[0]), ("tr", y[1]), ("tt", y[-1]), ("soc", E / ecap), ("f", f_eff), ("p_ti", bs["ti"]),
                         ("pv_used", bs["used_out"]), ("shed", max(0.0, p_req - bs["ti"])), ("aux_shed", bs["aux_shed_W"])):
                rec[k].append(float(v))
    out = summarize(c, rec, ecap, T, t_end, ctrl, soc0, max_res, sum_abs / max(steps, 1))
    out["n_cells"], out["ecap_Wh"], out["bus_resid_W"] = s_bess["n_cells"], ecap, bres
    out["p_bus_loss_max_W"] = p_bus_loss_max
    if v_cell_min <= v_cell_max:
        out["V_cell_min"], out["V_cell_max"] = v_cell_min, v_cell_max
    if dyn_bus:
        out["v_bus_min"], out["v_bus_max"] = v_bus_min, v_bus_max
        out["middlebrook_margin_min_dB"] = mb_min_dB
    if use_const and alpha_hist:
        out["alpha_local_mean"] = float(np.mean(alpha_hist))
    if cfg.get("series"):
        out["series"] = rec
    return out


def summarize(c, rec, ecap, T, t_end, ctrl, soc0, max_res, mean_flow):
    t, h = np.array(rec["t"]), np.array(rec["h"])
    tj, soc, f = np.array(rec["tj"]) - T0K, np.array(rec["soc"]), np.array(rec["f"])
    last = t > t_end - T + _TB if t_end >= T else np.ones_like(t, bool)
    i0 = int(np.argmax(last))
    s0 = soc[i0 - 1] if i0 > 0 else soc0
    lim = c["tj_lim_c"]
    ti_wh = float(np.sum(np.array(rec["p_ti"])[last] * h[last]) / 3600.0)
    pv_wh = float(np.sum(np.array(rec["pv_used"])[last] * h[last]) / 3600.0)
    de = float((soc[-1] - s0) * ecap)
    pe = np.array(ctrl.pred_err) if ctrl.pred_err else None    # AUDITORIA: sem preditor (S0/S1/R) o erro e None, nao 0 K
    pet = np.array(ctrl.pred_err_t) if ctrl.pred_err_t else np.zeros(0)
    pe_ult = pe[pet > t_end - T + _TB] if (len(pet) and len(pet) == len(ctrl.pred_err)) else np.zeros(0)   # erro de predicao so na ULTIMA orbita (fora do transitorio de partida)
    def janela(k):
        """PUE e variacao de energia do BESS nas k ultimas orbitas. Exige t_end >= (k+1) T: a janela precisa deixar >= 1 orbita de aquecimento ANTES dela,
        senao o transitorio de partida (SoC 0,95 -> ~0,84) entra na conta e o criterio nao mede regime."""
        if t_end < (k + 1) * T - 1e-6:
            return None, None, None
        m = t > t_end - k * T + _TB
        j0 = int(np.argmax(m))
        sa = soc[j0 - 1] if j0 > 0 else soc0
        ti = float(np.sum(np.array(rec["p_ti"])[m] * h[m]) / 3600.0)
        pv = float(np.sum(np.array(rec["pv_used"])[m] * h[m]) / 3600.0)
        d = float((soc[-1] - sa) * ecap)
        return (pv / ti if ti > 0 else None), d, (abs(d) / ti if ti > 0 else None)
    pue3, de3, rel3 = janela(3)
    rel1 = abs(de) / ti_wh if ti_wh > 0 else None
    return {"tj_max_C": float(tj.max()), "tj_max_last_C": float(tj[last].max()), "t_above_80_s": float(np.sum(h[tj > lim])), "t_above_85_s": float(np.sum(h[tj > 85.0])),
            "viol_int_Ks": float(np.sum(np.maximum(tj - lim, 0.0) * h)),
            "soc_min": float(soc.min()), "soc_max": float(soc.max()), "soc_min_last": float(soc[last].min()),
            "t_soc_below_min_s": float(np.sum(h[soc < c["soc_min"] - 1e-6])), "shed_Wh": float(np.sum(np.array(rec["shed"]) * h) / 3600.0),
            "aux_shed_Wh": float(np.sum(np.array(rec.get("aux_shed", 0.0)) * h) / 3600.0),
            "tops_frac_mean": float(np.sum(f * h) / np.sum(h) / c["f_max"]), "tops_frac_last": float(np.sum(f[last] * h[last]) / np.sum(h[last]) / c["f_max"]),
            "pue_last": (pv_wh / ti_wh) if ti_wh > 0 else None, "dE_bess_last_Wh": de, "pue_periodico": bool(ti_wh > 0 and abs(de) / ti_wh < 1e-3),   # mesma definicao de LIM_PUE (|dE|/E_TI), antes era |dE|/ecap
            "energy_resid_rel": float(max_res / max(mean_flow, 1e-300)), "pred_err_rms_K": (float(np.sqrt(np.mean(pe ** 2))) if pe is not None else None), "pred_err_max_K": (float(np.max(np.abs(pe))) if pe is not None else None),
            "pred_err_min_signed_K": (float(np.min(pe)) if pe is not None else None), "pred_err_max_signed_K": (float(np.max(pe)) if pe is not None else None),
            "pred_err_rms_last_K": (float(np.sqrt(np.mean(pe_ult ** 2))) if len(pe_ult) else None), "pred_err_min_last_K": (float(pe_ult.min()) if len(pe_ult) else None),
            "pred_err_t_worst_s": (float(ctrl.pred_err_t[int(np.argmax(np.abs(pe)))]) if (ctrl.pred_err_t and pe is not None) else None), "infeasible_t_s": list(ctrl.infeasible_t), "infeasible_diag": list(ctrl.infeasible_diag),
            "dE_over_ti_last": rel1, "pue_last3": pue3, "dE_bess_last3_Wh": de3, "dE_over_ti_last3": rel3,
            "n_dec": ctrl.n_dec, "n_infeasible": ctrl.n_infeasible, "n_fallback": ctrl.n_fallback,
            "decision_ms_mean": float(np.mean(ctrl.decision_ms)) if ctrl.decision_ms else 0.0,
            "decision_ms_p99": float(np.percentile(ctrl.decision_ms, 99)) if ctrl.decision_ms else 0.0,
            "f_min_MHz": float(f.min()), "f_max_MHz": float(f.max()),
            # chaves NOVAS (Modulo #10): distancia a caixa de treino e margem total aplicada em cada decisao do TEMS (None se o controlador nao decide por margem)
            "ood_dist_max": (float(max(ctrl.ood_d)) if ctrl.ood_d else None), "ood_dist_media": (float(np.mean(ctrl.ood_d)) if ctrl.ood_d else None),
            "n_dec_ood_gt_015": (int(sum(1 for x in ctrl.ood_d if x > OOD_CORTES[0])) if ctrl.ood_d else None),
            "n_dec_ood_gt_035": (int(sum(1 for x in ctrl.ood_d if x > OOD_CORTES[1])) if ctrl.ood_d else None),
            "m_total_K_max": (float(max(ctrl.m_tot_hist)) if ctrl.m_tot_hist else None), "m_total_K_media": (float(np.mean(ctrl.m_tot_hist)) if ctrl.m_tot_hist else None)}


def make_pred(kind, c, extra_true, a_pl, ckpt=None, rc3_metodo=None, rc3_dt=None, verificar=False):
    """rc3_metodo / rc3_dt (M-01, opt-in): valem para kind 'RC3' (Euler por padrao); 'RC3R' continua Radau. verificar (M-07, opt-in): PINN com load(verificar=True)."""
    par_nom, par_true = plant_par(c), plant_par(c, extra_true)
    if kind == "RC3":
        return RC3(par_nom, a_pl, rc3_metodo or "euler", rc3_dt)
    if kind == "RC3R":
        return RC3(par_nom, a_pl, "radau", rc3_dt)
    if kind == "SOLVER":
        return SolverPred(par_true, a_pl)
    if kind == "PINN":
        if ckpt is None:
            raise ValueError("preditor PINN exige --ckpt (checkpoint com hash travado no contrato)")
        return PINNPred(ckpt, verificar=verificar)
    raise ValueError("preditor desconhecido: %s" % kind)


CONTROLADORES = {"S0": ("S0", None), "S1": ("S1", None), "R": ("R", None), "R_SINT": ("R", None), "TEMS_PINN": ("TEMS", "PINN"), "TEMS_RC3": ("TEMS", "RC3"),
                 "TEMS_RC3R": ("TEMS", "RC3R"), "TEMS_SOLVER": ("TEMS", "SOLVER")}


def f_for_ti(c, p_ti, tj_c=80.0):
    return float(ia_f_for_power(p_ti / c["n_mod"], tj_c)[0])


def make_demand(c, seed, t_end, per_orbit=4):
    rng = np.random.default_rng(1000 + int(seed))
    starts = np.sort(rng.uniform(0.0, max(t_end - 400.0, 1.0), size=max(1, int(per_orbit * t_end / T_ORB))))
    f_hi, f_lo = c["f_max"], f_for_ti(c, 20000.0)
    evs = [float(s) for s in starts] + [float(s) + 300.0 for s in starts]
    return (lambda t: f_hi if any(s <= t < s + 300.0 for s in starts) else f_lo), evs


PERTURBACOES = {"r_int_alto": {"r_int": 0.12}, "r_int_muito_alto": {"r_int": 0.16}, "c_mod_menos30": {"c_mod": 350.0}, "c_mod_mais30": {"c_mod": 650.0},
                "eps_baixo": {"alpha": 0.36, "eps": 0.80}, "combinada": {"r_int": 0.12, "c_mod": 650.0, "alpha": 0.36, "eps": 0.80}}   # niveis [HIPOTESE DECLARADA]


def scenario_cfg(nome, seed, c, n_orb, sensor="ideal", burst_per_orbit=4, **sens_over):
    t_end = n_orb * T_ORB
    cfg = {"contrato": c, "n_orb": n_orb, "seed": seed, "sensors": sensor_cfg(sensor, **sens_over), "m_sensor": SENSOR_MARGEM_K[sensor]}
    if nome == "burst":
        cfg["demand"], cfg["event_times"] = make_demand(c, seed, t_end, burst_per_orbit)
    elif nome in PERTURBACOES:
        cfg["plant_par"] = PERTURBACOES[nome]
    elif nome == "ood":
        cfg["y0"] = np.concatenate(([345.0], np.full(41, 290.0)))
    elif nome != "nominal":
        raise ValueError("cenario desconhecido: %s" % nome)
    return cfg


def run_scenario(nome, ctrl_label, seed, c=PROJETO_1P0, n_orb=3, sensor="ideal", ckpt=None, m_total=None, blocks_boost=False, cfg_over=None, burst_per_orbit=4, series=False,
                 fb_margem="pinn", rc3_metodo=None, rc3_dt=None, verificar_pinn=False, **sens_over):
    """cfg_over: sobrescreve chaves do cfg (ex.: {"r_kp":..., "r_ki":..., "r_margin":...} para o reativo).
    Opcoes do Modulo #10 (todas opt-in; o padrao reproduz o comportamento anterior): fb_margem ('pinn'|'rc3', M-03), rc3_metodo ('euler'|'radau') e rc3_dt (passo maximo do RC3 em s, M-01),
    verificar_pinn (load(verificar=True), M-07)."""
    cfg = scenario_cfg(nome, seed, c, n_orb, sensor, burst_per_orbit=burst_per_orbit, **sens_over)
    if series:
        cfg["series"] = True
    kind, pk = CONTROLADORES[ctrl_label]
    cfg["ctrl"], cfg["boost"], cfg["m_total"] = kind, blocks_boost, m_total
    cfg["fb_margem"] = fb_margem
    if cfg_over:
        cfg.update(cfg_over)
    if pk:
        cfg["pred"] = make_pred(pk, c, cfg.get("plant_par") if pk == "SOLVER" else None, cfg.get("a_pl", A_PL_PROJETO), ckpt, rc3_metodo, rc3_dt, verificar_pinn)
        if pk == "PINN":
            cfg["fallback"] = make_pred("RC3", c, None, A_PL_PROJETO, None, rc3_metodo, rc3_dt)
    return run_closed_loop(cfg)


def ultima_orbita(s, t_end):
    """Series da ULTIMA orbita (para as figuras do Capitulo 4): t_s, tj_C, tr_C, f_MHz, soc."""
    t = np.array(s["t"])
    m = t > t_end - T_ORB + 1e-9
    return {"t_s": t[m].tolist(), "tj_C": (np.array(s["tj"])[m] - T0K).tolist(), "tr_C": (np.array(s["tr"])[m] - T0K).tolist(),
            "f_MHz": np.array(s["f"])[m].tolist(), "soc": np.array(s["soc"])[m].tolist()}


def chave_sintonia(sensor, quant="none"):
    """Chave da sintonia do reativo: o R e sintonizado POR (sensor, quantizacao), porque a margem otima depende de ambos."""
    return "%s|%s" % (sensor, quant)


def carrega_sintonia(path, seeds_teste, sensor, quant="none"):
    """Le o JSON da sintonia do reativo e valida (ver valida_sintonia)."""
    with open(path, encoding="utf-8") as fh:
        t = json.load(fh)
    return valida_sintonia(t, path, seeds_teste, sensor, quant)


def valida_sintonia(t, path, seeds_teste, sensor, quant="none"):
    """RECUSA: contrato diferente, (sensor, quant) ausente/inviavel, ou sementes de teste que coincidam com as de calibracao."""
    if t.get("contrato_sha256") != contract_hash(PROJETO_1P0):
        raise RuntimeError("sintonia do R feita com outro contrato (hash diferente): refazer sintonia_reativo.py")
    comum = set(int(s) for s in seeds_teste) & set(int(s) for s in t["seeds_cal"])
    if comum:
        raise RuntimeError("sementes de teste coincidem com as de calibracao do R: %s" % sorted(comum))
    norb_s = t.get("norb") if t.get("norb") is not None else (t.get("proveniencia") or {}).get("norb")
    if norb_s is not None and int(norb_s) < 4:
        raise RuntimeError("S-01: sintonia do R feita com norb=%s (< 4 orbitas): refazer sintonia_reativo.py" % (norb_s,))
    import os as _os
    if _os.environ.get("M5_STRICT_SINTONIA_NORB") == "1" and (norb_s is None or int(norb_s) < 6):
        raise RuntimeError("S-01 (estrito): sintonia do R exige norb >= 6 (recebido %r)" % (norb_s,))
    k = chave_sintonia(sensor, quant)
    s = t.get("sensores", {}).get(k)
    if s is None or not s.get("viavel"):
        raise RuntimeError("sem sintonia viavel do R para '%s' em %s" % (k, path))
    return {"r_kp": s["kp"], "r_ki": s["ki"], "r_margin": s["margem"]}


def verifica_consistencia_tems(contrato=None, mt=None, mp=None, cp=None, rtol=1e-12):
    """Confere as constantes que este controlador usa contra o contrato, modelo_termico, modelo_pinn e contrato_parametros. Lista vazia = consistente.
    contrato: dict (ex.: PROJETO_1P0); mt/mp/cp: modulos (ou objetos com os mesmos atributos). Cada argumento None pula a sua parte."""
    div = []

    def cmp(nome, a, b, onde):
        if not math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=0.0):
            div.append("%s: marco5_tems=%r != %s=%r" % (nome, a, onde, b))
    chaves = ("n_mod", "eta_dab", "eta_pol", "eta_buck", "eta_bd", "p_aux", "eta_ch", "eta_dis", "fade", "n_ser", "e_cell", "soc_min", "soc_max", "p_pv", "q_aux",
              "bat_losses_in_qrest", "dt_ctrl", "dt_sim", "w_s", "f_min", "f_max", "tj_lim_c")
    if contrato is not None:
        faltam = [k for k in chaves if k not in contrato]
        if faltam:
            div.append("contrato sem as chaves usadas pelo controlador: %s" % faltam)
        else:
            if abs(contrato["dt_ctrl"] / contrato["dt_sim"] - round(contrato["dt_ctrl"] / contrato["dt_sim"])) > 1e-9:
                div.append("dt_ctrl=%r nao e multiplo de dt_sim=%r" % (contrato["dt_ctrl"], contrato["dt_sim"]))
            if abs(contrato["w_s"] / contrato["dt_ctrl"] - round(contrato["w_s"] / contrato["dt_ctrl"])) > 1e-9:
                div.append("w_s=%r nao e multiplo de dt_ctrl=%r" % (contrato["w_s"], contrato["dt_ctrl"]))
            if mt is not None:
                par = plant_par(contrato)
                pm = getattr(mt, "PAR", None)
                if pm is None:
                    div.append("modelo_termico.PAR ausente")
                else:
                    cmp("kappa_dab(contrato)", par["kappa_dab"], pm["kappa_dab"], "modelo_termico.PAR['kappa_dab']")   # so vale com eta_pol = 1
                    cmp("n_mod", contrato["n_mod"], pm["n_mod"], "modelo_termico.PAR")
                ia = getattr(mt, "IA", None)
                if ia is None:
                    div.append("modelo_termico.IA ausente")
                else:
                    cmp("f_min", contrato["f_min"], ia["f_min"], "modelo_termico.IA")
                    cmp("f_max", contrato["f_max"], ia["f_nom"], "modelo_termico.IA")
    if not (OOD_CORTES[0] < OOD_CORTES[1]):
        div.append("OOD_CORTES deve ser crescente: %r" % (tuple(OOD_CORTES),))
    if not (M_PRED_K > 0.0 and M_OOD_MAX_K >= 0.0 and (M_PRED_K_RC3 is None or M_PRED_K_RC3 > 0.0)):
        div.append("margens invalidas: M_PRED_K=%r, M_PRED_K_RC3=%r, M_OOD_MAX_K=%r" % (M_PRED_K, M_PRED_K_RC3, M_OOD_MAX_K))
    if mp is not None:
        cmp("A_PL_PROJETO", A_PL_PROJETO, getattr(mp, "A_PL", float("nan")), "modelo_pinn.A_PL")
        if contrato is not None and "w_s" in contrato:
            cmp("w_s", contrato["w_s"], getattr(mp, "W_S", float("nan")), "modelo_pinn.W_S")
        doms = getattr(mp, "DOMINIOS", None)
        if doms is None or "v2c" not in doms:
            div.append("modelo_pinn.DOMINIOS['v2c'] ausente (PINNPred.domain_distance exige o dominio do checkpoint)")
    if cp is not None:
        for nome, mine in (("M_PRED_K", M_PRED_K), ("M_PRED_K_RC3", M_PRED_K_RC3), ("M_OOD_MAX_K", M_OOD_MAX_K), ("DTIP_PRIOR", DTIP_PRIOR), ("A_PL_PROJETO", A_PL_PROJETO)):
            if not hasattr(cp, nome):
                div.append("contrato_parametros.%s ausente" % nome)
            elif mine is not None:
                cmp(nome, mine, getattr(cp, nome), "contrato_parametros")
        if hasattr(cp, "OOD_CORTES") and tuple(cp.OOD_CORTES) != tuple(OOD_CORTES):
            div.append("OOD_CORTES: marco5_tems=%r != contrato_parametros=%r" % (tuple(OOD_CORTES), tuple(cp.OOD_CORTES)))
    return div


def main(argv=None):
    ap = argparse.ArgumentParser(description="Marco 5: malha fechada TEMS (DVFS-only)")
    ap.add_argument("--scenarios", nargs="+", default=["nominal"])
    ap.add_argument("--ctrls", nargs="+", default=["S0", "S1", "R", "TEMS_RC3"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[0])
    ap.add_argument("--sensor", default="sem_calibracao", choices=sorted(SENSOR_MARGEM_K))
    ap.add_argument("--norb", type=int, default=3)
    ap.add_argument("--ckpt", default=None)
    ap.add_argument("--quant", default="none", choices=["none", "floor", "trunc", "round"], help="quantizacao inteira (1 C) da leitura de T_j (NVML); trunc = floor")
    ap.add_argument("--rtune", default=None, help="JSON de sintonia_reativo.py (obrigatorio para o controlador R_SINT)")
    ap.add_argument("--mtotal", "--m_t", dest="mtotal", type=float, default=None, help="margem TOTAL de T_j [K] do TEMS (substitui m_pred + m_sensor); usado na varredura Pareto do cenario 6")
    ap.add_argument("--dt_ctrl", type=float, default=60.0, choices=[60.0, 300.0], help="periodo de decisao [s]; 300 e uma VARIANTE do contrato (hash diferente)")
    ap.add_argument("--burst_per_orbit", type=int, default=4, help="rajadas de 300 s por orbita no cenario burst")
    ap.add_argument("--save_traces", default=None, help="JSON com as series da ULTIMA orbita (t_s, tj_C, tr_C, f_MHz, soc)")
    ap.add_argument("--fallback-margem", dest="fb_margem", choices=("pinn", "rc3"), default="pinn",
                    help="M-03: margem de m_pred quando o TEMS_PINN cai no fallback RC3: 'pinn' (padrao, conservador: max(m_pred, M_PRED_K_RC3)) ou 'rc3' (M_PRED_K_RC3)")
    ap.add_argument("--rc3-metodo", dest="rc3_metodo", choices=("euler", "radau"), default=None,
                    help="M-01: metodo do RC3 do TEMS_RC3 e do fallback do TEMS_PINN (padrao: euler; o controlador TEMS_RC3R continua radau)")
    ap.add_argument("--rc3-dt", dest="rc3_dt", type=float, default=None, help="M-01: passo maximo do RC3 em segundos (padrao: o dt_pred do controlador, 15 s)")
    ap.add_argument("--verificar-pinn", dest="verificar_pinn", action="store_true", help="M-07: carrega a PINN com load(verificar=True) (planta, area e janela do checkpoint)")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.rc3_dt is not None and not (math.isfinite(a.rc3_dt) and a.rc3_dt > 0.0):
        raise SystemExit("--rc3-dt deve ser finito e > 0")
    c_run = PROJETO_1P0 if a.dt_ctrl == 60.0 else dict(PROJETO_1P0, nome="PROJETO_1P0_dt%d" % int(a.dt_ctrl), dt_ctrl=a.dt_ctrl)
    if "R_SINT" in a.ctrls and a.dt_ctrl != 60.0:
        raise SystemExit("R_SINT so tem sintonia para dt_ctrl = 60 s")
    over = None
    if "R_SINT" in a.ctrls:
        if not a.rtune:
            raise SystemExit("R_SINT exige --rtune sintonia_R.json (gerado por sintonia_reativo.py)")
        over = carrega_sintonia(a.rtune, a.seeds, a.sensor, a.quant)
    qkw = {} if a.quant == "none" else {"quant_mode": a.quant}
    res, traces = [], []
    for sc in a.scenarios:
        for ct in a.ctrls:
            for sd in a.seeds:
                r = run_scenario(sc, ct, sd, c=c_run, n_orb=a.norb, sensor=a.sensor, ckpt=a.ckpt, m_total=a.mtotal, cfg_over=over if ct == "R_SINT" else None,
                                 burst_per_orbit=a.burst_per_orbit, series=bool(a.save_traces), fb_margem=a.fb_margem, rc3_metodo=a.rc3_metodo, rc3_dt=a.rc3_dt,
                                 verificar_pinn=a.verificar_pinn, **qkw)
                if a.save_traces:
                    traces.append(dict(cenario=sc, ctrl=ct, seed=sd, sensor=a.sensor, quant=a.quant, **ultima_orbita(r.pop("series"), a.norb * T_ORB)))
                res.append(dict(cenario=sc, ctrl=ct, seed=sd, sensor=a.sensor, quant=a.quant, mtotal=a.mtotal, dt_ctrl=a.dt_ctrl, burst_per_orbit=a.burst_per_orbit, **r))
    payload = {"contrato": c_run["nome"], "contrato_sha256": contract_hash(c_run), "versao_tems": VERSAO_TEMS,
               "opcoes_tems": {"fallback_margem": a.fb_margem, "rc3_metodo": a.rc3_metodo or "padrao(euler)", "rc3_dt_s": a.rc3_dt, "verificar_pinn": bool(a.verificar_pinn)},
               "ckpt_sha256": sha256_file(a.ckpt) if a.ckpt else None,
               "rtune_sha256": sha256_file(a.rtune) if a.rtune else None, "rtune_usado": over, "resultados": res}
    txt = json.dumps(_r(payload), ensure_ascii=False)
    if a.out:
        with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(txt)
    if a.save_traces:
        with open(a.save_traces, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(_r({"contrato": c_run["nome"], "contrato_sha256": contract_hash(c_run), "traces": traces}), fh, ensure_ascii=False)
    print(txt)
    return payload


if __name__ == "__main__":
    main()


# Bibliografia Fase 3
# [1] J. W. Kolar, J. Biela e S. Waffler, "Performance Trends and Limitations of Power Electronic Systems,"
#     Proc. CIPS, 2010 (citado no prompt como "Electronic Power Conversion - Trends and Next Generation", PCM Europe 2010).
# [2] D. M. Divan, "HVDC Power Conversion for Future Microgrids," IEEE Trans. Ind. Electron., 2019 (CONFERIR: titulo nao localizado no IEEE Xplore).
# [3] Datasheet Saft VES16 (108S, HVDC bus 400 V) -- local em bibliografia/fontes_rodada3/Saft_VES16_datasheet.pdf.
