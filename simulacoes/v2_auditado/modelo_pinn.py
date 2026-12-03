"""modelo_pinn.py (v3) -- Marco 4: Modelo Substituto Preditivo Baseado em Fisica (PINN) da planta termica do Marco 3.
Verdade-base: modelo_termico.py (mesma pasta). Janela de predicao W = 300 s. NAO e Gemeo Digital (sem enlace com hardware/telemetria).
Mudancas de v1 para v2 (todas com flag; checkpoints v1 continuam carregaveis e avaliaveis com as metricas novas):
  1. Perdas em K-EQUIVALENTE (cada residuo dividido pela sensibilidade fisica a 1 K), todas com peso 1 por padrao [HIPOTESE DECLARADA].
  2. hard_ic = True por padrao (condicao inicial exata por construcao).
  3. Fase L-BFGS (lote fixo) apos o Adam; --init continua de um checkpoint.
  4. Amostragem correlacionada (T_j0 - T_raiz0 em [5, 40] K) para o TREINO. Casos de avaliacao R00..R19 = os MESMOS de v1 (semente 1234).
  5. Metricas em K: rms_K, max_abs_C, erro no pico de T_j (negativo = subestima = inseguro), vies, resumo por dominio.
  6. Estimador de Delta_ponta (minimos quadrados ponderados sobre uma grade, usando a propria PINN como modelo direto) + avaliacao.
Etiquetas: [HIPOTESE DECLARADA] = escolha sem fonte | [FONTE] valor lido em documento | [CALCULADO] | [MEDIDO] saida de execucao. Nao validado experimentalmente.

REVISAO MODULO #8 (02/12/2026) -- achados P-01..P-07, decisoes do usuario. PRINCIPIO: o padrao reproduz a v2 (v2c.pt carrega e avalia igual); tudo e opt-in ou novo.
 P-01  dominio= (opt-in): "v2c" (padrao; RNG_, LO, HI e DJR INALTERADOS) e "ampliado" (q_abs de 80 a 180 W/m2; as demais faixas iguais). O intervalo de 80 a 180 W/m2 e
       escolha do assistente [HIPOTESE DECLARADA] para cobrir o pico de sol do ambiente de projeto do Modulo #2 (156,2 W/m2; 174,5 no caso de 16 s) e o eclipse de 88,4 W/m2
       da media em alta inclinacao [MEDIDO em 02/12/2026 com modelo_termico]. NENHUM retreino foi feito: a v2c.pt continua com q_abs em [90, 145]. Rede treinada num dominio
       so deve ser usada nele (in_domain(case, dominio)). A normalizacao da entrada acompanha o dominio (lo/hi gravados no checkpoint).
 P-02  checkpoint grava a_pl, w_s, lo, hi, rng, djr, dominio, sampling, t_ref, dtk, planta_sha256 (calculado ANTES do treino). load(path, verificar=True) compara
       planta_sha256, a_pl e w_s com a planta/contrato atuais: UserWarning; com M5_STRICT=1, RuntimeError. Checkpoints antigos (v2c.pt, sem a_pl) carregam sem erro:
       a ausencia de metadado vira aviso, nunca erro. verifica_consistencia_pinn(contrato, cp, mt) confere as constantes duplicadas (A_PL, W_S, faixas, prior, sensores).
 P-03  LIMITACAO DECLARADA: a rede recebe (f, q_abs, q_rest) CONSTANTES por 300 s. Na orbita o termo de albedo varia (~11 W/m2 em 300 s) e q_rest cai de ~5.552 W (sol) a
       ~1.511 W (eclipse) [MEDIDO]; janelas que cruzam a transicao sol<->eclipse estao FORA do que a rede aprendeu (o TEMS passa por elas: confirmado pelo usuario).
       O erro nessas janelas NAO foi medido: exige PyTorch (Modulo #9).
 P-04  dt_obs explicito (padrao 5 s, = LaTeX; era 2 s, que dava 31 amostras em 60 s contra 13). vies_sinal opt-in (-1 = subleitura fixa, como sensor_cfg do contrato; None = sorteio
       simetrico, legado). Desvio do perfil inicial quadratico: 0,033 K (S1) e 0,037 K (S0) [MEDIDO: 6 orbitas, passo 25 s, 40 nos, ambiente legado, 5 pontos de quebra da ultima
       orbita]; o texto anterior dizia <= 0,03 K.
 P-05  train: o lote da fase L-BFGS agora respeita sampling=; impressao digital da planta calculada no inicio (falha cedo, nao perde o modelo treinado).
 P-06  torch.load com weights_only=True (com fallback para torch < 1.13 e para pickles antigos, com aviso); mt.T0K no lugar de 273,15; constantes de sensores nomeadas.
       NAO alterados (exigem retreino): normalizacao de T_j0 (280 a 360 K contra amostra de 270 a 370 K) e arquitetura. O teste de latencia (< 5 ms) depende do hardware.
 Os 14 testes embutidos foram movidos para test_modelo_pinn.py (arquivo novo, com os testes de dominio, metadados e consistencia): `pytest modelo_pinn.py` nao coleta mais nada.
FONTES: Raissi, Perdikaris, Karniadakis, arXiv:1711.10561 (Parte I; perda MSE_u + MSE_f, L-BFGS, sem garantia de minimo global) -- texto pp. 1-6 e Figs. 1-4 lidos; o .bib cita a versao
 publicada (J. Comput. Phys. 378, 2019), NAO lida. Lu, Meng, Mao, Karniadakis (DeepXDE, arXiv:1907.04502): pp. 7, 14, 16, 17 lidas (Teorema 2.1: E <= E_opt + E_gen + E_app; Adam seguido de
 L-BFGS; RAR). Restricoes rigidas e pesos de perda NAO lidos. Cai et al. (2021, J. Heat Transfer 143(6)): NAO lido.
"""
import argparse
import json
import math
import os
import pickle
import time
import warnings

import numpy as np
import torch
from torch import nn

import modelo_termico as mt

torch.set_default_dtype(torch.float32)

T_REF, DTK, W_S = 320.0, 50.0, 300.0     # escalas de normalizacao [HIPOTESE DECLARADA]
A_PL = 49.89754                          # m2, area de projeto do Marco 3 [USUARIO] (= contrato_parametros.A_PL_PROJETO; conferido por verifica_consistencia_pinn)
PNAMES = ("f", "q_abs", "q_rest", "tj0", "tr0", "dtip")
LO = torch.tensor([300.0, 90.0, 800.0, 280.0, 265.0, 0.0])      # escala de NORMALIZACAO da entrada (identica a v1)
HI = torch.tensor([1410.0, 145.0, 7500.0, 360.0, 330.0, 15.0])
RNG_ = {"f": (300.0, 1410.0), "q_abs": (90.0, 145.0), "q_rest": (800.0, 7500.0), "tr0": (265.0, 330.0), "dtip": (0.0, 15.0)}
DJR = (5.0, 40.0)                        # T_j0 - T_raiz0 [K] no treino [HIPOTESE DECLARADA; S1 medido: ~12.7 a ~33 K]
W_DEF = (1.0, 1.0, 1.0, 1.0)             # pesos (pde, bc, mod, ic) em K^2

# Dominios de treino (P-01). O padrao "v2c" e EXATAMENTE o da v2: mesmos objetos RNG_, LO, HI, DJR.
_LO_AMP, _HI_AMP = LO.clone(), HI.clone()
_LO_AMP[1], _HI_AMP[1] = 80.0, 180.0     # q_abs ampliado [HIPOTESE DECLARADA: escolha do assistente, ver docstring]
DOMINIOS = {
    "v2c": {"RNG_": RNG_, "LO": LO, "HI": HI, "DJR": DJR},
    "ampliado": {"RNG_": dict(RNG_, q_abs=(80.0, 180.0)), "LO": _LO_AMP, "HI": _HI_AMP, "DJR": DJR},
}

# Constantes do estimador de Delta_ponta e dos sensores [HIPOTESE DECLARADA do usuario; = contrato_parametros.sensor_cfg("sem_calibracao"); conferidas por verifica_consistencia_pinn]
DTIP_PRIOR = 7.5                         # K, prior do Delta_ponta (= contrato_parametros.DTIP_PRIOR)
SJ_DEF, SR_DEF = 0.5, 0.05               # K, desvio-padrao do ruido de T_j (diodo/NVML) e de T_raiz (Pt100)
BJ_DEF, BR_DEF = 1.5, 0.25               # K, modulo do vies de T_j e T_raiz
DT_OBS_DEF = 5.0                         # s, periodo de amostragem da observacao (LaTeX: 5 s na malha fechada); passo do solver de referencia = 1 s


def _dom(nome):
    try:
        return DOMINIOS[nome]
    except KeyError:
        raise ValueError("dominio desconhecido: %r (opcoes: %s)" % (nome, sorted(DOMINIOS)))


class Phys:
    """Constantes fisicas da planta, lidas de modelo_termico (uma unica fonte)."""

    def __init__(self, a_pl=A_PL, par=None):
        p = mt._merge(par)
        self.p, self.a_pl, self.L = p, a_pl, p["L"]
        self.kd, self.ca = p["k"] * p["delta"], p["c_area"]
        self.es, self.ts = 2.0 * mt.optics(p)[1] * mt.SIGMA, p["t_space"]
        self.R, self.cmod, self.cfl = p["r_int"], p["c_mod"], p["c_fluid"]
        self.ell = a_pl / self.L
        self.s, self.kap = p["n_mod"] / self.ell, p["kappa_dab"]
        self.h = 4.0 * self.es * T_REF ** 3          # W/(m2 K): sensibilidade do PDE a 1 K (radiacao linearizada)


def p_mod_t(f, tj_c, util=1.0):
    """P(f, Tj) por modulo [W]; copia em torch de modelo_termico.ia_p (testada contra ela)."""
    ia = mt.IA
    fv = ia["fv"] * ia["f_nom"]
    v = ia["v_min"] + (ia["v_nom"] - ia["v_min"]) * torch.clamp((f - fv) / (ia["f_nom"] - fv), 0.0, 1.0)
    p_dyn = util * (1.0 - ia["fix"] - ia["leak"]) * ia["tdp"] * (v / ia["v_nom"]) ** 2 * (f / ia["f_nom"])
    i_leak = ia["leak"] * ia["tdp"] / ia["v_nom"] * (v / ia["v_nom"]) ** (ia["kv"] - 1.0) * torch.exp(ia["beta"] * (tj_c - ia["t_ref"]))
    return ia["fix"] * ia["tdp"] + p_dyn + v * i_leak


def norm_p(P, lo=None, hi=None):
    lo = LO if lo is None else lo
    hi = HI if hi is None else hi
    return 2.0 * (P - lo) / (hi - lo) - 1.0


def ic_T(xi, P):
    """Perfil inicial do campo: quadratico, inclinacao nula na ponta. Desvio medido contra o solver em regime periodico: 0,033 K (S1) e 0,037 K (S0) [MEDIDO, 02/12/2026]."""
    tr = P[:, 4:5]
    tt = tr - P[:, 5:6]
    return tt + (tr - tt) * (1.0 - xi) ** 2


class PINN(nn.Module):
    """dominio/lo/hi (P-01): definem a normalizacao da entrada. Sao atributos simples (NAO entram no state_dict): checkpoints antigos carregam sem mudanca."""

    def __init__(self, width=64, depth=4, hard_ic=True, dominio="v2c", lo=None, hi=None):
        super().__init__()
        d = _dom(dominio)

        def mlp(nin):
            layers, dd = [], nin
            for _ in range(depth):
                layers += [nn.Linear(dd, width), nn.Tanh()]
                dd = width
            layers.append(nn.Linear(dd, 1))
            return nn.Sequential(*layers)
        self.fin, self.mod, self.hard_ic = mlp(2 + len(PNAMES)), mlp(1 + len(PNAMES)), hard_ic
        self.dominio = dominio
        self.lo = d["LO"] if lo is None else lo
        self.hi = d["HI"] if hi is None else hi

    def field(self, xi, tau, P):
        """T(xi, tau) em K. xi, tau: [n,1]; P: [n,6] fisico, na ordem PNAMES."""
        raw = self.fin(torch.cat([2.0 * xi - 1.0, 2.0 * tau - 1.0, norm_p(P, self.lo, self.hi)], 1))
        return (ic_T(xi, P) + tau * DTK * raw) if self.hard_ic else (T_REF + DTK * raw)

    def tj(self, tau, P):
        raw = self.mod(torch.cat([2.0 * tau - 1.0, norm_p(P, self.lo, self.hi)], 1))
        return (P[:, 3:4] + tau * DTK * raw) if self.hard_ic else (T_REF + DTK * raw)


def grad(y, x):
    return torch.autograd.grad(y, x, grad_outputs=torch.ones_like(y), create_graph=True)[0]


# ---------------- residuos em K-EQUIVALENTE
def res_pde(field, ph, xi, tau, P):
    """(c_a T_t - k delta T_xx + 2 eps sigma (T^4 - Ts^4) - q_abs) / h_rad  [K]."""
    xi = xi.clone().requires_grad_(True)
    tau = tau.clone().requires_grad_(True)
    T = field(xi, tau, P)
    Tt = grad(T, tau) / W_S
    Tx = grad(T, xi) / ph.L
    Txx = grad(Tx, xi) / ph.L
    return (ph.ca * Tt - ph.kd * Txx + ph.es * (T ** 4 - ph.ts ** 4) - P[:, 1:2]) / ph.h


def res_tip(field, ph, tau, P):
    """dT/dxi em xi = 1 [K por unidade de xi]."""
    xi = torch.ones_like(tau).requires_grad_(True)
    return grad(field(xi, tau, P), xi)


def res_root_mod(field, tjfun, ph, tau, P):
    """Raiz: balanco de fluxo dividido por (s/R) [K]. Modulo: c_mod dTj/dt - (P - (Tj - T0)/R), multiplicado por R [K]."""
    tau = tau.clone().requires_grad_(True)
    xi = torch.zeros_like(tau).requires_grad_(True)
    T0 = field(xi, tau, P)
    Tx0, Tt0 = grad(T0, xi) / ph.L, grad(T0, tau) / W_S
    Tj = tjfun(tau, P)
    Tjt = grad(Tj, tau) / W_S
    Pm = p_mod_t(P[:, 0:1], Tj - mt.T0K)
    r_root = (ph.cfl / ph.ell * Tt0 - ph.kd * Tx0 - ph.s * (Tj - T0) / ph.R - ph.s * ph.kap * Pm - P[:, 2:3] / ph.ell) / (ph.s / ph.R)
    r_mod = (ph.cmod * Tjt - (Pm - (Tj - T0) / ph.R)) * ph.R
    return r_root, r_mod


def res_ic(field, tjfun, xi, P):
    tau0 = torch.zeros_like(xi)
    return field(xi, tau0, P) - ic_T(xi, P), tjfun(tau0, P) - P[:, 3:4]


# ---------------- amostragem e perdas
def rep(P, k):
    return P.repeat_interleave(k, 0)


def sample_P(n, gen, dominio="v2c"):
    """Amostragem de TREINO: T_j0 = T_raiz0 + U(DJR) [correlacionada], nas faixas do dominio. dominio='v2c' reproduz a v2 bit a bit (mesma ordem de sorteios)."""
    d = _dom(dominio)
    rng_, djr = d["RNG_"], d["DJR"]
    u = torch.rand(n, len(PNAMES), generator=gen)

    def lerp(k, c):
        return rng_[k][0] + u[:, c:c + 1] * (rng_[k][1] - rng_[k][0])
    tr0 = lerp("tr0", 4)
    tj0 = tr0 + djr[0] + u[:, 3:4] * (djr[1] - djr[0])
    return torch.cat([lerp("f", 0), lerp("q_abs", 1), lerp("q_rest", 2), tj0, tr0, lerp("dtip", 5)], 1)


def sample_P_legacy(n, gen, lo=None, hi=None):
    """Amostragem de v1 (independente). Usada nos casos R00..R19 de avaliacao (padrao LO..HI da v1, para comparabilidade com E1-E3) e com sampling='indep'."""
    lo = LO if lo is None else lo
    hi = HI if hi is None else hi
    return lo + torch.rand(n, len(PNAMES), generator=gen) * (hi - lo)


def make_batch(ns, gen, nint=96, nbc=32, nic=32, sampling="corr", dominio="v2c"):
    """sampling='corr' (padrao v2): T_j0 correlacionada com T_raiz0. sampling='indep': amostragem independente de v1 (comparavel com E1-E3), nos limites do dominio."""
    if sampling not in ("corr", "indep"):
        raise ValueError("sampling deve ser 'corr' ou 'indep'")
    d = _dom(dominio)
    P = sample_P(ns, gen, dominio) if sampling == "corr" else sample_P_legacy(ns, gen, d["LO"], d["HI"])
    return {"P": P, "nint": nint, "nbc": nbc, "nic": nic,
            "xi_i": torch.rand(ns * nint, 1, generator=gen), "ta_i": torch.rand(ns * nint, 1, generator=gen),
            "ta_b": torch.rand(ns * nbc, 1, generator=gen), "xi_c": torch.rand(ns * nic, 1, generator=gen)}


def losses_from_batch(model, ph, b):
    """Retorna (L_pde, L_bc, L_mod, L_ic) em K^2: media de quadrados de residuos em K-equivalente."""
    P = b["P"]
    L_pde = res_pde(model.field, ph, b["xi_i"], b["ta_i"], rep(P, b["nint"])).pow(2).mean()
    Pb = rep(P, b["nbc"])
    r_root, r_mod = res_root_mod(model.field, model.tj, ph, b["ta_b"], Pb)
    L_bc = res_tip(model.field, ph, b["ta_b"], Pb).pow(2).mean() + r_root.pow(2).mean()
    r_f, r_j = res_ic(model.field, model.tj, b["xi_c"], rep(P, b["nic"]))
    return L_pde, L_bc, r_mod.pow(2).mean(), r_f.pow(2).mean() + r_j.pow(2).mean()


def losses(model, ph, ns, gen, nint=96, nbc=32, nic=32):
    return losses_from_batch(model, ph, make_batch(ns, gen, nint, nbc, nic, dominio=getattr(model, "dominio", "v2c")))


def total(parts, w=W_DEF):
    return w[0] * parts[0] + w[1] * parts[1] + w[2] * parts[2] + w[3] * parts[3]


def _rec(fase, it, parts, loss):
    r = {"fase": fase, "it": it, "loss": loss.item()}
    for n, p in zip(("L_pde", "L_bc", "L_mod", "L_ic"), parts):
        r[n] = p.item()
        r["rms_K_" + n[2:]] = math.sqrt(p.item())
    return r


def lbfgs_phase(model, ph, fixed, steps, w=W_DEF, log_every=10, hist=None):
    """L-BFGS (Wolfe forte) em lote FIXO de colocacao. Cada .step() faz ate 20 iteracoes."""
    opt = torch.optim.LBFGS(model.parameters(), lr=1.0, max_iter=20, history_size=50, line_search_fn="strong_wolfe",
                            tolerance_grad=1e-12, tolerance_change=1e-15)

    def closure():
        opt.zero_grad()
        loss = total(losses_from_batch(model, ph, fixed), w)
        loss.backward()
        return loss
    hist = [] if hist is None else hist
    for k in range(1, steps + 1):
        opt.step(closure)
        if k % log_every == 0 or k == 1 or k == steps:
            parts = losses_from_batch(model, ph, fixed)
            hist.append(_rec("lbfgs", k, parts, total(parts, w)))
            print(json.dumps(hist[-1]), flush=True)
    return hist


# ---------------- checkpoint (P-02, P-06)
def _torch_load(path):
    """weights_only=True quando disponivel (torch >= 1.13). Pickle antigo que nao passa: aviso e carga sem a restricao (so use checkpoints proprios)."""
    try:
        return torch.load(path, map_location="cpu", weights_only=True)
    except TypeError:        # torch < 1.13: sem o argumento
        return torch.load(path, map_location="cpu")
    except pickle.UnpicklingError:
        warnings.warn("checkpoint %s nao carrega com weights_only=True; carregando sem a restricao (pickle completo)" % path, UserWarning)
        return torch.load(path, map_location="cpu", weights_only=False)


def _planta_sha():
    from contrato_parametros import plant_fingerprint
    return plant_fingerprint()


def _a_pl_contrato():
    """A_PL_PROJETO do contrato; se contrato_parametros nao estiver na pasta, A_PL deste modulo."""
    try:
        from contrato_parametros import A_PL_PROJETO
        return A_PL_PROJETO
    except ImportError:
        return A_PL


def _verifica_ckpt(ck, sha_atual, a_pl_ref=A_PL):
    """Funcao PURA (sem torch). Devolve (erros, avisos). Metadado ausente (checkpoint antigo) = aviso; metadado divergente = erro."""
    erros, avisos = [], []
    s = ck.get("planta_sha256")
    if s is None:
        avisos.append("checkpoint sem planta_sha256 (v1?): planta nao verificada")
    elif s != sha_atual:
        erros.append("planta_sha256 do checkpoint (%s...) != planta atual (%s...): retreine ou use a planta do treino" % (str(s)[:8], str(sha_atual)[:8]))
    a = ck.get("a_pl")
    if a is None:
        avisos.append("checkpoint sem a_pl (anterior a revisao do Modulo #8): area da planta nao verificada")
    elif not math.isclose(float(a), float(a_pl_ref), rel_tol=1e-9):
        erros.append("a_pl do checkpoint (%.6g m2) != area de projeto do contrato (%.6g m2)" % (a, a_pl_ref))
    w = ck.get("w_s")
    if w is not None and not math.isclose(float(w), W_S, rel_tol=1e-12):
        erros.append("w_s do checkpoint (%.6g s) != W_S (%.6g s)" % (w, W_S))
    return erros, avisos


def load(path, *, verificar=False):
    """Carrega um checkpoint (v1, v2 ou v3). verificar=True (opt-in): confere planta_sha256, a_pl e w_s (ver _verifica_ckpt);
    divergencia => UserWarning; com M5_STRICT=1 => RuntimeError. O modelo devolvido tem .meta (metadados lidos) e .dominio."""
    ck = _torch_load(path)
    lo = torch.tensor(ck["lo"]) if "lo" in ck else None
    hi = torch.tensor(ck["hi"]) if "hi" in ck else None
    m = PINN(ck["width"], ck["depth"], ck["hard_ic"], ck.get("dominio", "v2c"), lo, hi)
    m.load_state_dict(ck["state"])
    m.eval()
    m.meta = {k: ck.get(k) for k in ("version", "seed", "planta_sha256", "a_pl", "w_s", "dominio", "sampling", "t_ref", "dtk")}
    if verificar:
        erros, avisos = _verifica_ckpt(ck, _planta_sha(), _a_pl_contrato())
        for msg in avisos:
            warnings.warn(msg, UserWarning)
        if erros and os.environ.get("M5_STRICT") == "1":
            raise RuntimeError("; ".join(erros))
        for msg in erros:
            warnings.warn(msg, UserWarning)
    return m


def train(epochs=20000, ns=48, lr=1e-3, seed=0, w=W_DEF, width=64, depth=4, hard_ic=True, out="pinn.pt", log_every=250,
          lbfgs_steps=0, ns_lbfgs=96, init=None, sampling="corr", dominio="v2c"):
    """Adam + cosseno em lotes novos a cada passo, depois L-BFGS opcional em lote fixo (mesma amostragem e mesmo dominio). Sementes fixas.
    dominio governa a amostragem e, em redes novas, a normalizacao. Com init, a normalizacao vem do checkpoint."""
    d = _dom(dominio)
    sha = _planta_sha() if out else None        # P-05: falha cedo se contrato_parametros nao importar (nao perde o modelo treinado)
    torch.manual_seed(seed)
    np.random.seed(seed)
    gen = torch.Generator().manual_seed(seed)
    ph, model = Phys(), PINN(width, depth, hard_ic, dominio)
    if init:
        ck = _torch_load(init)
        width, depth, hard_ic = ck["width"], ck["depth"], ck["hard_ic"]
        lo = torch.tensor(ck["lo"]) if "lo" in ck else None
        hi = torch.tensor(ck["hi"]) if "hi" in ck else None
        model = PINN(width, depth, hard_ic, ck.get("dominio", "v2c"), lo, hi)
        model.load_state_dict(ck["state"])
        if model.dominio != dominio:
            warnings.warn("init=%s foi treinado/normalizado no dominio %r, mas a amostragem pedida e %r: a entrada sai da faixa [-1, 1] da normalizacao do checkpoint" % (init, model.dominio, dominio), UserWarning)
    opt = torch.optim.Adam(model.parameters(), lr=lr)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(epochs, 1), eta_min=lr * 0.01)
    hist = []
    for it in range(1, epochs + 1):
        opt.zero_grad()
        parts = losses_from_batch(model, ph, make_batch(ns, gen, sampling=sampling, dominio=dominio))
        loss = total(parts, w)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0)
        opt.step()
        sched.step()
        if it % log_every == 0 or it == 1:
            hist.append(_rec("adam", it, parts, loss))
            print(json.dumps(hist[-1]), flush=True)
    if lbfgs_steps > 0:
        fixed = make_batch(ns_lbfgs, torch.Generator().manual_seed(seed + 1000), sampling=sampling, dominio=dominio)    # P-05: respeita sampling=
        lbfgs_phase(model, ph, fixed, lbfgs_steps, w, hist=hist)
    if out:
        torch.save({"state": model.state_dict(), "width": width, "depth": depth, "hard_ic": hard_ic, "seed": seed, "version": 3, "hist": hist,
                    "planta_sha256": sha,      # impressao digital da planta usada no treino (registrar em contrato_parametros.CKPT_PLANTA_SHA256)
                    "a_pl": ph.a_pl, "w_s": W_S, "t_ref": T_REF, "dtk": DTK, "dominio": dominio, "sampling": sampling,
                    "lo": [float(x) for x in model.lo], "hi": [float(x) for x in model.hi],
                    "rng": {k: [float(v[0]), float(v[1])] for k, v in d["RNG_"].items()}, "djr": [float(d["DJR"][0]), float(d["DJR"][1])],
                    "pnames": list(PNAMES)}, out)
    return model, hist


# ---------------- referencia (solver do Marco 3) e avaliacao
def ic_np(xi, tt, tr):
    return tt + (tr - tt) * (1.0 - np.asarray(xi)) ** 2


def solver_window(case, a_pl=A_PL, N=160, dt=1.0, W=W_S):
    """Janela de W s com forcante estatica (f, q_abs, q_rest); 2 meios passos de Euler implicito no inicio (Rannacher), depois CN.
    LIMITACAO (P-03): forcante CONSTANTE na janela; a orbita real nao e."""
    f, qa, qr, tj0, tr0, dtip = case
    pl = mt.Plant(a_pl, {"n_nodes": N}, mt.static_drive(f, qa, qr))
    y = np.concatenate(([tj0], ic_np(np.linspace(0.0, 1.0, N + 1), tr0 - dtip, tr0)))
    Y = [y.copy()]
    for k in range(int(round(W / dt))):
        ta, tb = k * dt, (k + 1) * dt
        if k == 0:
            y, _ = pl.step(y, ta, 0.5 * (ta + tb), 1.0)
            y, _ = pl.step(y, 0.5 * (ta + tb), tb, 1.0)
        else:
            y, _ = pl.step(y, ta, tb, 0.5)
        Y.append(y.copy())
    return np.arange(len(Y)) * dt, np.array(Y)


@torch.no_grad()
def eval_grid(model, case, N=160, nt=301):
    xi, tau = torch.linspace(0.0, 1.0, N + 1), torch.linspace(0.0, 1.0, nt)
    XI, TA = torch.meshgrid(xi, tau, indexing="ij")
    P = torch.tensor(case, dtype=torch.float32).repeat(XI.numel(), 1)
    T = model.field(XI.reshape(-1, 1), TA.reshape(-1, 1), P).reshape(N + 1, nt).T
    tj = model.tj(tau.reshape(-1, 1), P[:nt]).reshape(-1)
    return tau.numpy().astype(float) * W_S, tj.numpy().astype(float), T.numpy().astype(float)


def _trap(y, x, axis=-1):
    y = np.moveaxis(np.asarray(y, float), axis, -1)
    return (0.5 * (y[..., 1:] + y[..., :-1]) * np.diff(x)).sum(-1)


def energy_resid(ph, case, t, Tj, T):
    """Residuo relativo do balanco de energia integrado na janela: (dE_armazenada - int(q_in - q_out) dt) / int(q_in + q_out) dt."""
    f, qa, qr = case[0], case[1], case[2]
    xs = np.linspace(0.0, ph.L, T.shape[1])
    P = np.array([mt.ia_p(float(f), float(x) - mt.T0K)[0] for x in Tj])
    stored = ph.p["n_mod"] * ph.cmod * Tj + ph.ell * (ph.ca * _trap(T, xs, 1) + (ph.cfl / ph.ell) * T[:, 0])
    q_in = ph.p["n_mod"] * P * (1.0 + ph.kap) + qr + ph.ell * qa * ph.L
    q_out = ph.ell * ph.es * _trap(T ** 4 - ph.ts ** 4, xs, 1)
    return float((stored[-1] - stored[0] - _trap(q_in - q_out, t)) / _trap(q_in + q_out, t))


def in_domain(case, dominio="v2c"):
    """True se o caso esta dentro do dominio de TREINO escolhido (faixas do dominio e T_j0 - T_raiz0 em DJR)."""
    d = _dom(dominio)
    rng_, djr = d["RNG_"], d["DJR"]
    f, qa, qr, tj0, tr0, dtip = case
    ok = all(rng_[k][0] <= v <= rng_[k][1] for k, v in (("f", f), ("q_abs", qa), ("q_rest", qr), ("tr0", tr0), ("dtip", dtip)))
    return bool(ok and djr[0] <= tj0 - tr0 <= djr[1])


def compare(model, case, ph, N=160):
    t, Y = solver_window(case, ph.a_pl, N)
    _, tjp, Tp = eval_grid(model, case, N, len(t))
    Tr, Tjr = Y[:, 1:], Y[:, 0]
    dT, dJ = Tp - Tr, tjp - Tjr
    diff = np.concatenate([dT.ravel(), dJ])
    span = float(max(Tr.max(), Tjr.max()) - min(Tr.min(), Tjr.min()))
    return {"in_domain": in_domain(case, getattr(model, "dominio", "v2c")), "rms_K": float(np.sqrt(np.mean(diff ** 2))), "max_abs_C": float(np.abs(diff).max()),
            "bias_K": float(diff.mean()), "tj_max_abs_C": float(np.abs(dJ).max()), "tj_final_err_C": float(dJ[-1]),
            "tj_peak_err_C": float(tjp.max() - Tjr.max()), "tj_final_ref_C": float(Tjr[-1] - mt.T0K),
            "max_abs_rel_faixa": float(np.abs(diff).max() / max(span, 1e-9)),
            "energy_resid_pinn": energy_resid(ph, case, t, tjp, Tp), "energy_resid_solver": energy_resid(ph, case, t, Tjr, Tr)}


@torch.no_grad()
def predict_state(model, case, taus):
    """Interface para o Marco 5: (Tj, T_raiz, T_ponta)(tau) para tau em [0,1]; case: tensor [6] fisico (PNAMES).
    LIMITACAO (P-03): (f, q_abs, q_rest) constantes na janela de 300 s; janelas que cruzam o eclipse estao fora do que a rede aprendeu."""
    tau = taus.reshape(-1, 1)
    n = tau.shape[0]
    P = case.reshape(1, -1).repeat(n, 1)
    T = model.field(torch.cat([torch.zeros(n, 1), torch.ones(n, 1)], 0), torch.cat([tau, tau], 0), torch.cat([P, P], 0))
    return model.tj(tau, P).reshape(-1), T[:n].reshape(-1), T[n:].reshape(-1)


def measure_latency(model, n=2000, nt=16, threads=1):
    """Latencia de predict_state (float32, CPU, 1 thread) com pesos quaisquer: nao depende do treino, depende do hardware."""
    torch.set_num_threads(threads)
    case = torch.tensor([1000.0, 120.0, 4000.0, 330.0, 310.0, 8.0])
    taus = torch.linspace(1.0 / nt, 1.0, nt)
    for _ in range(100):
        predict_state(model, case, taus)
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        predict_state(model, case, taus)
        ts.append((time.perf_counter() - t0) * 1e3)
    ts = np.array(ts)
    return {"mean_ms": float(ts.mean()), "p50_ms": float(np.percentile(ts, 50)), "p99_ms": float(np.percentile(ts, 99)),
            "max_ms": float(ts.max()), "n": n, "nt": nt, "threads": threads}


def cost(model, nt=16):
    def c(net):
        lins = [m for m in net if isinstance(m, nn.Linear)]
        return sum(m.in_features * m.out_features for m in lins), sum(m.out_features for m in lins[:-1])
    mf, tf = c(model.fin)
    mm, tm = c(model.mod)
    return {"macs_predict_state": nt * (mm + 2 * mf), "tanh_predict_state": nt * (tm + 2 * tf), "parametros": sum(p.numel() for p in model.parameters())}


def random_cases(n, seed):
    """MESMOS casos R00.. de v1 (amostragem independente, semente 1234): comparabilidade com E1-E3."""
    return [tuple(float(x) for x in row) for row in sample_P_legacy(n, torch.Generator().manual_seed(seed))]


def _summ(rows):
    v = [r["max_abs_C"] for r in rows]
    if not v:
        return {"n": 0}
    return {"n": len(v), "pior_max_abs_C": float(max(v)), "mediana_max_abs_C": float(np.median(v)), "n_le_0p5C": int(sum(x <= 0.5 for x in v)),
            "rms_K_mediana": float(np.median([r["rms_K"] for r in rows])), "pior_subestimacao_pico_Tj_C": float(min(r["tj_peak_err_C"] for r in rows)),
            "pior_energia_pinn": float(max(abs(r["energy_resid_pinn"]) for r in rows))}


def evaluate(model, ncases=20, seed=1234, N=160):
    ph = Phys()
    cases = {"A_sol_quente": (1353.752, 135.2, 5551.99, 351.0, 321.0, 6.0), "B_degrau_frio": (1353.752, 135.2, 5551.99, 285.0, 273.0, 5.0),
             "C_eclipse": (508.07, 99.3, 1510.72, 351.0, 321.0, 6.0)}
    for i, c in enumerate(random_cases(ncases, seed)):
        cases["R%02d" % i] = c
    rows = {k: compare(model, c, ph, N) for k, c in cases.items()}
    parts = losses(model, ph, 64, torch.Generator().manual_seed(999))
    vals = list(rows.values())
    return {"dominio": getattr(model, "dominio", "v2c"),
            "losses_validacao_K2": {n: p.item() for n, p in zip(("L_pde", "L_bc", "L_mod", "L_ic"), parts)},
            "losses_validacao_rms_K": {n: math.sqrt(p.item()) for n, p in zip(("L_pde", "L_bc", "L_mod", "L_ic"), parts)},
            "resumo": {"todos": _summ(vals), "no_dominio_treino_v2": _summ([r for r in vals if r["in_domain"]]),
                       "fora_dominio_treino_v2": _summ([r for r in vals if not r["in_domain"]])},
            "casos": rows, "latencia_cpu": measure_latency(model), "custo": cost(model)}


# ---------------- estimador de Delta_ponta (modelo direto = a propria PINN)
@torch.no_grad()
def estimate_dtip(model, case5, taus, tj_obs, tr_obs, sj=SJ_DEF, sr=SR_DEF, grid=None):
    """Minimos quadrados ponderados sobre uma grade de Delta_ponta. case5 = (f, q_abs, q_rest, tj0, tr0); taus em [0,1];
    tj_obs, tr_obs [K]. Retorna {'dtip', 'tj_end_K' (T_j em tau = 1 predita com o Delta estimado), 'cost'}.
    LIMITE: o modelo direto e a PINN, entao o estimador herda o erro dela."""
    grid = np.linspace(0.0, 15.0, 31) if grid is None else np.asarray(grid, float)
    taus = np.asarray(taus, float)
    G, K = len(grid), len(taus)
    tau = torch.tensor(np.tile(taus, G), dtype=torch.float32).reshape(-1, 1)
    P = torch.tensor([[*case5, float(d)] for d in grid for _ in range(K)], dtype=torch.float32)
    tjp = model.tj(tau, P).reshape(G, K).numpy().astype(float)
    trp = model.field(torch.zeros_like(tau), tau, P).reshape(G, K).numpy().astype(float)
    c = ((np.asarray(tj_obs)[None, :] - tjp) ** 2).sum(1) / sj ** 2 + ((np.asarray(tr_obs)[None, :] - trp) ** 2).sum(1) / sr ** 2
    i = int(np.argmin(c))
    P1 = torch.tensor([[*case5, float(grid[i])]], dtype=torch.float32)
    return {"dtip": float(grid[i]), "tj_end_K": float(model.tj(torch.ones(1, 1), P1)), "cost": float(c[i])}


def _tj_end(model, case5, dtip):
    with torch.no_grad():
        return float(model.tj(torch.ones(1, 1), torch.tensor([[*case5, float(dtip)]], dtype=torch.float32)))


def _valida_obs(dt_obs, wobs, vies_sinal):
    """P-04. Funcao PURA: dt_obs inteiro > 0 (o solver de referencia anda em passos de 1 s), 0 < wobs <= W_S, vies_sinal em {None, -1.0, +1.0}. Retorna o numero de amostras."""
    if not (isinstance(dt_obs, (int, float)) and not isinstance(dt_obs, bool) and dt_obs > 0.0 and abs(dt_obs - round(dt_obs)) < 1e-9):
        raise ValueError("dt_obs deve ser inteiro > 0 (passo do solver de referencia = 1 s); recebido %r" % (dt_obs,))
    if not (isinstance(wobs, (int, float)) and not isinstance(wobs, bool) and 0.0 < wobs <= W_S):
        raise ValueError("wobs deve estar em (0, W_S]; recebido %r" % (wobs,))
    if vies_sinal not in (None, -1.0, 1.0):
        raise ValueError("vies_sinal deve ser None, -1.0 ou +1.0")
    return int(wobs / dt_obs) + 1


def evaluate_estimator(model, ncases=20, seed=77, wobs=60.0, sj=SJ_DEF, sr=SR_DEF, bj=BJ_DEF, br=BR_DEF, dt_obs=DT_OBS_DEF, grid=None, vies_sinal=None):
    """Observa T_j e T_raiz por wobs s a cada dt_obs s (ruido sj, sr; vies de modulo bj em T_j ou br no RTD), estima Delta_ponta e compara T_j(300 s) com o solver.
    Casos sorteados DENTRO do dominio de treino do modelo (amostragem correlacionada). Sensores: [HIPOTESE DECLARADA] do usuario (= contrato).
    dt_obs = 5 s (padrao, alinhado ao LaTeX; era 2 s). vies_sinal=None: sinal sorteado (uniforme em +-bj, +-br; legado); -1.0: subleitura FIXA (como bias_sign do contrato)
    [A VERIFICAR no Modulo #10 contra marco5_tems]; +1.0: sobreleitura fixa."""
    k = _valida_obs(dt_obs, wobs, vies_sinal)
    grid = np.linspace(0.0, 15.0, 61) if grid is None else np.asarray(grid, float)
    ph = Phys()
    rng = np.random.default_rng(seed)
    dom = getattr(model, "dominio", "v2c")
    P = sample_P(ncases, torch.Generator().manual_seed(seed), dom).numpy().astype(float)
    idx = np.rint(np.arange(k) * dt_obs).astype(int)
    taus = idx / W_S

    def vies(lim):
        return float(rng.uniform(-lim, lim)) if vies_sinal is None else float(vies_sinal) * lim
    err = {m: [] for m in ("prior", "pinn_dtip_verdadeiro", "ruido", "vies_Tj", "vies_RTD")}
    derr = {m: [] for m in ("ruido", "vies_Tj", "vies_RTD")}
    for row in P:
        case = tuple(float(x) for x in row)
        case5, dtrue = case[:5], case[5]
        _, Y = solver_window(case, ph.a_pl, 160)
        tj_ref = float(Y[-1, 0])
        z = rng.standard_normal((2, k))
        yj, yr = Y[idx, 0] + sj * z[0], Y[idx, 1] + sr * z[1]
        variants = {"ruido": (yj, yr), "vies_Tj": (yj + vies(bj), yr), "vies_RTD": (yj, yr + vies(br))}
        err["prior"].append(_tj_end(model, case5, DTIP_PRIOR) - tj_ref)
        err["pinn_dtip_verdadeiro"].append(_tj_end(model, case5, dtrue) - tj_ref)
        for nm, (a, b) in variants.items():
            # AUDITORIA (C01): usar as leituras iniciais ruidosas/enviesadas (a[0], b[0]), sem estado verdadeiro
            case5_obs = (case5[0], case5[1], case5[2], float(a[0]), float(b[0]))
            est = estimate_dtip(model, case5_obs, taus, a, b, sj, sr, grid)
            err[nm].append(est["tj_end_K"] - tj_ref)
            derr[nm].append(est["dtip"] - dtrue)
    rms = lambda v: float(np.sqrt(np.mean(np.square(v))))
    case5 = tuple(float(x) for x in P[0][:5])
    taus16 = np.linspace(0.0, wobs / W_S, 16)
    obs = np.full(16, 330.0)
    g31 = np.linspace(0.0, 15.0, 31)
    for _ in range(20):
        estimate_dtip(model, case5, taus16, obs, obs - 20.0, sj, sr, g31)
    ts = []
    for _ in range(200):
        t0 = time.perf_counter()
        estimate_dtip(model, case5, taus16, obs, obs - 20.0, sj, sr, g31)
        ts.append((time.perf_counter() - t0) * 1e3)
    return {"n": int(ncases), "wobs_s": wobs, "dt_obs_s": dt_obs, "n_obs": k, "vies_sinal": vies_sinal, "dominio": dom,
            "rms_erro_Tj300_K": {m: rms(v) for m, v in err.items()},
            "max_abs_erro_Tj300_K": {m: float(np.max(np.abs(v))) for m, v in err.items()},
            "rms_erro_dtip_K": {m: rms(v) for m, v in derr.items()},
            "latencia_estimador_cpu_ms_(grade31_k16)": {"mean": float(np.mean(ts)), "p99": float(np.percentile(ts, 99))}}


# ---------------- consistencia (P-02)
def verifica_consistencia_pinn(contrato=None, cp=None, mtm=None, rtol=1e-12):
    """Compara as constantes DUPLICADAS deste modulo com o contrato (dict), com o modulo contrato_parametros (cp) e com modelo_termico (mtm).
    Tambem confere a coerencia interna de cada dominio (LO/HI de normalizacao = faixas de RNG_, exceto T_j0). Lista vazia = consistente."""
    div = []

    def cmp(nome, a, b, onde):
        if not math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=0.0):
            div.append("%s: modelo_pinn=%r != %s=%r" % (nome, a, onde, b))
    for dnome, d in DOMINIOS.items():
        for idx, nm in ((0, "f"), (1, "q_abs"), (2, "q_rest"), (4, "tr0"), (5, "dtip")):
            cmp("dominio %s: LO[%s]" % (dnome, nm), float(d["LO"][idx]), d["RNG_"][nm][0], "RNG_")
            cmp("dominio %s: HI[%s]" % (dnome, nm), float(d["HI"][idx]), d["RNG_"][nm][1], "RNG_")
    if contrato is not None:
        for k, v in (("w_s", W_S), ("f_min", RNG_["f"][0]), ("f_max", RNG_["f"][1])):
            if k not in contrato:
                div.append("contrato sem a chave %r" % k)
            else:
                cmp(k, v, contrato[k], "contrato")
    if cp is not None:
        if hasattr(cp, "A_PL_PROJETO"):
            cmp("A_PL", A_PL, cp.A_PL_PROJETO, "contrato_parametros.A_PL_PROJETO")
        else:
            div.append("contrato_parametros.A_PL_PROJETO ausente")
        if hasattr(cp, "DTIP_RANGE"):
            cmp("dtip_min", RNG_["dtip"][0], cp.DTIP_RANGE[0], "contrato_parametros.DTIP_RANGE")
            cmp("dtip_max", RNG_["dtip"][1], cp.DTIP_RANGE[1], "contrato_parametros.DTIP_RANGE")
        else:
            div.append("contrato_parametros.DTIP_RANGE ausente")
        if hasattr(cp, "DTIP_PRIOR"):
            cmp("DTIP_PRIOR", DTIP_PRIOR, cp.DTIP_PRIOR, "contrato_parametros.DTIP_PRIOR")
        else:
            div.append("contrato_parametros.DTIP_PRIOR ausente")
        if hasattr(cp, "sensor_cfg"):
            s = cp.sensor_cfg("sem_calibracao")
            for nome, v, k in (("SJ_DEF", SJ_DEF, "sigma_tj"), ("SR_DEF", SR_DEF, "sigma_rtd"), ("BJ_DEF", BJ_DEF, "bias_tj"), ("BR_DEF", BR_DEF, "bias_rtd")):
                cmp(nome, v, s[k], "contrato_parametros.sensor_cfg('sem_calibracao')[%r]" % k)
        else:
            div.append("contrato_parametros.sensor_cfg ausente")
    if mtm is not None:
        ia = getattr(mtm, "IA", None)
        if ia is None:
            div.append("modelo_termico.IA ausente")
        else:
            cmp("f_min", RNG_["f"][0], ia["f_min"], "modelo_termico.IA")
            cmp("f_max", RNG_["f"][1], ia["f_nom"], "modelo_termico.IA")
        if not hasattr(mtm, "T0K"):
            div.append("modelo_termico.T0K ausente")
    return div


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("train")
    t.add_argument("--epochs", type=int, default=20000)
    t.add_argument("--ns", type=int, default=48)
    t.add_argument("--lr", type=float, default=1e-3)
    t.add_argument("--seed", type=int, default=0)
    t.add_argument("--width", type=int, default=64)
    t.add_argument("--depth", type=int, default=4)
    t.add_argument("--no_hard_ic", action="store_true")
    t.add_argument("--sampling", choices=("corr", "indep"), default="corr")
    t.add_argument("--dominio", choices=tuple(DOMINIOS), default="v2c")
    t.add_argument("--lbfgs_steps", type=int, default=0)
    t.add_argument("--ns_lbfgs", type=int, default=96)
    t.add_argument("--init", default=None)
    for nm in ("w_pde", "w_bc", "w_mod", "w_ic"):
        t.add_argument("--" + nm, type=float, default=1.0)
    t.add_argument("--out", default="pinn.pt")
    e = sub.add_parser("eval")
    e.add_argument("--ckpt", default="pinn.pt")
    e.add_argument("--ncases", type=int, default=20)
    e.add_argument("--reduced", action="store_true")
    e.add_argument("--verificar", action="store_true")
    s = sub.add_parser("est")
    s.add_argument("--ckpt", default="pinn.pt")
    s.add_argument("--ncases", type=int, default=20)
    s.add_argument("--wobs", type=float, default=60.0)
    s.add_argument("--dt_obs", type=float, default=DT_OBS_DEF)
    s.add_argument("--vies_sinal", type=float, default=None, choices=(-1.0, 1.0))
    s.add_argument("--verificar", action="store_true")
    a = ap.parse_args()
    if a.cmd == "train":
        train(a.epochs, a.ns, a.lr, a.seed, (a.w_pde, a.w_bc, a.w_mod, a.w_ic), a.width, a.depth, not a.no_hard_ic, a.out,
              lbfgs_steps=a.lbfgs_steps, ns_lbfgs=a.ns_lbfgs, init=a.init, sampling=a.sampling, dominio=a.dominio)
    elif a.cmd == "eval":
        r = evaluate(load(a.ckpt, verificar=a.verificar), a.ncases)
        if a.reduced:
            r = {k: r[k] for k in ("dominio", "losses_validacao_K2", "losses_validacao_rms_K", "resumo", "latencia_cpu", "custo")} | \
                {"casos": {k: v for k, v in r["casos"].items() if k in ("A_sol_quente", "B_degrau_frio", "R00", "R04")}}
        print(json.dumps(r, indent=1, ensure_ascii=False))
    else:
        print(json.dumps(evaluate_estimator(load(a.ckpt, verificar=a.verificar), a.ncases, wobs=a.wobs, dt_obs=a.dt_obs, vies_sinal=a.vies_sinal), indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
