"""contrato_parametros.py -- Marco 5: contrato de parametros (DVFS-only).
Fonte unica dos parametros da malha fechada. O hash SHA256 do contrato e gravado em todo JSON de resultado;
mudou parametro => mudou hash => resultados antigos nao valem.
Etiquetas: [USUARIO] confirmado localmente | [HIPOTESE DECLARADA] sem fonte (sensibilidade obrigatoria) | [CALCULADO] | [LEGADO] valor do legado, sem fonte.
Autocontido (stdlib + modelo_termico.py, para a impressao digital da planta). Nao importa torch.
AUDITORIA 22/11/2026: o hash agora cobre TAMBEM (a) a planta termica (PAR, COATINGS, IA, BUS, BESS e constantes de modelo_termico, ex.: c_area) e
(b) as constantes de controle (M_PRED_K, M_OOD_MAX_K, OOD_CORTES, DTIP_*, SENSOR_MARGEM_K, hashes de checkpoint). Antes, trocar c_area (4050 -> 4860)
NAO mudava o hash e checkpoints/sintonias antigos continuavam aceitos.
REVISAO MODULO #1 (01/12/2026), HASH_SCHEMA = 2: o hash do contrato passa a cobrir TAMBEM (a) A_PL_PROJETO, (b) CKPT_PLANTA_SHA256,
(c) sensor_cfg de todos os perfis (sigma, vies, sinal, quantizacao), (d) constantes numericas opcionais de modelo_termico (T0K, _EPS, quando existirem),
(e) o proprio HASH_SCHEMA. Serializacao estrita (tipo desconhecido ou NaN/inf => erro, em vez de str()).
plant_fingerprint() NAO mudou (mesmo esquema de 22/11/2026): assim CKPT_PLANTA_SHA256["v2c.pt"] continua valido ate o retreino (Gate Final).
Novos: validate_contract(), validate_controle(), verifica_consistencia_contrato() (contrato x modelo_termico).
"""
import hashlib
import json
import math
import os
import re
import warnings

HASH_SCHEMA = 2                  # versao do esquema do contract_hash (1 = 22/11/2026; 2 = revisao do Modulo #1)

A_PL_PROJETO = 49.89754          # m2, area de projeto do Marco 3 (38.176,18 W TI, Tj = 80 C) [USUARIO]

CONTRATO_BASE = {
    "eta_buck": 0.91, "eta_dab": 0.9655, "eta_bd": 0.97, "eta_ch": 0.995, "eta_dis": 0.97,   # [HIPOTESE DECLARADA] (Marco 2b/2c)
    "p_aux": 1000.0, "q_aux": 903.2, "q_oisl": 343.2, "p_pv": 50000.0,                          # [LEGADO 4_1] / decisao do usuario
    "fade": 0.20, # [HIPOTESE DECLARADA] perda de capacidade no EOL; sobrescrito por life_profile
    "r_int_mohm": 0.0,      # resistencia interna da celula [mOhm]; 0.0 = neutro; referencia BOL = 35.0 mOhm
    "r_int_factor": 1.0,    # fator multiplicador de R_int para envelhecimento; 1.0 = neutro
    "life_profile": None,   # None = parametros avulsos; opt-in: "bess_bol", "bess_mol", "bess_eol"
    "n_ser": 108, "e_cell": 16.2, "soc_min": 0.70, "soc_max": 0.95,               # BESS (Marco 2c)
    "n_mod": 100, "tj_lim_c": 80.0, "f_min": 300.0, "f_max": 1410.0, "tops_mod": 624.0,         # Marco 2d / limite de controle
    "w_s": 300.0, "dt_ctrl": 60.0, "dt_sim": 5.0,                                               # horizonte W e periodos [HIPOTESE DECLARADA]
    "bat_losses_in_qrest": True,                                                                 # default aprovado: perdas eta_ch/eta_dis em q_rest [HIPOTESE DECLARADA]
    "ocv_profile": None, # None = 3.6 V constante; opt-in: "ves16_ocv_nom"/low/high, "nca18650_ocv"/ch/dc
}
# r_bus_mohm pode ser adicionado opt-in em perfis futuros (ex.: FMECA); padrao 0.0 em modelo_barramento.py
LEGADO_2B_0P90 = dict(CONTRATO_BASE, nome="LEGADO_2B_0P90", eta_pol=0.90)   # reproduz as regressoes confirmadas localmente
PROJETO_1P0 = dict(CONTRATO_BASE, nome="PROJETO_1P0", eta_pol=1.0)           # decisao do usuario: eta_POL,ext = 1.0
FMECA_BASE = dict(PROJETO_1P0,
    nome="FMECA",
    ocv_profile="ves16_ocv_nom",
    life_profile="bess_eol",
    r_int_mohm=35.0,
    r_bus_mohm=10.0,
    fault_events=[
        # F5: aumento de R_bus
        {"id": "F5_rbus_x10", "t_ini": 300.0, "dur": 600.0, "rampa": 30.0,
         "alvo": "r_bus_mohm", "modo": "scale", "valor": 10.0, "camada": "planta", "ativo": False},
        # F3: degradacao de radiador
        {"id": "F3_apl_-20pct", "t_ini": 300.0, "dur": 600.0, "rampa": 60.0,
         "alvo": "a_pl", "modo": "scale", "valor": 0.80, "camada": "planta", "ativo": False},
        # F10: falha parcial PV
        {"id": "F10_pv_-30pct", "t_ini": 300.0, "dur": 1200.0, "rampa": 10.0,
         "alvo": "p_pv", "modo": "scale", "valor": 0.70, "camada": "planta", "ativo": False},
    ],
)
# FASE 6 (05/12/2026): contrato v3 sintonizado na gaveta de calibracao (500-999) e validado no cofre (1000-1999)
CONTRATO_V3 = dict(FMECA_BASE,
    nome="CONTRATO_V3",
    w_s=600.0,       # horizonte preditivo re-sintonizado (era 300.0 s) [CALIBRACAO 05/12/2026]
    dt_ctrl=30.0,    # periodo de controle re-sintonizado (era 60.0 s; multiplo de dt_sim=5.0 s e divisor de w_s=600.0 s) [CALIBRACAO 05/12/2026]
)
# FASE 7 (05/12/2026): contrato v7 opt-in com DeepXDE e barramento dinamico (Middlebrook)
CONTRATO_V7 = dict(CONTRATO_V3,
    nome="CONTRATO_V7",
    use_deepxde=False,          # False = PyTorch puro; True = backend DeepXDE (modelo_pinn_deepxde.py)
    bus_model="static",         # "static" (identico a Fase 6) | "dynamic" (bus_step_dynamic)
    C_bus_F=5e-3,               # capacitancia do barramento HVDC [F]
    L_H=1e-4,                   # indutancia equivalente do filtro de entrada [H]
    V_bus_ref_V=400.0,          # tensao de referencia do barramento [V]
    converter_mode="regulated", # "regulated" | "mppt"
    middlebrook_margin_dB=6.0,  # margem minima de estabilidade de Middlebrook [dB] (|Z_out/Z_in| <= 0.5)
)
# FASE 8 (05/12/2026): contrato v8 opt-in com constelacao 20+2 nos e offload OISL
CONTRATO_V8 = dict(CONTRATO_V7,
    nome="CONTRATO_V8",
    use_constellation=False,    # False = no unico (neutro); True = offload estatistico via modelo_constelacao.py
)
CONTRATOS_LEGADOS = ("LEGADO_2B_0P90",)   # referencia historica: so reproduz regressoes; divergir de modelo_termico (eta_pol) e esperado

M_PRED_K = 1.09                  # [CALCULADO] pior subestimacao do pico da PINN v2c.pt na auditoria LHS300 com c_area=4860 (-1.0865 C -> 1.09 K)
M_PRED_K_RC3 = 0.33              # [CALCULADO] pior subestimacao do pico do RC3 na auditoria LHS300 com c_area=4860 (-0.3246 C -> 0.33 K)
M_PRED_K_RC3_V8 = 1.50           # [CALCULADO 05/12/2026] recalibrado na Etapa 2 (seeds 500-501, CONTRATO_V8): zero violacoes, max ti_Wh
M_PRED_K_PINN_V8 = 1.94          # [CALCULADO 05/12/2026] p99 subestimacao de v3c.pt (DeepXDE v1.15.1, seeds 500-502, CONTRATO_V8)
M_OOD_MAX_K = 3.0                # [HIPOTESE DECLARADA] alargamento linear da margem entre os cortes de OOD
OOD_CORTES = (0.15, 0.35)        # [CALCULADO/ALINHADO] cortes em norma L2 (mesma metrica de auditoria_marco4_robusta.box_distance_v2)
DTIP_PRIOR, DTIP_RANGE = 7.5, (0.0, 15.0)
SENSOR_NOMES = ("ideal", "calibrado", "sem_calibracao")
SENSOR_MARGEM_K = {"ideal": 0.0, "calibrado": 0.5, "sem_calibracao": 1.5}   # vies de T_j: [HIPOTESE DECLARADA]

# Protocolo oficial de 3 gavetas disjuntas de sementes (anti data-snooping):
# - Gaveta 1 (Calibracao do R_SINT):           500..999   (ex.: 500..504)
# - Gaveta 2 (Desenvolvimento / Iteracao):      10..499   (ex.: 10..29)
# - Gaveta 3 (Cofre Confirmatorio Final):     1000..1999  (ex.: 1000..1019, abrir 1x apos congelar codigo)
GAVETA_CALIBRACAO = (500, 999)
GAVETA_DESENVOLVIMENTO = (10, 499)
GAVETA_COFRE = (1000, 1999)   # familiarizacao (ja utilizada; nao confirmatoria)
GAVETA_FMECA = (2000, 2999)  # gaveta dedicada para cenarios FMECA
GAVETA_COFRE_FINAL = (3000, 6000)  # cofre confirmatorio final (fechado; exige COFRE_FINAL_AUTORIZADO=1)


def check_seed_allowed(seed):
    """Regra 1: bloqueia sementes do cofre final (3000..6000) sem COFRE_FINAL_AUTORIZADO=1."""
    s = int(seed)
    if GAVETA_COFRE_FINAL[0] <= s <= GAVETA_COFRE_FINAL[1]:
        if os.environ.get("COFRE_FINAL_AUTORIZADO") != "1":
            raise PermissionError(
                f"Semente {s} pertence ao cofre final (3000..6000). Defina COFRE_FINAL_AUTORIZADO=1 para executar."
            )
    return True

CHECKPOINTS_SHA256 = {   # commit a0f34c6; conferir com simulacoes/v2_auditado/CHECKSUMS.txt (commit b9339ee)
    "v2a.pt": "92B770AA99FCDDE99AE464D00376567D9425162D18D0DB66B96DC64FABC02513",
    "v2b.pt": "C5E8714ACBA3F0002AA898CF50A5D808DB60542E01BE9A6197305639EF7C8529",
    "v2c.pt": "934DB51B4156BBBA410505F9C89056724ABB786DE9E234408DE8331048767C60"}   # v2c retreinado com c_area = 4860 (planta_sha256 gravado)
# [PENDENTE Gate Final] CHECKSUMS.txt (linha do v2c.pt) diverge deste valor; os checkpoints serao retreinados e os dois lados regravados.

# Impressao digital da planta COM A QUAL cada checkpoint foi treinado. None = nao registrada (treino anterior a auditoria: c_area = 4050 presumido).
# Depois de retreinar com c_area = 4860, registre aqui o valor impresso por modelo_pinn.py (campo "planta_sha256" do .pt) e o novo SHA256 do arquivo.
CKPT_PLANTA_SHA256 = {"v2a.pt": None, "v2b.pt": None, "v2c.pt": "3A4B013FEC539B08D056A5F32F0663900E3A87D628E28E7C3BAF022D4F40AB5D"}

_PLANTA_CHAVES = ("PAR", "COATINGS", "IA", "BUS", "BESS", "AUX_HEAT_FRAC", "Q_OISL", "T_ORB", "T_ECL", "BETA_DEG", "F_VIEW_90", "G_SUN", "ALBEDO", "Q_IR", "SIGMA")
# Constantes numericas de modelo_termico que alteram resultados; so entram no hash se existirem (nomes a confirmar no Modulo #7).
_NUMERICA_OPCIONAL = ("T0K", "_EPS")

# contrato -> (dicionario de modelo_termico, chave). f_max do contrato == IA["f_nom"] (limite superior de controle = frequencia nominal).
_MAPA_MT = {
    "eta_buck": ("BUS", "eta_buck"), "eta_dab": ("BUS", "eta_dab"), "eta_pol": ("BUS", "eta_pol"), "eta_bd": ("BUS", "eta_bd"),
    "p_aux": ("BUS", "p_aux"), "p_pv": ("BUS", "p_pv"),
    "eta_ch": ("BESS", "eta_ch"), "eta_dis": ("BESS", "eta_dis"), "fade": ("BESS", "fade"), "n_ser": ("BESS", "n_ser"),
    "e_cell": ("BESS", "e_cell"), "soc_min": ("BESS", "soc_min"), "soc_max": ("BESS", "soc_max"),
    "f_min": ("IA", "f_min"), "f_max": ("IA", "f_nom"), "n_mod": ("PAR", "n_mod"),
}


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest().upper()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest().upper()


def _nao_serializavel(o):
    if hasattr(o, "tolist"):      # escalar/array numpy
        return o.tolist()
    raise TypeError("tipo nao serializavel no hash do contrato: %s" % type(o).__name__)


def _dumps_estrito(d):
    """JSON canonico para hash: tipo desconhecido => TypeError; NaN/inf => ValueError (nunca str())."""
    return json.dumps(d, sort_keys=True, default=_nao_serializavel, allow_nan=False).encode("utf-8")


def _modelo_termico(mt=None):
    if mt is None:
        import modelo_termico as mt
    return mt


def plant_fingerprint(mt=None):
    """SHA256 dos parametros FISICOS da planta (modelo_termico): PAR, COATINGS, IA, BUS, BESS e constantes orbitais/ambientais.
    Esquema INALTERADO desde 22/11/2026 (default=str) para manter CKPT_PLANTA_SHA256; migrar para serializacao estrita no retreino."""
    mt = _modelo_termico(mt)
    d = {k: getattr(mt, k) for k in _PLANTA_CHAVES}
    return sha256_bytes(json.dumps(d, sort_keys=True, default=str).encode("utf-8"))


def numeric_fingerprint(mt=None):
    """SHA256 das constantes numericas opcionais de modelo_termico (T0K, _EPS) e da lista das ausentes."""
    mt = _modelo_termico(mt)
    d = {k: getattr(mt, k) for k in _NUMERICA_OPCIONAL if hasattr(mt, k)}
    d["ausentes"] = sorted(k for k in _NUMERICA_OPCIONAL if not hasattr(mt, k))
    return sha256_bytes(_dumps_estrito(d))


def control_fingerprint():
    d = {"M_PRED_K": M_PRED_K, "M_PRED_K_RC3": M_PRED_K_RC3, "M_OOD_MAX_K": M_OOD_MAX_K, "OOD_CORTES": OOD_CORTES, "DTIP_PRIOR": DTIP_PRIOR, "DTIP_RANGE": DTIP_RANGE,
         "SENSOR_MARGEM_K": SENSOR_MARGEM_K, "CHECKPOINTS_SHA256": CHECKPOINTS_SHA256,
         "CKPT_PLANTA_SHA256": CKPT_PLANTA_SHA256, "A_PL_PROJETO": A_PL_PROJETO,
         "SENSORES": {n: sensor_cfg(n) for n in SENSOR_NOMES}}
    return sha256_bytes(_dumps_estrito(d))


def contract_hash(c, mt=None, validar=False):
    """Hash do contrato + planta + constantes de controle + numerica (ver docstring do modulo). validar=True chama validate_contract(c)."""
    if validar:
        validate_contract(c)
    return sha256_bytes(_dumps_estrito({"hash_schema": HASH_SCHEMA, "contrato": c, "planta": plant_fingerprint(mt),
                                        "controle": control_fingerprint(), "numerica": numeric_fingerprint(mt)}))


def verify_checkpoint(path, nome=None):
    """Aborta se o arquivo nao for exatamente o checkpoint travado no contrato. Alem disso confere se foi treinado na planta ATUAL:
    divergencia => UserWarning; com M5_STRICT=1 (definido pelo orquestrador em --nova) => RuntimeError."""
    nome = nome or str(path).replace("\\", "/").split("/")[-1]
    exp = CHECKPOINTS_SHA256.get(nome)
    if exp is None:
        raise ValueError("checkpoint sem hash no contrato: %s" % nome)
    got = sha256_file(path)
    if got != exp.upper():
        raise RuntimeError("hash divergente para %s: %s != %s" % (nome, got, exp))
    if CKPT_PLANTA_SHA256.get(nome) != plant_fingerprint():
        msg = "checkpoint %s nao registra a planta atual (treinado com outra c_area/PAR?): retreine e atualize CKPT_PLANTA_SHA256" % nome
        if os.environ.get("M5_STRICT") == "1":
            raise RuntimeError(msg)
        warnings.warn(msg, UserWarning)
    return got


def sensor_cfg(nome, **over):
    """Sensores: T_j (diodo/NVML) e T_raiz (Pt100 4 fios). Sinal -1 = leitura abaixo do real (lado inseguro).
    bias_tj vem de SENSOR_MARGEM_K (fonte unica; antes estava duplicado aqui)."""
    base = {"ideal": dict(sigma_tj=0.0, sigma_rtd=0.0, bias_rtd=0.0),
            "calibrado": dict(sigma_tj=0.5, sigma_rtd=0.05, bias_rtd=0.25),
            "sem_calibracao": dict(sigma_tj=0.5, sigma_rtd=0.05, bias_rtd=0.25)}[nome]
    d = dict(base, bias_tj=SENSOR_MARGEM_K[nome], bias_sign_tj=-1.0, bias_sign_rtd=-1.0, quant_mode=None, quant_step=1.0, nome=nome)
    d.update(over)
    return d


# ----------------------------------------------------------------------------------------------------------------------------------
# Validacao (Modulo #1). validate_* levantam ValueError com TODAS as violacoes; verifica_consistencia_* devolve lista de divergencias.
# ----------------------------------------------------------------------------------------------------------------------------------
_CHAVES_OBRIGATORIAS = tuple(CONTRATO_BASE) + ("eta_pol",)
_ETAS = ("eta_buck", "eta_dab", "eta_bd", "eta_ch", "eta_dis", "eta_pol")
_RE_SHA = re.compile(r"[0-9A-F]{64}")


def _multiplo(a, b, tol=1e-9):
    r = a / b
    return abs(r - round(r)) < tol


def validate_contract(c):
    faltam = [k for k in _CHAVES_OBRIGATORIAS if k not in c]
    if faltam:
        raise ValueError("contrato sem as chaves: %s" % faltam)
    e = []
    for k in _ETAS:
        if not (0.0 < c[k] <= 1.0):
            e.append("%s=%r fora de (0, 1]" % (k, c[k]))
    if not (0.0 <= c["fade"] < 1.0):
        e.append("fade=%r fora de [0, 1)" % c["fade"])
    if not (0.0 < c["soc_min"] < c["soc_max"] <= 1.0):
        e.append("exige 0 < soc_min < soc_max <= 1 (soc_min=%r, soc_max=%r)" % (c["soc_min"], c["soc_max"]))
    if not (0.0 < c["f_min"] < c["f_max"]):
        e.append("exige 0 < f_min < f_max (f_min=%r, f_max=%r) [MHz]" % (c["f_min"], c["f_max"]))
    for k in ("p_pv", "e_cell", "n_mod", "tops_mod", "w_s", "dt_ctrl", "dt_sim"):
        if not c[k] > 0:
            e.append("%s=%r deve ser > 0" % (k, c[k]))
    if not (isinstance(c["n_ser"], int) and c["n_ser"] > 0):
        e.append("n_ser=%r deve ser inteiro > 0" % (c["n_ser"],))
    for k in ("p_aux", "q_aux", "q_oisl"):
        if c[k] < 0:
            e.append("%s=%r deve ser >= 0" % (k, c[k]))
    if c["q_aux"] > c["p_aux"]:
        e.append("q_aux=%r > p_aux=%r (calor auxiliar nao pode exceder a potencia eletrica auxiliar)" % (c["q_aux"], c["p_aux"]))
    if not (0.0 < c["tj_lim_c"] < 200.0):    # guarda anti-confusao Kelvin/Celsius (tj_lim_c e em graus C)
        e.append("tj_lim_c=%r fora de (0, 200) [graus C; K?]" % c["tj_lim_c"])
    if c["dt_sim"] > 0 and c["dt_ctrl"] > 0 and not _multiplo(c["dt_ctrl"], c["dt_sim"]):
        e.append("dt_ctrl=%r nao e multiplo de dt_sim=%r" % (c["dt_ctrl"], c["dt_sim"]))
    if c["dt_ctrl"] > 0 and c["w_s"] > 0 and not _multiplo(c["w_s"], c["dt_ctrl"]):
        e.append("w_s=%r nao e multiplo de dt_ctrl=%r" % (c["w_s"], c["dt_ctrl"]))
    if not isinstance(c["bat_losses_in_qrest"], bool):
        e.append("bat_losses_in_qrest deve ser bool")
    if e:
        raise ValueError("contrato invalido (%s):\n  %s" % (c.get("nome", "?"), "\n  ".join(e)))
    return True


def validate_controle():
    e = []
    if set(SENSOR_MARGEM_K) != set(SENSOR_NOMES):
        e.append("SENSOR_MARGEM_K e SENSOR_NOMES divergem")
    if not (OOD_CORTES[0] < OOD_CORTES[1]):
        e.append("OOD_CORTES deve ser crescente: %r" % (OOD_CORTES,))
    if min(M_PRED_K, M_PRED_K_RC3, M_OOD_MAX_K) < 0:
        e.append("margens M_PRED_K, M_PRED_K_RC3, M_OOD_MAX_K devem ser >= 0")
    if not (DTIP_RANGE[0] <= DTIP_PRIOR <= DTIP_RANGE[1]):
        e.append("DTIP_PRIOR fora de DTIP_RANGE")
    if set(CHECKPOINTS_SHA256) != set(CKPT_PLANTA_SHA256):
        e.append("CHECKPOINTS_SHA256 e CKPT_PLANTA_SHA256 com nomes diferentes")
    for n, h in CHECKPOINTS_SHA256.items():
        if not _RE_SHA.fullmatch(h):
            e.append("SHA256 invalido para %s" % n)
    for n in SENSOR_NOMES:
        if n in SENSOR_MARGEM_K and sensor_cfg(n)["bias_tj"] != SENSOR_MARGEM_K[n]:
            e.append("sensor_cfg(%r)['bias_tj'] != SENSOR_MARGEM_K" % n)
    if e:
        raise ValueError("constantes de controle invalidas:\n  " + "\n  ".join(e))
    return True


def verifica_consistencia_contrato(c, mt=None, rtol=1e-9):
    """Compara o contrato com as copias embutidas em modelo_termico (BUS, BESS, IA, PAR, AUX_HEAT_FRAC, Q_OISL).
    Devolve lista de divergencias (vazia = consistente). Para os contratos de CONTRATOS_LEGADOS, eta_pol diverge de BUS por construcao."""
    mt = _modelo_termico(mt)
    div = []
    for k, (obj, chave) in _MAPA_MT.items():
        try:
            ref = getattr(mt, obj)[chave]
        except (AttributeError, KeyError):
            div.append("modelo_termico.%s[%r] ausente (contrato[%r])" % (obj, chave, k))
            continue
        if not math.isclose(float(c[k]), float(ref), rel_tol=rtol, abs_tol=0.0):
            div.append("%s: contrato=%r != modelo_termico.%s[%r]=%r" % (k, c[k], obj, chave, ref))
    q_aux = c["p_aux"] * mt.AUX_HEAT_FRAC
    if not math.isclose(c["q_aux"], q_aux, rel_tol=rtol):
        div.append("q_aux: contrato=%r != p_aux*AUX_HEAT_FRAC=%r" % (c["q_aux"], q_aux))
    if not math.isclose(c["q_oisl"], mt.Q_OISL, rel_tol=rtol):
        div.append("q_oisl: contrato=%r != modelo_termico.Q_OISL=%r" % (c["q_oisl"], mt.Q_OISL))
    kap = getattr(mt, "PAR", {}).get("kappa_dab")
    if kap is not None and not math.isclose(kap, 1.0 / c["eta_dab"] - 1.0, rel_tol=1e-6):
        div.append("PAR['kappa_dab']=%r != 1/eta_dab-1=%r" % (kap, 1.0 / c["eta_dab"] - 1.0))
    return div


if __name__ == "__main__":      # python contrato_parametros.py  -> imprime os hashes para o Apendice B
    print("HASH_SCHEMA         ", HASH_SCHEMA)
    print("plant_fingerprint   ", plant_fingerprint())
    print("control_fingerprint ", control_fingerprint())
    print("numeric_fingerprint ", numeric_fingerprint())
    validate_controle()
    for _c in (PROJETO_1P0, LEGADO_2B_0P90):
        validate_contract(_c)
        print(_c["nome"], contract_hash(_c), "| divergencias vs modelo_termico:", verifica_consistencia_contrato(_c))
