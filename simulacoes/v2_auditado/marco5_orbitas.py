"""marco5_orbitas.py -- WRAPPER do marco5_tems.py (nao edita o arquivo congelado). Mesmo CLI; so acrescenta ao resultado de cada execucao
as listas por orbita (orb_soc_end, orb_ti_Wh, orb_tops, orb_tj_max_C, orb_pv_Wh) para calcular janelas de PUE periodico depois (janela_pue.py).

Como funciona: troca marco5_tems.run_scenario por uma versao que forca series=True, calcula as listas por orbita, e remove a serie completa do
resultado se o chamador nao a pediu (--save_traces continua funcionando). A simulacao em si e a mesma chamada ao run_scenario original.
VERIFIQUE no servidor (verifica_wrapper.py): os campos originais (tj_max_C, tops_frac_last, ...) devem ser IDENTICOS aos do marco5_tems.py puro.
Uso: python marco5_orbitas.py <os mesmos argumentos do marco5_tems.py>

Modulo #11 (O-01/O-02): os argumentos de run_scenario sao resolvidos por inspect.signature().bind, entao n_orb, c, cfg_over e series valem
POSICIONAIS ou por palavra-chave, com os mesmos padroes do original (antes, uma chamada posicional caia silenciosamente em n_orb=3 e c=PROJETO_1P0).
orb_soc0 e so metadado: o SoC inicial real e o do cfg da simulacao (cfg_over['soc0'] ou c['soc_max']); janela_pue.por_orbita nao o usa.
"""
import functools
import inspect
import os
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)

import marco5_tems as m
import janela_pue as jp

if m._TB != jp.TB:
    raise RuntimeError("tolerancia de fronteira de orbita diferente: marco5_tems._TB=%r, janela_pue.TB=%r (as listas por orbita nao bateriam com summarize)" % (m._TB, jp.TB))

# idempotente: se este modulo for importado de novo, desembrulha antes de embrulhar
_orig = getattr(m.run_scenario, "__wrapped__", m.run_scenario)
_SIG = inspect.signature(_orig)
for _nome in ("c", "n_orb", "cfg_over", "series"):
    if _nome not in _SIG.parameters:
        raise RuntimeError("marco5_tems.run_scenario nao tem o parametro '%s': o wrapper precisa ser revisto" % _nome)


@functools.wraps(_orig)
def run_scenario_orb(*args, **kw):
    b = _SIG.bind(*args, **kw)
    b.apply_defaults()
    a = b.arguments
    quer_serie = bool(a["series"])
    a["series"] = True
    r = _orig(*b.args, **b.kwargs)
    c = a["c"] or m.PROJETO_1P0
    over = a["cfg_over"] or {}
    soc0 = float(over.get("soc0", c["soc_max"]))
    jp.enriquece(r, m.T_ORB, c["f_max"], soc0, int(a["n_orb"]), m.T0K)
    if not quer_serie:
        r.pop("series", None)
    return r


m.run_scenario = run_scenario_orb

if __name__ == "__main__":
    m.main()
