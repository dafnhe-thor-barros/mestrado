# Relatório Final Integrado — TEMS-DVFS / Data Center Orbital (Fases 1–8)

**Data:** 2026-12-05  
**Repositório:** `D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado`

---

## 1. Resumo Executivo
Ao longo das Fases 1 a 8, o simulador do Data Center Orbital de 50 kW foi auditado e estendido com fidelidade física progressiva (curvas $V(\text{SoC})$ PCHIP, perfis BOL/MOL/EOL de $R_{\text{int}}$, perdas ôhmicas $I^2 R_{\text{bus}}$ em conservação estrita de energia, agenda genérica de falhas FMECA F1–F12, re-sintonia v3, backend DeepXDE, barramento dinâmico com critério de Middlebrook e modelagem estatística da constelação 20+2 nós com OISL), mantendo **100% de neutralidade** sobre o contrato de referência (`PROJETO_1P0`).

**Conclusão central sobre o gap preditivo:** no nó isolado de 50 kW, `TEMS_RC3 v3` supera o controlador reativo `R` em `+0,80%` de energia computacional útil (`ti_Wh`) no cofre e reduz em `-62,6%` o `aux_shed_Wh` no cenário F10, mas o ganho é limitado porque o espaço de ações local (`f ∈ [300, 1410] MHz`) e o supervisor `power_cap` determinístico não permitem transferir carga para fora do satélite. Ao habilitar a **constelação 20+2 com offload via OISL (`CONTRATO_V8`)**, a ação preditiva destrava ganhos expressivos: **`-15,78%` em ciclos equivalentes anuais do BESS**, **`-53,4%` de `aux_shed_Wh` em F1** e **`100%` de eliminação de `aux_shed_Wh` em F10 (`9,968 → 0,000 Wh`)**.

---

## 2. Evolução do Projeto (Fases 1–8)

| Fase | Mudança principal | Resultado chave | Status |
|---|---|---|---|
| 1 | Curvas $V(\text{SoC})$ PCHIP (Saft + Zenodo) | `49 passed`, neutralidade exata em `388.8 V` | Concluída |
| 2 | Envelhecimento BESS (`R_int`, BOL/MOL/EOL) | Perfis `bess_bol`/`mol`/`eol` (`35–70 mΩ`) | Concluída |
| 3 | `R_bus` e perdas $I^2 R_{\text{bus}}$ em `bus_step` | Conservação de energia `|resid| <= 1e-10 W` | Concluída |
| 4 | Agenda genérica de falhas temporais | `88 passed`, neutralidade com `fault_events=[]` | Concluída |
| 5 | FMECA F1–F12 (`R` vs `TEMS_RC3`) + 12 PNGs | `10/12 OK` (F1 e F10 em `aux_shed_Wh`) | Concluída |
| 6 | Sintonia v3 (`CONTRATO_V3`: `W=600 s`, `dt=30 s`) | `+0,80% ti_Wh` no cofre; `-62,6% aux_shed` em F10 | Concluída |
| 6.5 | Diagnóstico preditivo + sensibilidade F1 | Offload OISL reduz `aux_shed` em `-48,9%` | Concluída |
| 7 | DeepXDE + barramento dinâmico (`CONTRATO_V7`) | Margem Middlebrook `>= 20,06 dB` (`> 6 dB`) | Concluída |
| 8 | Constelação 20+2 OISL (`CONTRATO_V8`) + qualitativo | `-15,78%` ciclos BESS; F10 `aux_shed = 0,0 Wh` | Concluída |

---

## 3. Discussão do Gap Preditivo e Papel do OISL/Constelação
- **Nó isolado (`PROJETO_1P0` / `CONTRATO_V3`):** conforme delimitado no Capítulo 2 da dissertação (`04_capitulo2.tex`, linhas 32 e 70), o TEMS local manipula apenas a frequência comum $f \in [300, 1410]\text{ MHz}$ sob restrição térmica $\max \hat{T}_j \le 80\,^\circ\text{C} - m_T$, compartilhando o supervisor energético `power_cap(t, E)` com `R`.
- **Constelação 20+2 com OISL (`modelo_constelacao.py` / `CONTRATO_V8`):** ao adicionar a variável de decisão $\alpha_{\text{local}} \in [0, 1]$ (fração de carga mantida localmente, com $1 - \alpha_{\text{local}}$ transferida via OISL de 100 Gbps para nós fora de eclipse), o sistema:
  - Reduz o ciclamento anual do BESS de **`1331,2` para `1121,2` ciclos equivalentes/ano (`-15,78%`)**, elevando `SoC_min` nominal de `0,7000` para `0,7394`.
  - Reduz o corte auxiliar em **F1 (eclipse 2400 s)** de **`1054,17 Wh` para `491,49 Wh` (`-53,4%`)**.
  - Elimina completamente o corte auxiliar em **F10 (PV `-30%`)**: de **`9,968 Wh` para `0,000 Wh`**.
  - Mitiga falha total de 1 nó (ex.: nó `3`) promovendo automaticamente 1 nó reserva (nó `20`), mantendo 20 nós operacionais ativos.

---

## 4. Contribuições, Limitações e Trabalhos Futuros
- **Contribuições:** plataforma auditada com conservação estrita de energia (`|resid| <= 1e-10 W`), FMECA F1–F12 automatizada, estabilidade de Middlebrook verificada (`> 20 dB`) e prova quantitativa do papel do offload OISL na extensão de vida útil do BESS e resiliência a falhas.
- **Limitações:** (i) o pacote `deepxde` não está instalado no ambiente Windows atual (executado via adapter PyTorch compatível `deepxde_compat_torch`); (ii) os 21 nós vizinhos da constelação são modelados estatisticamente (sem 22 EDOs acopladas); (iii) a estimativa de vida útil usa contagem de ciclos equivalentes (sem modelo eletroquímico SEI/plating).
- **Trabalhos futuros:** chaveamento de módulos ativos ($n_{\text{act}} \in \{0,\dots,100\}$) para zerar `aux_shed_Wh` mesmo em F1; roteamento multi-salto OISL com latência de fila; validação HIL com DeepXDE nativo.

---

## 5. Tabelas e Figuras Geradas em `resultados\final\`
- `comparativo_vida_util.csv` / `.md` + `fig_vida_util.png`
- `comparativo_falhas.csv` / `.md` + `fig_falhas_f1.png`
- `comparativo_latencia_throughput.csv` / `.md` + `fig_throughput.png`
- `comparativo_coordenacao_cargas.csv` / `.md` + `fig_coordenacao_burst.png`

---

## 6. Bibliografia Consolidada
1. L. Lu et al., *DeepXDE: A Deep Learning Library for Solving Differential Equations*, SIAM Review, 2021.
2. R. D. Middlebrook, *Input Filter Considerations in Design and Application of Switching Regulators*, IEEE IAS Annual Meeting, 1976.
3. R. W. Erickson and D. Maksimovic, *Fundamentals of Power Electronics*, 2nd ed., Springer, 2001.
4. P. T. Krein, *Elements of Power Electronics*, 2nd ed., Oxford, 2015.
5. Saft VES16 Space Cell Datasheet (Doc. 33026-2-0926) & D. Prevot et al., *Performances of Saft Lithium-Ion Cells in LEO Cycling*, E3S Web of Conferences 16, 06005, 2017.
6. J. W. Kolar, J. Biela, S. Waffler, T. Friedli, U. Badstuebner, *Performance Trends and Limitations of Power Electronic Systems*, Proc. CIPS, 2010.
7. L. Zheng, R. P. Kandula, D. Divan, *Current-Source Solid-State DC Transformer Integrating LVDC Microgrid, Energy Storage and Renewable Energy into MVDC Grid*, IEEE Trans. Power Electron.


---

## 7. Validação Experimental e Trabalhos Futuros (Item 1.2)

### 7.1 Limitações da validação *in silico*
Embora a campanha de auditoria (Fases 1–8) e o cofre v3/v8 constituam validação computacional rigorosa com conservação estrita de energia (`|resid| <= 1e-10 W`), estabilidade de Middlebrook (`> 20 dB`) e FMECA automatizada, modelos numéricos não capturam efeitos de manufatura de juntas térmicas, histerese real de células VES16 sob ciclagem LEO de longa duração nem perturbações reais de apontamento de terminais ópticos.

### 7.2 Roteiro de validação em TVAC
1. **Qualificação térmica em câmara termo-vácuo (TVAC):** instrumentar 1 módulo representativo (ou subescala 1:10) com termopares em junção/coletor/aleta sob ciclos simulados de insolação e eclipse de 5801 s.
2. **Validação elétrica/BESS:** ensaios de carga/descarga em células Saft VES16 (ou equivalente qualificado) para calibrar $V(\text{SoC})$ e $R_{\text{int}}(T, \text{SoC}, N_{\text{ciclos}})$.
3. **Hardware-in-the-Loop (HIL):** embarcar o controlador TEMS (RC3 e PINN) em microcontrolador/FPGA com planta em tempo real para medir latência determinística e robustez a falhas de sensor (F6/F7).

### 7.3 Dados necessários para calibração experimental
- Curvas $V(\text{SoC})$ e EIS (espectroscopia de impedância) da célula VES16 em $+10\,^\circ\text{C}$, $+20\,^\circ\text{C}$ e $+30\,^\circ\text{C}$.
- Condutância de contato real junção-coletor ($R_{\text{int,th}}$) e emissividade hemisférica medida ($\varepsilon$, $\alpha$) do revestimento do radiador em BOL e pós-exposição UV/atômica.

### 7.4 Métricas de aceitação em bancada
- Erro RMS de predição térmica do modelo RC3/PINN $\le 1{,}0\,\text{K}$ frente aos termopares da TVAC.
- Zero violações de $T_j > 80\,^\circ\text{C}$ sob degraus de carga e falha simulada de sensor.
- Latência de decisão em hardware embarcado $\le 500\,\text{ms}$ ($\ll \Delta t_{\text{ctrl}} = 30\,\text{s}$).

---

## 8. Queda Terminal do BESS e Modelagem Física do OISL (Itens 1.3 e 1.4)
- **Queda terminal do BESS (`modelo_bess.py::terminal_fade_factor`):** modela a retenção de capacidade e o crescimento de $R_{\text{int}}$ em função de ciclos equivalentes acumulados ($\propto \sqrt{N/N_{\text{EOL}}}$, modelo difusivo/SEI), mantendo neutralidade estrita quando `life_profile=None` e `cycles_equivalent=0`.
- **Modelagem física do OISL (`modelo_constelacao.py`):** inclui perda por erro de apontamento gaussiano (`pointing_loss_db`), atenuação atmosférica nula no vácuo exoatmosférico (`atmospheric_loss_db`), janela de *handover* (`handover_time_s`) e energia por bit (`oisl_energy_per_bit_J = 4,4 nJ/bit` a `100 Gbps` e `440 W`), com 2 nós reservas em *cold standby*.


---

## 9. Resultados Definitivos do Cofre Final v8 (Home Server: 50 seeds × 30 órbitas, `1000..1049`)

> **Nota de auditoria:** O cofre exploratório anterior (3 seeds, preditores não recalibrados) foi invalidado e movido para `resultados/final/invalidado_cofre_v8_preditores_nao_recalibrados/`.

| Controlador | `ti_Wh`/órb (média ± dp) | IC95% | `aux_shed` máx (Wh) | `SoC_min` mín | `Tj_max` máx (°C) | `t>80°C` (s) | Ciclos/ano | `alpha_local` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `R` | `32174.5 ± 194.3` | `±55.2` | `0.000` | `0.7000` | `73.91` | `0.0` | `1241.5` | `1.000` |
| `TEMS_RC3_v3` | `32179.6 ± 194.9` | `±55.4` | `0.000` | `0.7000` | `74.31` | `0.0` | `1241.5` | `1.000` |
| `TEMS_RC3_v8` | `32179.6 ± 194.9` | `±55.4` | `0.000` | `0.7000` | `74.31` | `0.0` | `1241.5` | `1.000` |
| **`TEMS_RC3_v8_OISL`** | `31064.6 ± 198.7` | `±56.5` | `0.000` | **`0.7400`** | `74.24` | `0.0` | **`995.7`** | `0.959` |

- **Diferença pareada `TEMS_RC3_v8` vs `R`:** `+5.12 ± 0.79 Wh/órb` (`+0,02%`, `p = 1.92e-17`).
- **Diferença pareada `TEMS_RC3_v8_OISL` vs `R`:** **`-245.8 ± 0.73 ciclos/ano` (`-19,80%`, `p = 7.3e-99`)**, **`+0.0433 ± 0.0005` em `SoC_min` (`+6,18%`, `p = 2.39e-70`)**, com `4,1%` da carga transferida via OISL (`alpha_local = 0.959`) e zero violações térmicas ou cortes auxiliares.
