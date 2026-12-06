# Descritivo Técnico por Blocos (Extraído do Código)

**Gerado a partir de:** `D:\Mestrado\Dissertação TEMS-DVFS\simulacoes\v2_auditado`

| Bloco / Módulo | O que representa | Entradas principais | Saídas principais | Limitações atuais |
|---|---|---|---|---|
| `modelo_orbital.py` | Órbita SSO circular (J2), LTAN→RAAN→β, eclipse WGS84, fator de vista e albedo/OLR | `dt`, `ltan_h`, `alt_m`, `beta_deg`, `caso_ambiente` | `beta_deg`, `t_ecl`, `F`, `q_ir`, `q_alb`, `q_sol` | Sem distribuição geográfica CERES; correção SZA limitada a 65° |
| `modelo_gpu.py` / `ia_p` | Potência e vazão de módulo GPU por DVFS ($f, T_j$) | `f` [MHz], `tj_c` [°C] | `p_mod` [W], `dP/dTj` | Sem distinção explícita inferência vs. treinamento |
| `modelo_bess.py` | BESS Saft VES16 (108S×19P), $V(\text{SoC})$ PCHIP, `terminal_fade_factor` | `t_ecl`, `T`, `p_ti_ecl`, `ocv_profile`, `life_profile` | `n_par`, `E_req_BOL_Wh`, `SoC`, `V_cell_term` | Proxies VL34570/MP176065 para $V(\text{SoC})$; eclipse sem penumbra |
| `modelo_barramento.py` + `modelo_conversor.py` | Barramento HVDC 400 V (estático ou dinâmico $C/L/R_{\text{bus}}$) + Middlebrook | `pv_out`, `p_ti`, `p_aux`, `r_bus_mohm`, `converter_mode` | `q_rest`, `p_bus_loss_W`, `v_bus`, `middlebrook_margin_dB` | Eficiências de conversores constantes; dinâmico sem PWM detalhado |
| `modelo_termico.py` | Planta térmica 1D (junção, raiz, aleta $N=40$) | `f`, `q_abs`, `q_rest`, `a_pl` | `T_j`, `T_raiz`, `T_ponta`, balanço | $R_{\text{int,th}}$ fixo; sem radiação mútua entre aletas |
| `marco5_tems.py` + `modelo_pinn_deepxde.py` | Malha fechada (`R`, `TEMS_RC3`, `TEMS_PINN`, DeepXDE) + `apply_fault_events` | `cfg`, `contrato`, `fault_events` | `tj_max_C`, `soc_min`, `aux_shed_Wh`, `series` | TEMS local manipula só $f$; `v3c.pt` é MLP 1-passo fora do cofre |
| `modelo_constelacao.py` | Constelação 20+2 nós estatísticos com OISL (100 Gbps) e física de enlace | `local_state`, `nodes`, `horizon_s` | `alpha_local`, `oisl_energy_per_bit_J`, `pointing_loss_db` | Réplicas estatísticas (sem 22 EDOs acopladas); sem fila OISL |
| `cenarios_fmeca.py` | Matriz FMECA F1–F12 e critérios de aceitação | `cenario_id`, `seeds` (2000–2999) | `aprovado`, `tj_max_C`, `soc_min`, `aux_shed_Wh` | F1 ($t_{\text{ecl}}=2400\text{ s}$) é cenário de estresse acima do máximo geométrico |
