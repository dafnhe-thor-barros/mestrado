# Correcoes da auditoria (22/11/2026)

Base: modelos_v2_auditado_revisao.zip (c_area = 4860 ja em modelo_termico.py). Arquivos com CRLF foram normalizados para LF.
Testes: test_correcoes_auditoria 9/9, test_marco5 18 ok (2 exigem torch/checkpoints), test_orquestrador_v7 8, test_modelo_orbital 21, test_janela_pue, test_resumo_v8, modelo_termico 12/12. Resultados numericos do TEMS_RC3/S1 nominal (4 orbitas) identicos aos de antes.

## O que mudou
| Arquivo | Correcao |
|---|---|
| contrato_parametros.py | `contract_hash` agora cobre planta (PAR, COATINGS, IA, BUS, BESS, constantes) + constantes de controle (M_PRED_K, OOD_*, DTIP_*, SENSOR_MARGEM_K, hashes de ckpt). `plant_fingerprint()`, `control_fingerprint()`, `CKPT_PLANTA_SHA256`, `M_PRED_K_RC3` (None = comportamento antigo). `verify_checkpoint` avisa (ou erra com M5_STRICT=1) se o ckpt nao registra a planta atual. |
| modelo_termico.py | Mensagens de Newton sempre contem "Newton nao convergiu" (antes "Newton divergiu (nao finito)" virava ERRO em vez de DIVERGIU) e incluem Tj/|dy|. |
| marco5_tems.py | bus_step: apagao (BESS no piso) derruba tambem a carga auxiliar; resid ~1e-11 W (era 1000 W no S0). Clamp da margem OOD em M_OOD_MAX_K. Margem do fallback/RC3 via M_PRED_K_RC3. Radau: checa `success`. pred_err = None sem preditor (era 0). Tolerancia de fronteira de orbita 1e-6 (era 1e-9, 9 de 20 fronteiras erradas). `pue_periodico` usa |dE|/E_TI. Docstrings atualizados. |
| rodar_campanha_marco5.py (= _v8) | P1: divergencia de TEMS/R_SINT conta como violacao (simetrico ao S1). P3: reporta shed_Wh_max e bus_resid_W_max. P4: `ATENDIDO_COM_CENSURA`, `aviso_n_pequeno`. P5: Bonferroni sobre os grupos (+ IC sem correcao para comparacao). `_boot_ic(alpha=)`. cfg_id grava contrato_sha256 e planta_sha256; recusa pasta com partes e sem campanha_config.json; `--nova` liga M5_STRICT; aviso se < 10 sementes. |
| junta_campanhas.py | Codigo de saida != 0 se o veredito falhar. |
| janela_pue.py | Tolerancia de fronteira 1e-6. |
| modelo_pinn.py | Checkpoint passa a gravar `planta_sha256`; docstring desatualizado corrigido. |
| marco5_orbitas.py, rodar_campanha_longa.py | So docstring. |
| 05_capitulo3.tex | c_area/Tj: S1 78,14 e S0 86,50 C; IR por face 49,67 W/m2; N = 40 (160 so em convergencia/PINN); amostragem 5 s; descricao do controlador com m_T = m_pred + m_sensor, barreira OOD e fallback; nota do rastreamento do radiador; S = 1361 no albedo; redacao do fator de visao. |
| test_correcoes_auditoria.py | NOVO: 9 testes das correcoes. |

rodar_campanha_marco5_v7.py ficou intacto (legado). Os demais arquivos nao foram alterados.

## Por que o hash dos resultados muda
Todo hash de contrato muda (inclui a planta). `sintonia_reativo.json` e partes de campanhas antigas deixam de ser aceitos: e o efeito desejado.
