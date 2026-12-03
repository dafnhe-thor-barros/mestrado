# Pendencias que NAO puderam ser feitas aqui (exigem torch, dados ou decisao sua)

1. Retreinar v2c.pt com c_area = 4860 (modelo_pinn.py train; o .pt novo grava planta_sha256). Depois atualizar em contrato_parametros.py: CHECKPOINTS_SHA256["v2c.pt"] e CKPT_PLANTA_SHA256["v2c.pt"].
2. Recalcular M_PRED_K (auditoria LHS) com a planta 4860 e definir M_PRED_K_RC3 (margem propria do RC3/fallback).
3. Alinhar a metrica OOD: marco5_tems usa L-infinito, auditoria_marco4_robusta.box_distance_v2 usa euclidiana. Recalibrar OOD_CORTES em L-inf.
4. Refazer sintonia_reativo.json na planta 4860, de preferencia com mais sementes de calibracao, norb_sint proximo da campanha e cenarios de perturbacao (hoje: 3 sementes x {nominal, burst}).
5. Usar >= 10 sementes de teste na campanha final (hoje 5: cobertura real do IC95 bootstrap ~84%).
6. Regerar as figuras do Cap. 3 (gerar_figuras_marcos1_a_4.py) e do Cap. 4 com c_area = 4860; conferir contagens de testes do Apendice B.
7. Diagnosticar a causa das divergencias de Newton do S1 (fuga termica real x numerica) antes de manter a regra "divergiu = violou".
8. Nao auditados em detalhe: auditoria_marco4_robusta.py (a partir da L140), diag_rint_oraculo.py, analise_*.py, teste_convergencia_orbitas.py, gerar_figuras_*.py, modelo_orbital/fv/barramento/bess/ia (so numeros do Cap. 3 e testes).
9. Spin-up: iniciar a simulacao no regime periodico (hoje y0 = 320/300 K) e reportar so metricas da ultima orbita (pred_err_*_last_K).

- (auditoria 2026-12-03) Autor revisara o texto inteiro da dissertacao na etapa de revisao do modelo; edicoes de LaTeX da auditoria foram minimas (cap. 4, L108, L112, L147).
