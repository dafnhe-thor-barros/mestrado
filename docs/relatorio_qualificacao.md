# Relatório de Qualificação (`qualificacao-v2-fase8`)

> **Ressalva:** Esta auditoria interna foi executada no mesmo ambiente de desenvolvimento e **não** substitui revisão independente externa.

## 1. Estado dos Achados e Commits

| ID | Descrição | Commit | Estado |
|---|---|---|---|
| **Regra 1 / F-06** | Trava cofre `3000..6000` (`COFRE_FINAL_AUTORIZADO=1`), `CHECKSUMS.txt`, descritivo técnico | `a327efc` | `FECHADO` |
| **F-04** | Renomeação `Cofre Final v8` → familiarização (`1000..1049`), sementes de desenvolvimento, Apêndice B | `8c1665e` | `FECHADO` |
| **F-07** | Correção $\eta$ Buck/DAB (`0,91`/`0,9655`), F1 como estresse (`> 2.117 s`), razão `5,672` | `9b4f25e` | `FECHADO` |
| **F-05 (PRISMA)** | `docs/prisma/` criado com `protocolo.md`, `outras_fontes.csv` (10 fontes) e `processar_prisma.py` | — | `NAO_VERIFICADO` (aguardando exports `.ris`/`.csv` das 4 bases) |
| **F-03** | `TEMS_RC3_v3` vs `v8` em `burst`: `Tj_max = 74.31 °C < 78.50 °C` (restrição não ativa). Em `eps_baixo` (seed `10`): `m_pred=0.33 K` viola (`80.10 °C`, `40 s`), `m_pred=1.50 K` zera (`78.93 °C`, `0 s`) | Execução direta | `FECHADO` |
| **F-02** | `modelo_constelacao.py` usa réplicas estatísticas (`soc >= 0.80`, `tj_c < 76 °C`), não 22 EDOs | Inspeção direta | `PATCH_APLICADO` (documentado como fase 2) |
| **P2 (`R_int` RLS)** | `docs/prereg_rint.md` + `RintRLS` + testes unitários (`2 passed`) | — | `PATCH_APLICADO` (integração completa em malha fechada para fase 2) |

## 2. Verificação de Testes
- `test_contrato_parametros.py`: `34 passed, 2 skipped, 1 xpassed`
- `test_rint_rls.py`: `2 passed`
- `main.pdf`: compilado sem erros (`73 pages, 4.684.895 bytes`, `LATEX_EXIT=0`).
