# Pré-Registro: Estimador Online de $R_{\text{int}}$ via RLS (P2)

**Data:** 2026-12-06 | **Branch:** `qualificacao-v2-fase8` | **Contrato base:** `PROJETO_1P0` (`0392497CDC09E2D5`)

## 1. Hipóteses
- **H1:** O estimador RLS escalar com fator de esquecimento $\lambda \in [0.95, 0.995]$ e guarda de excitação persistente converge para $R_{\text{int}}$ verdadeiro sob ruído ($\sigma_{T_j}=0{,}5\text{ K}$, $\sigma_{\text{RTD}}=0{,}05\text{ K}$) e degrau de $R_{\text{int}}$.
- **H2:** A atualização de $\hat{R}_{\text{int}}$ no `RC3` elimina violações térmicas em `r_int_alto` ($0{,}12\text{ K/W}$) e `r_int_muito_alto` ($0{,}16\text{ K/W}$) sem perda de vazão $> 0{,}5\text{ p.p.}$ no `nominal`/`burst`.

## 2. Especificação do Estimador
- Modelo por módulo: $y = P_{\text{mod}} - C_{\text{mod}}\frac{\Delta T_j}{\Delta t} = g \cdot (T_j - T_{\text{raiz}})$, com $g = 1/R_{\text{int}}$.
- Guarda de excitação persistente: atualiza apenas se $|T_j - T_{\text{raiz}}| \ge 2{,}0\text{ K}$.
- Limites físicos: $\hat{R} \in [0{,}8,\, 2{,}5] \cdot R_{\text{nom}}$ ($R_{\text{nom}} = 0{,}08\text{ K/W}$).
- Inicialização: $\hat{R}_0 = R_{\text{nom}}$.
