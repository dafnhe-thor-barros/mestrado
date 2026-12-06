# Cofre Final v8 — R vs TEMS_RC3 (+OISL)

- **Seeds concluídas:** 50 (1000..1049) | **Órbitas por execução:** 30 | cenário `burst`, sensor `calibrado`.

| Controlador | `ti_Wh`/órb (média ± dp) | IC95% | `aux_shed` (Wh) máx | `SoC_min` mín | `Tj_max` máx (°C) | `t>80°C` máx (s) | ciclos/ano | `alpha_local` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| R | 32174.5 ± 194.3 | ±55.2 | 0.000 | 0.7000 | 73.91 | 0.0 | 1241.5 | 1.000 |
| TEMS_RC3_v3 | 32179.6 ± 194.9 | ±55.4 | 0.000 | 0.7000 | 74.31 | 0.0 | 1241.5 | 1.000 |
| TEMS_RC3_v8 | 32179.6 ± 194.9 | ±55.4 | 0.000 | 0.7000 | 74.31 | 0.0 | 1241.5 | 1.000 |
| TEMS_RC3_v8_OISL | 31064.6 ± 198.7 | ±56.5 | 0.000 | 0.7400 | 74.24 | 0.0 | 995.7 | 0.959 |

## Diferenças pareadas vs `R` (mesma seed)

| Controlador | Métrica | Δ médio | IC95% | Δ % vs R | p-valor |
|---|---|---:|---:|---:|---:|
| TEMS_RC3_v3 | ti_Wh_per_orb | 5.121 | ±0.794 | 0.02% | 1.92e-17 |
| TEMS_RC3_v3 | aux_shed_Wh | 0 | ±0 | nan% | nan |
| TEMS_RC3_v3 | cycles_eq_per_year | 0.006123 | ±0.00132 | 0.00% | 2.01e-12 |
| TEMS_RC3_v3 | soc_min | -8.882e-18 | ±1.78e-17 | -0.00% | 0.322 |
| TEMS_RC3_v3 | tj_max_C | 0.23 | ±0.0781 | 0.36% | 3.1e-07 |
| TEMS_RC3_v8 | ti_Wh_per_orb | 5.121 | ±0.794 | 0.02% | 1.92e-17 |
| TEMS_RC3_v8 | aux_shed_Wh | 0 | ±0 | nan% | nan |
| TEMS_RC3_v8 | cycles_eq_per_year | 0.006123 | ±0.00132 | 0.00% | 2.01e-12 |
| TEMS_RC3_v8 | soc_min | -8.882e-18 | ±1.78e-17 | -0.00% | 0.322 |
| TEMS_RC3_v8 | tj_max_C | 0.23 | ±0.0781 | 0.36% | 3.1e-07 |
| TEMS_RC3_v8_OISL | ti_Wh_per_orb | -1110 | ±4.35 | -3.45% | 4.9e-93 |
| TEMS_RC3_v8_OISL | aux_shed_Wh | 0 | ±0 | nan% | nan |
| TEMS_RC3_v8_OISL | cycles_eq_per_year | -245.8 | ±0.733 | -19.80% | 7.3e-99 |
| TEMS_RC3_v8_OISL | soc_min | 0.04329 | ±0.000493 | 6.18% | 2.39e-70 |
| TEMS_RC3_v8_OISL | tj_max_C | 0.0804 | ±0.131 | 0.13% | 0.223 |
