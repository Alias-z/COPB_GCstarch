# COPB Post-Publication Validation

This validation is a post-publication sensitivity layer. It does not replace the published analysis.

## Induction-Speed Synthesis

- Local workbook nonempty data rows: `320`.
- Rows with `Reference`: `320`.
- Rows after `Exp_CO2 < 600`: `310`.
- Complete cases for the original feature-importance columns: `259`.
- Complete-case species/references: `95` species, `53` references.

### Grouped CV Predicting `tgs90`

| Feature set | reference-group R2 | species-group R2 | reference RMSE | species RMSE |
|---|---:|---:|---:|---:|
| `all_including_tA90` | 0.53055 | 0.46919 | 13.71019 | 14.57878 |
| `tA90_only` | 0.48785 | 0.49366 | 14.32021 | 14.23877 |
| `all_excluding_tA90` | 0.09645 | 0.09588 | 19.0207 | 19.02668 |
| `intrinsic_excluding_tA90` | 0.12746 | 0.1538 | 18.69139 | 18.40713 |
| `gsw_ini_only` | -0.08049 | -0.0316 | 20.79984 | 20.3238 |
| `gsw_ratio_only` | -0.08977 | -0.03443 | 20.88895 | 20.35169 |
| `gsw_ini_plus_ratio` | -0.09946 | -0.04989 | 20.98161 | 20.5032 |
| `environment_only` | -0.05508 | 0.00273 | 20.55385 | 19.98276 |

### Correlations to `tgs90`

| Feature | raw Pearson r | between-species r | within-reference r |
|---|---:|---:|---:|
| `tA90` | 0.72117 | 0.69243 | 0.73154 |
| `gsw_ini` | -0.11938 | -0.17717 | -0.01812 |
| `gsw_ini_gsw_max_ratio` | -0.21312 | -0.3105 | -0.32501 |
| `gsw_max` | -0.07225 | -0.0417 | 0.11595 |
| `A_max` | -0.11833 | -0.04419 | 0.08144 |
| `low_light` | -0.24136 | -0.21124 | -0.06677 |
| `high_light` | -0.06556 | 0.03291 | 0.02259 |

## Guard-Cell Starch

- Nonempty starch rows: `1274`.
- Rows after original code filters: `310`.

| Species | cell p | cell BH p | image p | image BH p | cell n RL/RLBL | image n RL/RLBL |
|---|---:|---:|---:|---:|---:|---:|
| Arabidopsis thaliana | 0.00382 | 0.01529 | 0.04679 | 0.12316 | 40/40 | 20/20 |
| Brachypodium distachyon | 0.01465 | 0.0293 | 0.06158 | 0.12316 | 38/44 | 19/22 |
| Hordeum vulgare | 0.04949 | 0.04964 | 0.23242 | 0.23242 | 40/38 | 20/19 |
| Lactuca sativa | 0.04964 | 0.04964 | 0.14975 | 0.19966 | 32/38 | 16/19 |

## Interpretation

- `tA90` carries most of the validated `tgs90` prediction signal; it should be separated from intrinsic-trait models because it is another response-time outcome.
- The stronger initial-state metric is `gsw_ini / gsw_max`, not absolute `gsw_ini`. It has the more stable directional association with `tgs90`, especially between species and within references.
- The grouped-CV result does not support `gsw_ini / gsw_max` as a standalone linear predictor of `tgs90`; it supports the ratio as an important associated intrinsic trait that should be interpreted with `tA90`, lineage, protocol, and other stomatal traits.
- Therefore the post-publication validation weakens any wording that treats the ratio as independently sufficient, but it does not remove the biological conclusion that initial stomatal opening state relative to maximum conductance is a critical intrinsic axis.
- Starch statistics are sensitive to replicate unit. Image means should be the minimum unit unless plant/peel biological replicate IDs are available.
