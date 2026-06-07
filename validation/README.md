# COPB post-publication validation

This folder is a post-publication validation layer for the published COPB guard-cell starch paper. It does not replace the published Quarto/R workflow in the repository root.

Run from the repository root:

```bash
python validation/post_publication_validation.py
```

The script reads:

- `data/Supplementary dataset_1_induction_speed_multiple_species.xlsx`
- `data/Starch_area_summary.xlsx`

It writes:

- `validation/outputs/copb_post_publication_validation.json`
- `validation/outputs/COPB_POST_PUBLICATION_VALIDATION.md`

The validation checks:

- induction table row accounting and complete-case counts
- grouped ridge cross-validation for `tgs90`
- `tA90`-included versus `tA90`-excluded feature sets
- guard-cell-level versus image-mean starch tests
- raw and BH-adjusted starch p-values

