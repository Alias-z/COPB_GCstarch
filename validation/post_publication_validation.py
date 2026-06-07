#!/usr/bin/env python3
"""Post-publication validation for the COPB guard-cell starch paper.

This script intentionally does not replace the published Quarto/R analysis.
It adds an auditable validation layer around the two summarized workbooks:

1. Induction-speed synthesis:
   - row accounting for the published feature-importance analysis
   - grouped cross-validation by reference and species
   - tA90-included versus tA90-excluded feature sets

2. Guard-cell starch staining:
   - guard-cell-level Mann-Whitney tests matching the original analysis unit
   - image-mean Mann-Whitney tests using image as the minimum replicate unit
   - raw and BH-adjusted p-values

Dependencies: Python 3, numpy, scipy. No pandas/openpyxl dependency is used.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any
import xml.etree.ElementTree as ET

import numpy as np
from scipy import stats


XML_NS = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def _column_index(cell_ref: str) -> int | None:
    match = re.match(r"([A-Z]+)", cell_ref or "")
    if not match:
        return None
    idx = 0
    for char in match.group(1):
        idx = idx * 26 + ord(char) - ord("A") + 1
    return idx - 1


def _maybe_number(value: str | None) -> float | str | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text or text.upper() == "NA":
        return None
    try:
        return float(text)
    except ValueError:
        return text


def read_xlsx_first_sheet(path: Path) -> list[list[Any]]:
    """Read the first worksheet from an xlsx file with stdlib XML tools."""
    with zipfile.ZipFile(path) as archive:
        shared: list[str] = []
        try:
            root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            for item in root.findall("a:si", XML_NS):
                shared.append("".join(node.text or "" for node in item.findall(".//a:t", XML_NS)))
        except KeyError:
            pass

        root = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
        rows: list[list[Any]] = []
        for row in root.findall(".//a:sheetData/a:row", XML_NS):
            values: dict[int, Any] = {}
            for cell in row.findall("a:c", XML_NS):
                idx = _column_index(cell.attrib.get("r", ""))
                if idx is None:
                    continue
                cell_type = cell.attrib.get("t")
                value: Any = None
                if cell_type == "inlineStr":
                    value = "".join(node.text or "" for node in cell.findall(".//a:t", XML_NS))
                else:
                    node = cell.find("a:v", XML_NS)
                    if node is not None and node.text is not None:
                        value = shared[int(node.text)] if cell_type == "s" else _maybe_number(node.text)
                values[idx] = value
            if values:
                rows.append([values.get(i) for i in range(max(values) + 1)])
        return rows


def rows_to_records(rows: list[list[Any]], header_index: int, data_start: int) -> tuple[list[str], list[dict[str, Any]]]:
    headers: list[str] = []
    for idx, value in enumerate(rows[header_index]):
        label = "" if value is None else str(value).strip()
        headers.append(label if label else f"__blank_{idx}")

    records: list[dict[str, Any]] = []
    for row in rows[data_start:]:
        padded = list(row) + [None] * (len(headers) - len(row))
        record = {headers[i]: padded[i] if i < len(padded) else None for i in range(len(headers))}
        if any(value is not None and str(value).strip() for value in record.values()):
            records.append(record)
    return headers, records


def resolve_column(headers: list[str], *patterns: str) -> str:
    lowered = {header.lower(): header for header in headers}
    for pattern in patterns:
        pattern_lower = pattern.lower()
        for lower, original in lowered.items():
            if pattern_lower in lower:
                return original
    raise KeyError(f"Could not resolve column matching {patterns}")


def text(row: dict[str, Any], col: str) -> str:
    value = row.get(col)
    return "" if value is None else str(value).strip()


def number(row: dict[str, Any], col: str) -> float:
    value = row.get(col)
    if value is None:
        return float("nan")
    if isinstance(value, (int, float)):
        return float(value)
    try:
        candidate = str(value).strip()
        if not candidate or candidate.upper() == "NA":
            return float("nan")
        return float(candidate)
    except ValueError:
        return float("nan")


def finite(value: float) -> bool:
    return math.isfinite(float(value))


def safe(value: Any, digits: int = 5) -> Any:
    if value is None:
        return None
    if isinstance(value, dict):
        return {str(key): safe(val, digits) for key, val in value.items()}
    if isinstance(value, list):
        return [safe(item, digits) for item in value]
    if isinstance(value, tuple):
        return [safe(item, digits) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        value_float = float(value)
        if not math.isfinite(value_float):
            return None
        return round(value_float, digits)
    return value


def correlation(x_values: list[float], y_values: list[float]) -> dict[str, Any]:
    x = np.asarray(x_values, dtype=float)
    y = np.asarray(y_values, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 5 or np.std(x[mask]) == 0 or np.std(y[mask]) == 0:
        return {"n": int(mask.sum()), "pearson_r": None, "pearson_p": None, "spearman_r": None, "spearman_p": None}
    pearson_r, pearson_p = stats.pearsonr(x[mask], y[mask])
    spearman = stats.spearmanr(x[mask], y[mask])
    return {
        "n": int(mask.sum()),
        "pearson_r": safe(pearson_r),
        "pearson_p": safe(pearson_p, 6),
        "spearman_r": safe(spearman.correlation),
        "spearman_p": safe(spearman.pvalue, 6),
    }


def grouped_demeaned_correlation(
    rows: list[dict[str, Any]], group_col: str, x_col: str, y_col: str
) -> dict[str, Any]:
    groups: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for row in rows:
        group = text(row, group_col)
        x = number(row, x_col)
        y = number(row, y_col)
        if group and finite(x) and finite(y):
            groups[group].append((x, y))

    x_values: list[float] = []
    y_values: list[float] = []
    used_groups = 0
    for values in groups.values():
        if len(values) < 3:
            continue
        used_groups += 1
        x_mean = float(np.mean([pair[0] for pair in values]))
        y_mean = float(np.mean([pair[1] for pair in values]))
        x_values.extend([pair[0] - x_mean for pair in values])
        y_values.extend([pair[1] - y_mean for pair in values])

    result = correlation(x_values, y_values)
    result["groups_n_ge3"] = used_groups
    return result


def group_mean_rows(rows: list[dict[str, Any]], group_col: str, cols: list[str]) -> list[dict[str, Any]]:
    groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        group = text(row, group_col)
        if group:
            groups[group].append(row)

    output: list[dict[str, Any]] = []
    for group, group_rows in groups.items():
        record: dict[str, Any] = {group_col: group, "n": len(group_rows)}
        ok = True
        for col in cols:
            values = [number(row, col) for row in group_rows]
            values = [value for value in values if finite(value)]
            if not values:
                ok = False
                break
            record[col] = float(np.mean(values))
        if ok:
            output.append(record)
    return output


def one_hot_levels(rows: list[dict[str, Any]], categorical_features: list[str]) -> dict[str, list[str]]:
    levels: dict[str, list[str]] = {}
    for col in categorical_features:
        values = sorted({text(row, col) for row in rows if text(row, col)})
        levels[col] = values[1:] if len(values) > 1 else []
    return levels


def build_matrix(
    rows: list[dict[str, Any]],
    numeric_features: list[str],
    categorical_features: list[str],
    levels: dict[str, list[str]],
) -> np.ndarray:
    matrix: list[list[float]] = []
    for row in rows:
        values = [number(row, col) for col in numeric_features]
        for col in categorical_features:
            current = text(row, col)
            values.extend(1.0 if current == level else 0.0 for level in levels.get(col, []))
        matrix.append(values)
    return np.asarray(matrix, dtype=float)


def ridge_predict(
    train_rows: list[dict[str, Any]],
    test_rows: list[dict[str, Any]],
    numeric_features: list[str],
    categorical_features: list[str],
    target_col: str,
    alpha: float = 5.0,
) -> tuple[np.ndarray, np.ndarray]:
    levels = one_hot_levels(train_rows, categorical_features)
    x_train = build_matrix(train_rows, numeric_features, categorical_features, levels)
    x_test = build_matrix(test_rows, numeric_features, categorical_features, levels)
    y_train = np.asarray([number(row, target_col) for row in train_rows], dtype=float)
    y_test = np.asarray([number(row, target_col) for row in test_rows], dtype=float)

    means = np.nanmean(x_train, axis=0)
    scales = np.nanstd(x_train, axis=0)
    scales[~np.isfinite(scales) | (scales == 0)] = 1.0
    x_train = (x_train - means) / scales
    x_test = (x_test - means) / scales

    x_train = np.column_stack([np.ones(len(x_train)), x_train])
    x_test = np.column_stack([np.ones(len(x_test)), x_test])
    if not np.isfinite(x_train).all() or not np.isfinite(x_test).all() or not np.isfinite(y_train).all():
        raise ValueError("Non-finite values reached ridge regression after complete-case filtering.")

    ridge_rows = np.sqrt(alpha) * np.eye(x_train.shape[1])
    ridge_rows[0, 0] = 0.0
    augmented_x = np.vstack([x_train, ridge_rows])
    augmented_y = np.concatenate([y_train, np.zeros(x_train.shape[1])])
    with np.errstate(all="ignore"):
        beta = np.linalg.lstsq(augmented_x, augmented_y, rcond=None)[0]
        prediction = x_test @ beta
    if not np.isfinite(beta).all() or not np.isfinite(prediction).all():
        raise ValueError("Ridge regression produced non-finite coefficients or predictions.")
    return y_test, prediction


def random_folds(n_rows: int, k: int, seed: int) -> list[list[int]]:
    indices = list(range(n_rows))
    random.Random(seed).shuffle(indices)
    folds = [[] for _ in range(k)]
    for i, idx in enumerate(indices):
        folds[i % k].append(idx)
    return folds


def grouped_folds(rows: list[dict[str, Any]], group_col: str, k: int) -> list[list[int]]:
    groups: dict[str, list[int]] = defaultdict(list)
    for idx, row in enumerate(rows):
        groups[text(row, group_col)].append(idx)

    folds = [[] for _ in range(k)]
    sizes = [0 for _ in range(k)]
    for _, indices in sorted(groups.items(), key=lambda item: len(item[1]), reverse=True):
        fold_idx = min(range(k), key=lambda i: sizes[i])
        folds[fold_idx].extend(indices)
        sizes[fold_idx] += len(indices)
    return folds


def regression_metrics(y_true: list[float], y_pred: list[float]) -> dict[str, Any]:
    y = np.asarray(y_true, dtype=float)
    pred = np.asarray(y_pred, dtype=float)
    mask = np.isfinite(y) & np.isfinite(pred)
    y = y[mask]
    pred = pred[mask]
    if len(y) == 0:
        return {"n": 0, "r2": None, "rmse": None, "mae": None, "spearman_r": None}
    sse = float(np.sum((y - pred) ** 2))
    sst = float(np.sum((y - np.mean(y)) ** 2))
    r2 = None if sst <= 0 else 1.0 - sse / sst
    spearman_r = None
    if len(y) >= 5 and np.std(y) > 0 and np.std(pred) > 0:
        spearman_r = float(stats.spearmanr(y, pred).correlation)
    return {
        "n": int(len(y)),
        "r2": safe(r2),
        "rmse": safe(math.sqrt(sse / len(y))),
        "mae": safe(float(np.mean(np.abs(y - pred)))),
        "spearman_r": safe(spearman_r),
    }


def cross_validate(
    rows: list[dict[str, Any]],
    feature_set: dict[str, list[str]],
    target_col: str,
    scheme: str,
    repeats: int = 1,
) -> dict[str, Any]:
    y_values: list[float] = []
    predictions: list[float] = []
    fold_sizes: list[int] = []

    if scheme == "random_5fold":
        fold_sets = [random_folds(len(rows), 5, 123 + repeat) for repeat in range(repeats)]
    elif scheme == "grouped_by_reference_5fold":
        fold_sets = [grouped_folds(rows, "Reference", 5)]
    elif scheme == "grouped_by_species_5fold":
        fold_sets = [grouped_folds(rows, "Scientific name", 5)]
    else:
        raise ValueError(f"Unknown CV scheme: {scheme}")

    for folds in fold_sets:
        for test_indices in folds:
            test_index_set = set(test_indices)
            train_indices = [idx for idx in range(len(rows)) if idx not in test_index_set]
            y_test, pred = ridge_predict(
                [rows[idx] for idx in train_indices],
                [rows[idx] for idx in test_indices],
                feature_set["numeric"],
                feature_set["categorical"],
                target_col,
            )
            y_values.extend(y_test.tolist())
            predictions.extend(pred.tolist())
            fold_sizes.append(len(test_indices))

    result = regression_metrics(y_values, predictions)
    result["fold_sizes"] = fold_sizes
    return result


def bh_adjust(p_values: list[float | None]) -> list[float | None]:
    p_array = np.asarray([np.nan if value is None else float(value) for value in p_values], dtype=float)
    output: list[float | None] = [None] * len(p_values)
    valid_indices = np.where(np.isfinite(p_array))[0]
    if len(valid_indices) == 0:
        return output

    ordered = valid_indices[np.argsort(p_array[valid_indices])]
    running = 1.0
    adjusted_by_rank = np.empty(len(ordered))
    for reverse_rank, original_idx in enumerate(ordered[::-1], start=1):
        rank = len(ordered) - reverse_rank + 1
        running = min(running, float(p_array[original_idx]) * len(ordered) / rank)
        adjusted_by_rank[rank - 1] = running
    for rank, original_idx in enumerate(ordered):
        output[original_idx] = float(adjusted_by_rank[rank])
    return output


def cliffs_delta(x_values: list[float], y_values: list[float]) -> float | None:
    if not x_values or not y_values:
        return None
    greater = 0
    lower = 0
    for x in x_values:
        for y in y_values:
            if x > y:
                greater += 1
            elif x < y:
                lower += 1
    return (greater - lower) / (len(x_values) * len(y_values))


def image_base(image_name: str) -> str:
    base = str(image_name or "").strip()
    base = re.sub(r"\s*(?:GC|gc|Guard cell|guard cell)\s*[-_#:]?\s*\d+\s*$", "", base)
    base = re.sub(r"\s*[_-]?\s*cell\s*\d+\s*$", "", base, flags=re.I)
    return base


def validate_induction_table(data_dir: Path) -> dict[str, Any]:
    workbook = data_dir / "Supplementary dataset_1_induction_speed_multiple_species.xlsx"
    rows = read_xlsx_first_sheet(workbook)
    headers, records = rows_to_records(rows, header_index=1, data_start=2)

    cols = {
        "reference": resolve_column(headers, "Reference"),
        "species": resolve_column(headers, "Scientific name"),
        "common": resolve_column(headers, "Common name"),
        "crop": resolve_column(headers, "Crop"),
        "category": resolve_column(headers, "Category"),
        "pathway": resolve_column(headers, "Photosynthetic pathway"),
        "climate": resolve_column(headers, "Climate"),
        "a_over_gsw": resolve_column(headers, "Amax/gswmax"),
        "a_max": resolve_column(headers, "A_max"),
        "gsw_ini": resolve_column(headers, "gsw_ini ("),
        "gsw_max": resolve_column(headers, "gsw_max"),
        "gsw_ratio": resolve_column(headers, "gsw_ini / gsw_max"),
        "tA90": resolve_column(headers, "tA90"),
        "tgs90": resolve_column(headers, "tgs90"),
        "low_light": resolve_column(headers, "Low light intensity"),
        "high_light": resolve_column(headers, "High light intensity"),
        "co2": resolve_column(headers, "Exp_CO2"),
        "temperature": resolve_column(headers, "Exp_Temperature"),
    }

    normalized_records: list[dict[str, Any]] = []
    for record in records:
        normalized_records.append(
            {
                "Reference": text(record, cols["reference"]),
                "Scientific name": text(record, cols["species"]),
                "Common name": text(record, cols["common"]),
                "Crop": text(record, cols["crop"]),
                "Category": text(record, cols["category"]),
                "Photosynthetic pathway": text(record, cols["pathway"]),
                "Climate": text(record, cols["climate"]),
                "Amax/gswmax": number(record, cols["a_over_gsw"]),
                "A_max": number(record, cols["a_max"]),
                "gsw_ini": number(record, cols["gsw_ini"]),
                "gsw_max": number(record, cols["gsw_max"]),
                "gsw_ini_gsw_max_ratio": number(record, cols["gsw_ratio"]),
                "tA90": number(record, cols["tA90"]),
                "tgs90": number(record, cols["tgs90"]),
                "low_light": number(record, cols["low_light"]),
                "high_light": number(record, cols["high_light"]),
                "Exp_CO2": number(record, cols["co2"]),
                "Exp_Temperature": number(record, cols["temperature"]),
            }
        )

    with_reference = [row for row in normalized_records if row["Reference"]]
    filtered = [row for row in with_reference if finite(row["Exp_CO2"]) and row["Exp_CO2"] < 600]

    categorical_cols = ["Category", "Photosynthetic pathway", "Climate"]
    numeric_cols = [
        "Amax/gswmax",
        "A_max",
        "gsw_ini",
        "gsw_max",
        "gsw_ini_gsw_max_ratio",
        "tA90",
        "tgs90",
        "low_light",
        "high_light",
        "Exp_CO2",
        "Exp_Temperature",
    ]
    complete = [
        row
        for row in filtered
        if all(text(row, col) for col in categorical_cols) and all(finite(number(row, col)) for col in numeric_cols)
    ]

    missing_counts: dict[str, int] = {}
    for col in categorical_cols:
        missing_counts[col] = sum(1 for row in filtered if not text(row, col))
    for col in numeric_cols:
        missing_counts[col] = sum(1 for row in filtered if not finite(number(row, col)))

    predictor_numeric = [col for col in numeric_cols if col != "tgs90"]
    feature_sets = {
        "all_including_tA90": {"numeric": predictor_numeric, "categorical": categorical_cols},
        "all_excluding_tA90": {"numeric": [col for col in predictor_numeric if col != "tA90"], "categorical": categorical_cols},
        "tA90_only": {"numeric": ["tA90"], "categorical": []},
        "gsw_ini_only": {"numeric": ["gsw_ini"], "categorical": []},
        "gsw_ratio_only": {"numeric": ["gsw_ini_gsw_max_ratio"], "categorical": []},
        "gsw_ini_plus_ratio": {"numeric": ["gsw_ini", "gsw_ini_gsw_max_ratio"], "categorical": []},
        "intrinsic_excluding_tA90": {
            "numeric": ["Amax/gswmax", "A_max", "gsw_ini", "gsw_max", "gsw_ini_gsw_max_ratio"],
            "categorical": ["Category", "Photosynthetic pathway"],
        },
        "environment_only": {
            "numeric": ["low_light", "high_light", "Exp_CO2", "Exp_Temperature"],
            "categorical": ["Climate"],
        },
    }

    cv_results: dict[str, Any] = {}
    for name, feature_set in feature_sets.items():
        cv_results[name] = {
            "random_5fold_repeated20": cross_validate(complete, feature_set, "tgs90", "random_5fold", repeats=20),
            "grouped_by_reference_5fold": cross_validate(complete, feature_set, "tgs90", "grouped_by_reference_5fold"),
            "grouped_by_species_5fold": cross_validate(complete, feature_set, "tgs90", "grouped_by_species_5fold"),
        }

    correlation_features = ["tA90", "gsw_ini", "gsw_ini_gsw_max_ratio", "gsw_max", "A_max", "low_light", "high_light", "Exp_Temperature"]
    correlations: dict[str, Any] = {}
    for feature in correlation_features:
        species_mean = group_mean_rows(filtered, "Scientific name", [feature, "tgs90"])
        correlations[feature] = {
            "raw": correlation([number(row, feature) for row in filtered], [number(row, "tgs90") for row in filtered]),
            "between_species_means": correlation(
                [number(row, feature) for row in species_mean],
                [number(row, "tgs90") for row in species_mean],
            ),
            "within_reference_demeaned": grouped_demeaned_correlation(filtered, "Reference", feature, "tgs90"),
        }

    elevated_co2_rows = [
        {
            "Reference": row["Reference"],
            "Scientific name": row["Scientific name"],
            "Common name": row["Common name"],
            "Exp_CO2": safe(row["Exp_CO2"]),
            "tgs90": safe(row["tgs90"]),
        }
        for row in with_reference
        if finite(row["Exp_CO2"]) and row["Exp_CO2"] >= 600
    ]

    return {
        "input": str(workbook),
        "row_accounting": {
            "nonempty_data_rows": len(records),
            "rows_with_reference": len(with_reference),
            "rows_removed_by_co2_filter": len(elevated_co2_rows),
            "rows_after_reference_and_co2_filter": len(filtered),
            "complete_cases_for_original_feature_importance_columns": len(complete),
            "species_after_filter": len({row["Scientific name"] for row in filtered if row["Scientific name"]}),
            "species_complete_case": len({row["Scientific name"] for row in complete if row["Scientific name"]}),
            "references_after_filter": len({row["Reference"] for row in filtered if row["Reference"]}),
            "references_complete_case": len({row["Reference"] for row in complete if row["Reference"]}),
        },
        "missing_counts_after_filter": missing_counts,
        "excluded_elevated_co2_rows": elevated_co2_rows,
        "top_species_counts_after_filter": Counter(row["Scientific name"] for row in filtered).most_common(10),
        "top_reference_counts_after_filter": Counter(row["Reference"] for row in filtered).most_common(10),
        "correlations_to_tgs90": correlations,
        "ridge_cv_predicting_tgs90": cv_results,
    }


def validate_starch_table(data_dir: Path) -> dict[str, Any]:
    workbook = data_dir / "Starch_area_summary.xlsx"
    rows = read_xlsx_first_sheet(workbook)
    headers, records = rows_to_records(rows, header_index=0, data_start=1)

    cols = {
        "species": resolve_column(headers, "Species"),
        "common": resolve_column(headers, "Common name"),
        "treatment": resolve_column(headers, "Treatment"),
        "image": resolve_column(headers, "image name"),
        "ratio": resolve_column(headers, "starch guard cell area ratio"),
    }
    keep_species = {
        "Arabidopsis thaliana",
        "Lactuca sativa",
        "Hordeum vulgare",
        "Brachypodium distachyon",
    }
    filtered: list[dict[str, Any]] = []
    for record in records:
        species = text(record, cols["species"])
        treatment = text(record, cols["treatment"])
        ratio = number(record, cols["ratio"])
        if species in keep_species and treatment != "EON" and finite(ratio):
            filtered.append(
                {
                    "Species": species,
                    "Common name": text(record, cols["common"]),
                    "Treatment": treatment,
                    "image name": text(record, cols["image"]),
                    "ratio": ratio,
                }
            )

    species_results: dict[str, Any] = {}
    cell_p_values: list[float | None] = []
    image_p_values: list[float | None] = []

    for species in sorted(keep_species):
        species_rows = [row for row in filtered if row["Species"] == species and row["Treatment"] in {"RL", "RLBL"}]
        cell_values = {
            treatment: [row["ratio"] for row in species_rows if row["Treatment"] == treatment]
            for treatment in ["RL", "RLBL"]
        }
        cell_p = None
        cell_delta = None
        if len(cell_values["RL"]) >= 3 and len(cell_values["RLBL"]) >= 3:
            cell_test = stats.mannwhitneyu(cell_values["RL"], cell_values["RLBL"], alternative="two-sided")
            cell_p = float(cell_test.pvalue)
            cell_delta = cliffs_delta(cell_values["RLBL"], cell_values["RL"])

        image_groups: dict[tuple[str, str], list[float]] = defaultdict(list)
        for row in species_rows:
            image_groups[(row["Treatment"], image_base(row["image name"]))].append(row["ratio"])
        image_values: dict[str, list[float]] = {"RL": [], "RLBL": []}
        cells_per_image: dict[str, list[int]] = {"RL": [], "RLBL": []}
        for (treatment, _), values in image_groups.items():
            if treatment in image_values and values:
                image_values[treatment].append(float(np.mean(values)))
                cells_per_image[treatment].append(len(values))

        image_p = None
        image_delta = None
        if len(image_values["RL"]) >= 3 and len(image_values["RLBL"]) >= 3:
            image_test = stats.mannwhitneyu(image_values["RL"], image_values["RLBL"], alternative="two-sided")
            image_p = float(image_test.pvalue)
            image_delta = cliffs_delta(image_values["RLBL"], image_values["RL"])

        cell_p_values.append(cell_p)
        image_p_values.append(image_p)
        species_results[species] = {
            "cell_n_RL": len(cell_values["RL"]),
            "cell_n_RLBL": len(cell_values["RLBL"]),
            "image_n_RL": len(image_values["RL"]),
            "image_n_RLBL": len(image_values["RLBL"]),
            "median_cells_per_image_RL": safe(float(np.median(cells_per_image["RL"])) if cells_per_image["RL"] else None),
            "median_cells_per_image_RLBL": safe(float(np.median(cells_per_image["RLBL"])) if cells_per_image["RLBL"] else None),
            "median_cell_RL": safe(float(np.median(cell_values["RL"])) if cell_values["RL"] else None),
            "median_cell_RLBL": safe(float(np.median(cell_values["RLBL"])) if cell_values["RLBL"] else None),
            "median_image_mean_RL": safe(float(np.median(image_values["RL"])) if image_values["RL"] else None),
            "median_image_mean_RLBL": safe(float(np.median(image_values["RLBL"])) if image_values["RLBL"] else None),
            "cell_level_mannwhitney_p": safe(cell_p, 6),
            "cell_level_cliffs_delta_RLBL_gt_RL": safe(cell_delta),
            "image_mean_mannwhitney_p": safe(image_p, 6),
            "image_mean_cliffs_delta_RLBL_gt_RL": safe(image_delta),
        }

    cell_bh = bh_adjust(cell_p_values)
    image_bh = bh_adjust(image_p_values)
    for idx, species in enumerate(sorted(keep_species)):
        species_results[species]["cell_level_BH_p"] = safe(cell_bh[idx], 6)
        species_results[species]["image_mean_BH_p"] = safe(image_bh[idx], 6)

    return {
        "input": str(workbook),
        "row_accounting": {
            "nonempty_data_rows": len(records),
            "rows_after_original_code_filters": len(filtered),
        },
        "species_results": species_results,
    }


def write_markdown(results: dict[str, Any], path: Path) -> None:
    induction = results["induction_speed"]
    starch = results["starch"]
    row = induction["row_accounting"]
    cv = induction["ridge_cv_predicting_tgs90"]
    corr = induction["correlations_to_tgs90"]

    lines = [
        "# COPB Post-Publication Validation",
        "",
        "This validation is a post-publication sensitivity layer. It does not replace the published analysis.",
        "",
        "## Induction-Speed Synthesis",
        "",
        f"- Local workbook nonempty data rows: `{row['nonempty_data_rows']}`.",
        f"- Rows with `Reference`: `{row['rows_with_reference']}`.",
        f"- Rows after `Exp_CO2 < 600`: `{row['rows_after_reference_and_co2_filter']}`.",
        f"- Complete cases for the original feature-importance columns: `{row['complete_cases_for_original_feature_importance_columns']}`.",
        f"- Complete-case species/references: `{row['species_complete_case']}` species, `{row['references_complete_case']}` references.",
        "",
        "### Grouped CV Predicting `tgs90`",
        "",
        "| Feature set | reference-group R2 | species-group R2 | reference RMSE | species RMSE |",
        "|---|---:|---:|---:|---:|",
    ]
    for key in [
        "all_including_tA90",
        "tA90_only",
        "all_excluding_tA90",
        "intrinsic_excluding_tA90",
        "gsw_ini_only",
        "gsw_ratio_only",
        "gsw_ini_plus_ratio",
        "environment_only",
    ]:
        reference = cv[key]["grouped_by_reference_5fold"]
        species = cv[key]["grouped_by_species_5fold"]
        lines.append(
            f"| `{key}` | {reference['r2']} | {species['r2']} | {reference['rmse']} | {species['rmse']} |"
        )

    lines.extend(
        [
            "",
            "### Correlations to `tgs90`",
            "",
            "| Feature | raw Pearson r | between-species r | within-reference r |",
            "|---|---:|---:|---:|",
        ]
    )
    for key in ["tA90", "gsw_ini", "gsw_ini_gsw_max_ratio", "gsw_max", "A_max", "low_light", "high_light"]:
        feature = corr[key]
        lines.append(
            f"| `{key}` | {feature['raw']['pearson_r']} | {feature['between_species_means']['pearson_r']} | {feature['within_reference_demeaned']['pearson_r']} |"
        )

    lines.extend(
        [
            "",
            "## Guard-Cell Starch",
            "",
            f"- Nonempty starch rows: `{starch['row_accounting']['nonempty_data_rows']}`.",
            f"- Rows after original code filters: `{starch['row_accounting']['rows_after_original_code_filters']}`.",
            "",
            "| Species | cell p | cell BH p | image p | image BH p | cell n RL/RLBL | image n RL/RLBL |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for species, values in starch["species_results"].items():
        lines.append(
            f"| {species} | {values['cell_level_mannwhitney_p']} | {values['cell_level_BH_p']} | "
            f"{values['image_mean_mannwhitney_p']} | {values['image_mean_BH_p']} | "
            f"{values['cell_n_RL']}/{values['cell_n_RLBL']} | {values['image_n_RL']}/{values['image_n_RLBL']} |"
        )

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "- `tA90` carries most of the validated `tgs90` prediction signal; it should be separated from intrinsic-trait models because it is another response-time outcome.",
            "- The stronger initial-state metric is `gsw_ini / gsw_max`, not absolute `gsw_ini`. It has the more stable directional association with `tgs90`, especially between species and within references.",
            "- The grouped-CV result does not support `gsw_ini / gsw_max` as a standalone linear predictor of `tgs90`; it supports the ratio as an important associated intrinsic trait that should be interpreted with `tA90`, lineage, protocol, and other stomatal traits.",
            "- Therefore the post-publication validation weakens any wording that treats the ratio as independently sufficient, but it does not remove the biological conclusion that initial stomatal opening state relative to maximum conductance is a critical intrinsic axis.",
            "- Starch statistics are sensitive to replicate unit. Image means should be the minimum unit unless plant/peel biological replicate IDs are available.",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--outdir", type=Path, default=None)
    args = parser.parse_args()

    repo = args.repo.resolve()
    data_dir = repo / "data"
    outdir = args.outdir or repo / "validation" / "outputs"
    outdir.mkdir(parents=True, exist_ok=True)

    results = {
        "metadata": {
            "repo": str(repo),
            "purpose": "post-publication validation; does not replace published analysis",
            "method_note": "Direct XLSX parsing plus numpy/scipy; no pandas/openpyxl/R dependency.",
        },
        "induction_speed": validate_induction_table(data_dir),
        "starch": validate_starch_table(data_dir),
    }

    json_path = outdir / "copb_post_publication_validation.json"
    md_path = outdir / "COPB_POST_PUBLICATION_VALIDATION.md"
    json_path.write_text(json.dumps(safe(results), indent=2), encoding="utf-8")
    write_markdown(safe(results), md_path)
    print(f"Wrote {json_path}")
    print(f"Wrote {md_path}")


if __name__ == "__main__":
    main()
