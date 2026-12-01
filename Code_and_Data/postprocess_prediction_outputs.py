import argparse
import csv
import math
from pathlib import Path
from statistics import NormalDist


ID_COLUMNS = {
    "eid",
    "SubID",
    "subID",
    "Time",
    "Age",
    "Sex",
    "SITE",
    "Study",
    "Diagnosis",
    "dx",
    "Group",
    "SiteID",
    "RunID",
    "INDEX.ID",
    "INDEX.OB",
    "INDEX.TYPE",
}

NORMAL = NormalDist()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Post-process batch prediction outputs: q.wre NA->0, z-score table, and R2_wre table."
    )
    parser.add_argument(
        "--q-wre",
        required=True,
        help="Path to PREDICTION_Q_WRE.csv.",
    )
    parser.add_argument(
        "--summary",
        required=True,
        help="Path to batch SUMMARY.csv, used to find per-feature DATA.PRED.csv files.",
    )
    parser.add_argument(
        "--epsilon",
        type=float,
        default=1e-6,
        help="Clip q values into [epsilon, 1 - epsilon] before qnorm. Default: 1e-6.",
    )
    return parser.parse_args()


def is_missing_value(value: str) -> bool:
    if value is None:
        return True
    text = value.strip()
    if text == "":
        return True
    return text.upper() in {"NA", "N/A", "NAN", "NULL"}


def parse_float(value: str) -> float:
    if is_missing_value(value):
        return math.nan
    try:
        return float(value)
    except ValueError:
        return math.nan


def is_numeric_column(rows: list[dict[str, str]], column: str) -> bool:
    for row in rows:
        value = row.get(column, "")
        if is_missing_value(value):
            continue
        parsed = parse_float(value)
        if math.isnan(parsed):
            continue
    return True


def load_csv(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        return list(reader), list(reader.fieldnames or [])


def write_csv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def feature_columns(rows: list[dict[str, str]], fieldnames: list[str]) -> list[str]:
    return [
        column for column in fieldnames
        if column not in ID_COLUMNS and is_numeric_column(rows, column)
    ]


def postprocess_q_wre(
    rows: list[dict[str, str]],
    columns: list[str],
) -> int:
    replaced = 0
    for row in rows:
        for column in columns:
            if is_missing_value(row.get(column, "")):
                row[column] = "0"
                replaced += 1
    return replaced


def clip_probability(value: float, epsilon: float) -> float:
    return min(max(value, epsilon), 1.0 - epsilon)


def build_zscore_rows(
    q_rows: list[dict[str, str]],
    fieldnames: list[str],
    columns: list[str],
    epsilon: float,
) -> tuple[list[dict[str, str]], int, int, int]:
    z_rows = [row.copy() for row in q_rows]
    converted = 0
    clipped_low = 0
    clipped_high = 0

    for row in z_rows:
        for column in columns:
            q_value = parse_float(row.get(column, ""))
            if math.isnan(q_value):
                row[column] = ""
                continue

            clipped = clip_probability(q_value, epsilon)
            if clipped != q_value:
                if q_value < epsilon:
                    clipped_low += 1
                elif q_value > 1.0 - epsilon:
                    clipped_high += 1
            row[column] = f"{NORMAL.inv_cdf(clipped):.10g}"
            converted += 1

    return z_rows, converted, clipped_low, clipped_high


def finite_pairs(y: list[float], yhat: list[float]) -> tuple[list[float], list[float]]:
    pairs = [
        (a, b) for a, b in zip(y, yhat)
        if math.isfinite(a) and math.isfinite(b)
    ]
    if not pairs:
        return [], []
    yy, hh = zip(*pairs)
    return list(yy), list(hh)


def safe_sse(y: list[float], yhat: list[float]) -> float:
    return sum((a - b) ** 2 for a, b in zip(y, yhat))


def safe_sst(y: list[float]) -> float:
    if len(y) < 2:
        return math.nan
    mean_y = sum(y) / len(y)
    return sum((a - mean_y) ** 2 for a in y)


def safe_r2(y: list[float], yhat: list[float]) -> float:
    yy, hh = finite_pairs(y, yhat)
    if len(yy) < 2:
        return math.nan
    sst = safe_sst(yy)
    if not math.isfinite(sst) or sst == 0:
        return math.nan
    return 1.0 - safe_sse(yy, hh) / sst


def resolve_prediction_path(
    feature: str,
    prediction_csv_path: str,
    model_root: Path,
    novel_tag: str,
) -> Path | None:
    candidates = []
    if prediction_csv_path:
        candidates.append(Path(prediction_csv_path))
    candidates.append(model_root / feature / "NOVEL" / novel_tag / "DATA.PRED.csv")

    for candidate in candidates:
        if candidate.exists():
            return candidate
    return None


def compute_feature_r2(
    feature: str,
    prediction_csv_path: str,
    model_root: Path,
    novel_tag: str,
) -> dict[str, str]:
    path = resolve_prediction_path(feature, prediction_csv_path, model_root, novel_tag)
    if path is None:
        return r2_row(feature, "", "", "", "missing-prediction-csv")

    try:
        rows, fieldnames = load_csv(path)
    except UnicodeDecodeError as exc:
        return r2_row(feature, "", "", "", f"encoding-failed: {exc}")

    y_col = feature
    yhat_col = "PRED.m500.wre.original"
    if y_col not in fieldnames:
        return r2_row(feature, "", "", "", f"missing-column: {y_col}")
    if yhat_col not in fieldnames:
        return r2_row(feature, "", "", "", f"missing-column: {yhat_col}")

    y = [parse_float(row.get(y_col, "")) for row in rows]
    yhat = [parse_float(row.get(yhat_col, "")) for row in rows]
    yy, hh = finite_pairs(y, yhat)
    r2_value = safe_r2(yy, hh)
    sse_value = safe_sse(yy, hh) if yy else math.nan
    sst_value = safe_sst(yy) if yy else math.nan

    return r2_row(
        feature=feature,
        n_eval=str(len(yy)),
        r2_wre=format_float(r2_value),
        sse_wre=format_float(sse_value),
        error="",
        sst=format_float(sst_value),
    )


def r2_row(
    feature: str,
    n_eval: str,
    r2_wre: str,
    sse_wre: str,
    error: str,
    sst: str = "",
) -> dict[str, str]:
    return {
        "feature": feature,
        "n_eval": n_eval,
        "R2_wre": r2_wre,
        "SSE_wre": sse_wre,
        "SST": sst,
        "error": error,
    }


def format_float(value: float) -> str:
    if not math.isfinite(value):
        return ""
    return f"{value:.10g}"


def infer_model_root_and_tag(summary_path: Path) -> tuple[Path, str]:
    batch_dir = summary_path.parent
    novel_tag = batch_dir.name
    model_root = batch_dir.parent.parent
    return model_root, novel_tag


def build_r2_rows(summary_path: Path) -> list[dict[str, str]]:
    summary_rows, fieldnames = load_csv(summary_path)
    if "feature" not in fieldnames or "prediction_csv_path" not in fieldnames:
        raise RuntimeError("SUMMARY.csv must include feature and prediction_csv_path columns")

    model_root, novel_tag = infer_model_root_and_tag(summary_path)
    output_rows = []
    for row in summary_rows:
        if row.get("status", "") != "ok":
            output_rows.append(r2_row(row.get("feature", ""), "", "", "", "skipped-failed"))
            continue
        output_rows.append(
            compute_feature_r2(
                feature=row.get("feature", ""),
                prediction_csv_path=row.get("prediction_csv_path", ""),
                model_root=model_root,
                novel_tag=novel_tag,
            )
        )
    return output_rows


def main() -> None:
    args = parse_args()
    if not (0 < args.epsilon < 0.5):
        raise SystemExit("--epsilon must be between 0 and 0.5")

    q_wre_path = Path(args.q_wre).expanduser().resolve()
    summary_path = Path(args.summary).expanduser().resolve()
    output_dir = q_wre_path.parent
    zscore_path = output_dir / "PREDICTION_ZSCORE.csv"
    r2_path = output_dir / "PREDICTION_R2_WRE.csv"

    q_rows, q_fieldnames = load_csv(q_wre_path)
    q_columns = feature_columns(q_rows, q_fieldnames)
    replaced = postprocess_q_wre(q_rows, q_columns)
    write_csv(q_wre_path, q_rows, q_fieldnames)

    z_rows, converted, clipped_low, clipped_high = build_zscore_rows(
        q_rows=q_rows,
        fieldnames=q_fieldnames,
        columns=q_columns,
        epsilon=args.epsilon,
    )
    write_csv(zscore_path, z_rows, q_fieldnames)

    r2_rows = build_r2_rows(summary_path)
    write_csv(
        r2_path,
        r2_rows,
        ["feature", "n_eval", "R2_wre", "SSE_wre", "SST", "error"],
    )

    failed_r2 = sum(1 for row in r2_rows if row["error"])
    print(f"Post-processed q.wre CSV: {q_wre_path}")
    print(f"Rows: {len(q_rows)}")
    print(f"Feature columns checked: {len(q_columns)}")
    print(f"NA values replaced with 0: {replaced}")
    print(f"Wrote z-score CSV: {zscore_path}")
    print(f"Values converted to z-score: {converted}")
    print(f"Values clipped low: {clipped_low}")
    print(f"Values clipped high: {clipped_high}")
    print(f"Epsilon: {args.epsilon}")
    print(f"Wrote R2_wre CSV: {r2_path}")
    print(f"R2 feature rows: {len(r2_rows)}")
    print(f"R2 rows with errors: {failed_r2}")


if __name__ == "__main__":
    main()
