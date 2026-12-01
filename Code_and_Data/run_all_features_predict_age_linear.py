import argparse
import csv
import os
import shutil
import subprocess
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path


"""
Run age-linear prediction for all trained features under a model group.

Examples:
python3 Code_and_Data/run_all_features_predict_age_linear.py --model-group aging/Chinese_model --csv aging/Chinese_model/all_test_subsamples_harmonized.csv --tag test_predict
python3 Code_and_Data/run_all_features_predict_age_linear.py --model-group aging/Chinese_model --csv aging/Chinese_model/all_patients_subsamples_harmonized.csv --tag patients_predict --feature-jobs 4
"""


SCRIPT_PATH = Path(__file__).resolve()
CODE_DIR = SCRIPT_PATH.parent
REPO_DIR = CODE_DIR.parent

REQUIRED_MODEL_FILES = ("SUBSET.rds", "MODEL.rds", "FIT.EXTRACT.rds")
ID_COLUMNS = (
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
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="对 age-linear aging 模型下所有已训练特征批量做预测。"
    )
    parser.add_argument(
        "--model-group",
        required=True,
        help="模型分组名，例如 aging/Chinese_model 或 aging/Western_comparison_model。",
    )
    parser.add_argument(
        "--csv",
        required=True,
        help="待预测 CSV 路径；相对路径优先相对当前目录解析，其次相对仓库根目录解析。",
    )
    parser.add_argument(
        "--tag",
        help="预测结果标签；默认使用输入 CSV 文件名（不带扩展名）。",
    )
    parser.add_argument(
        "--feature-jobs",
        type=int,
        default=1,
        help="特征级并发数，默认 1。",
    )
    parser.add_argument(
        "--feature",
        action="append",
        dest="features",
        help="显式指定要预测的 feature；可重复传入多次。未提供时默认运行所有已训练且在 CSV 中存在的特征。",
    )
    return parser.parse_args()


def resolve_path(raw_path: str) -> Path:
    candidate = Path(raw_path).expanduser()
    if candidate.is_absolute():
        return candidate.resolve()

    for path in (Path.cwd() / candidate, REPO_DIR / candidate):
        if path.exists():
            return path.resolve()
    raise FileNotFoundError(f"路径不存在: {raw_path}")


def default_tag(csv_path: Path) -> str:
    return csv_path.stem


def model_root_for_group(model_group: str) -> Path:
    return (REPO_DIR / "Code_and_Data" / "Model" / Path(model_group)).resolve()


def load_csv_header(csv_path: Path) -> list[str]:
    with csv_path.open(newline="", encoding="utf-8-sig") as handle:
        return next(csv.reader(handle))


def is_complete_feature_dir(path: Path) -> bool:
    return path.is_dir() and all((path / name).exists() for name in REQUIRED_MODEL_FILES)


def list_trained_features(model_root: Path) -> list[str]:
    if not model_root.exists():
        raise FileNotFoundError(f"模型目录不存在: {model_root}")

    features = []
    for child in sorted(model_root.iterdir(), key=lambda item: item.name):
        if child.name.startswith("_"):
            continue
        if is_complete_feature_dir(child):
            features.append(child.name)
    return features


def select_features(
    trained_features: list[str],
    csv_header: list[str],
    requested_features: list[str] | None,
) -> list[str]:
    trained_set = set(trained_features)
    header_set = set(csv_header)

    if requested_features:
        selected = []
        seen = set()
        for feature in requested_features:
            if feature not in seen:
                selected.append(feature)
                seen.add(feature)

        missing_models = [feature for feature in selected if feature not in trained_set]
        if missing_models:
            raise ValueError(
                "以下特征没有对应训练模型: " + ", ".join(missing_models)
            )

        missing_columns = [feature for feature in selected if feature not in header_set]
        if missing_columns:
            raise ValueError(
                "以下特征不在输入 CSV 中: " + ", ".join(missing_columns)
            )

        return selected

    return [feature for feature in trained_features if feature in header_set]


def find_rscript() -> str:
    env_rscript = os.environ.get("RSCRIPT_BIN")
    if env_rscript:
        for candidate in (env_rscript, git_bash_to_windows_path(env_rscript)):
            if candidate and Path(candidate).exists():
                return candidate

    rscript = shutil.which("Rscript")
    if rscript:
        return rscript

    macos_rscript = Path("/Library/Frameworks/R.framework/Resources/bin/Rscript")
    if macos_rscript.exists():
        return str(macos_rscript)

    raise RuntimeError("没有找到 Rscript。请设置 RSCRIPT_BIN。")


def git_bash_to_windows_path(path: str) -> str:
    if os.name != "nt":
        return path
    if len(path) >= 4 and path[0] == "/" and path[2] == "/" and path[1].isalpha():
        return f"{path[1].upper()}:{path[2:]}"
    return path


def summary_dir_for_tag(model_root: Path, tag: str) -> Path:
    return model_root / "_NOVEL_BATCH" / tag


def write_summary(summary_path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "feature",
        "status",
        "rows_written",
        "returncode",
        "prediction_csv_path",
        "metadata_path",
        "log_path",
        "encoding_status",
        "aggregate_status",
        "error",
    ]
    write_dict_csv(summary_path, rows, fieldnames)


def write_dict_csv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def extract_rows_written(stdout_text: str) -> str:
    for line in stdout_text.splitlines():
        if line.startswith("Rows written:"):
            return line.split(":", 1)[1].strip()
    return ""


def run_single_feature(
    rscript: str,
    model_group: str,
    csv_path: Path,
    tag: str,
    feature: str,
    log_dir: Path,
) -> dict[str, str]:
    cmd = [
        rscript,
        str(CODE_DIR / "Tutorial.calc-novel_age-linear.r"),
        model_group,
        feature,
        str(csv_path),
        tag,
    ]
    proc = subprocess.run(
        cmd,
        cwd=REPO_DIR,
        capture_output=True,
        text=True,
        check=False,
    )

    log_path = log_dir / f"{feature}.log"
    log_text = []
    if proc.stdout:
        log_text.append(proc.stdout.rstrip())
    if proc.stderr:
        log_text.append(proc.stderr.rstrip())
    log_path.write_text("\n\n".join(part for part in log_text if part), encoding="utf-8")

    metadata_path = (
        model_root_for_group(model_group) / feature / "NOVEL" / tag / "METADATA.rds"
    )
    prediction_csv_path = (
        model_root_for_group(model_group) / feature / "NOVEL" / tag / "DATA.PRED.csv"
    )

    error_text = ""
    if proc.returncode != 0:
        error_text = (proc.stderr or proc.stdout or "").strip().splitlines()[-1] if (proc.stderr or proc.stdout) else ""

    return {
        "feature": feature,
        "status": "ok" if proc.returncode == 0 else "failed",
        "rows_written": extract_rows_written(proc.stdout),
        "returncode": str(proc.returncode),
        "prediction_csv_path": str(prediction_csv_path) if prediction_csv_path.exists() else "",
        "metadata_path": str(metadata_path) if metadata_path.exists() else "",
        "log_path": str(log_path),
        "encoding_status": check_utf8_file(prediction_csv_path),
        "aggregate_status": "",
        "error": error_text,
    }


def check_utf8_file(path: Path) -> str:
    if not path or not path.exists():
        return "missing"
    try:
        path.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError as exc:
        return f"failed: {exc}"
    return "ok"


def read_csv_rows(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        return list(reader), list(reader.fieldnames or [])


def q_wre_column(feature: str) -> str:
    return f"{feature}Transformed.q.wre"


def build_q_wre_summary(
    model_root: Path,
    tag: str,
    results: list[dict[str, str]],
):
    summary_rows: list[dict[str, str]] | None = None
    output_features: list[str] = []
    id_columns: list[str] = []

    for result in sorted(results, key=lambda item: item["feature"]):
        if result["status"] != "ok":
            result["aggregate_status"] = "skipped-failed"
            continue

        prediction_path_text = result.get("prediction_csv_path", "")
        if not prediction_path_text:
            result["aggregate_status"] = "missing-prediction-csv"
            continue

        prediction_path = Path(prediction_path_text)
        try:
            rows, fieldnames = read_csv_rows(prediction_path)
        except UnicodeDecodeError as exc:
            result["aggregate_status"] = f"encoding-failed: {exc}"
            continue

        feature = result["feature"]
        q_col = q_wre_column(feature)
        if q_col not in fieldnames:
            result["aggregate_status"] = f"missing-column: {q_col}"
            continue

        if summary_rows is None:
            id_columns = [column for column in ID_COLUMNS if column in fieldnames]
            summary_rows = [
                {column: row.get(column, "") for column in id_columns}
                for row in rows
            ]
        elif len(rows) != len(summary_rows):
            result["aggregate_status"] = "row-count-mismatch"
            continue

        for row_idx, row in enumerate(rows):
            summary_rows[row_idx][feature] = row.get(q_col, "")
        output_features.append(feature)
        result["aggregate_status"] = "ok"

    if summary_rows is None:
        return None

    output_path = summary_dir_for_tag(model_root, tag) / "PREDICTION_Q_WRE.csv"
    write_dict_csv(output_path, summary_rows, id_columns + output_features)
    return output_path


def postprocess_prediction_outputs(q_wre_path: Path, summary_path: Path) -> tuple[Path, Path]:
    cmd = [
        find_python(),
        str(CODE_DIR / "postprocess_prediction_outputs.py"),
        "--q-wre",
        str(q_wre_path),
        "--summary",
        str(summary_path),
    ]
    subprocess.run(cmd, cwd=REPO_DIR, check=True)
    return (
        q_wre_path.with_name("PREDICTION_ZSCORE.csv"),
        q_wre_path.with_name("PREDICTION_R2_WRE.csv"),
    )


def find_python() -> str:
    if sys.executable:
        return sys.executable
    return shutil.which("python3") or shutil.which("python") or "python"


def collect_encoding_check(
    results: list[dict[str, str]],
    batch_files: list[Path],
) -> list[dict[str, str]]:
    rows = []
    for result in sorted(results, key=lambda item: item["feature"]):
        prediction_path = result.get("prediction_csv_path", "")
        if prediction_path:
            rows.append({
                "scope": "feature",
                "feature": result["feature"],
                "path": prediction_path,
                "encoding_status": check_utf8_file(Path(prediction_path)),
            })

    for path in batch_files:
        if path is None:
            continue
        rows.append({
            "scope": "batch",
            "feature": "",
            "path": str(path),
            "encoding_status": check_utf8_file(path),
            })

    return rows


def print_encoding_check(rows: list[dict[str, str]]) -> None:
    total = len(rows)
    failed = [row for row in rows if row["encoding_status"] != "ok"]
    print(f"Encoding check: {total - len(failed)}/{total} files ok")
    if failed:
        print("Encoding check failures:")
        for row in failed:
            print(f"  - {row['path']}: {row['encoding_status']}")


def main() -> None:
    args = parse_args()
    if args.feature_jobs < 1:
        raise ValueError("--feature-jobs 必须是正整数")

    csv_path = resolve_path(args.csv)
    tag = args.tag or default_tag(csv_path)
    model_root = model_root_for_group(args.model_group)
    trained_features = list_trained_features(model_root)
    csv_header = load_csv_header(csv_path)

    try:
        features = select_features(trained_features, csv_header, args.features)
    except ValueError as exc:
        raise SystemExit(str(exc))

    if not features:
        raise SystemExit("没有可运行的特征：模型目录与输入 CSV 没有可用交集。")

    rscript = find_rscript()
    batch_dir = summary_dir_for_tag(model_root, tag)
    batch_dir.mkdir(parents=True, exist_ok=True)
    log_dir = batch_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    print(f"MODEL_GROUP: {args.model_group}")
    print(f"CSV: {csv_path}")
    print(f"TAG: {tag}")
    print(f"Rscript: {rscript}")
    print(f"已训练特征数: {len(trained_features)}")
    print(f"本次运行特征数: {len(features)}")

    results = []
    futures = {}
    failed = []

    with ThreadPoolExecutor(max_workers=args.feature_jobs) as executor:
        for feature in features:
            future = executor.submit(
                run_single_feature,
                rscript,
                args.model_group,
                csv_path,
                tag,
                feature,
                log_dir,
            )
            futures[future] = feature

        while futures:
            done, _ = wait(futures.keys(), return_when=FIRST_COMPLETED)
            for future in done:
                feature = futures.pop(future)
                try:
                    result = future.result()
                except Exception as exc:
                    result = {
                        "feature": feature,
                        "status": "failed",
                        "rows_written": "",
                        "returncode": "exception",
                        "prediction_csv_path": "",
                        "metadata_path": "",
                        "log_path": "",
                        "encoding_status": "",
                        "aggregate_status": "",
                        "error": str(exc),
                    }
                results.append(result)
                if result["status"] != "ok":
                    failed.append(result)
                    print(f"FAILED: {feature}")
                else:
                    print(f"DONE: {feature} ({result['rows_written']} rows)")

    results.sort(key=lambda item: item["feature"])
    q_wre_summary_path = build_q_wre_summary(model_root, tag, results)
    zscore_summary_path = None
    r2_summary_path = None
    summary_path = batch_dir / "SUMMARY.csv"
    write_summary(summary_path, results)
    if q_wre_summary_path:
        zscore_summary_path, r2_summary_path = postprocess_prediction_outputs(
            q_wre_summary_path,
            summary_path,
        )
    batch_files = [summary_path]
    if q_wre_summary_path:
        batch_files.append(q_wre_summary_path)
    if zscore_summary_path:
        batch_files.append(zscore_summary_path)
    if r2_summary_path:
        batch_files.append(r2_summary_path)
    encoding_rows = collect_encoding_check(
        results,
        batch_files,
    )
    print_encoding_check(encoding_rows)

    print(f"Summary written to: {summary_path}")
    if q_wre_summary_path:
        print(f"Q.wre summary written to: {q_wre_summary_path}")
    if zscore_summary_path:
        print(f"Z-score summary written to: {zscore_summary_path}")
    if r2_summary_path:
        print(f"R2_wre summary written to: {r2_summary_path}")
    if failed:
        raise SystemExit(1)

    print("All predictions completed.")


if __name__ == "__main__":
    main()
