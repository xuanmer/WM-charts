#!/usr/bin/env bash
set -euo pipefail

# Per-feature model setup, fitting and selection.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$SCRIPT_DIR"

DATATAG="${DATATAG:-CCBD_bl}"
DATA_PATH="${DATA_PATH:-$REPO_DIR}"
OUTPUT_LAYOUT="${OUTPUT_LAYOUT:-grouped}"

infer_model_group() {
  local datatag="$1"
  if [[ -n "${MODEL_GROUP:-}" ]]; then
    printf '%s\n' "$MODEL_GROUP"
  elif [[ "$datatag" == *Chinese* ]]; then
    printf 'Chinese\n'
  elif [[ "$datatag" == *Western* ]]; then
    printf 'Western\n'
  else
    printf '%s\n' "$datatag"
  fi
}

if [[ "$OUTPUT_LAYOUT" != "grouped" && "$OUTPUT_LAYOUT" != "legacy" ]]; then
  echo "ERROR: OUTPUT_LAYOUT must be grouped or legacy, got: $OUTPUT_LAYOUT" >&2
  exit 1
fi

if [[ "$OUTPUT_LAYOUT" == "grouped" ]]; then
  MODEL_GROUP="$(infer_model_group "$DATATAG")"
  MODEL_ROOT="Model/$MODEL_GROUP"
  DATA_CACHE_DIR="$MODEL_ROOT/_DATA/$DATATAG"
  export MODEL_GROUP
else
  unset MODEL_GROUP || true
  MODEL_ROOT="Model"
  DATA_CACHE_DIR="Model/$DATATAG"
fi
export OUTPUT_LAYOUT

if [[ -n "${RSCRIPT_BIN:-}" && -x "${RSCRIPT_BIN}" ]]; then
  : # Use user-provided RSCRIPT_BIN as-is.
elif command -v Rscript >/dev/null 2>&1; then
  RSCRIPT_BIN="Rscript"
elif command -v R >/dev/null 2>&1; then
  RSCRIPT_BIN="$(R RHOME)/bin/Rscript"
elif [[ -x "/Library/Frameworks/R.framework/Resources/bin/Rscript" ]]; then
  RSCRIPT_BIN="/Library/Frameworks/R.framework/Resources/bin/Rscript"
else
  echo "ERROR: Rscript not found. Set RSCRIPT_BIN to your Rscript path (e.g., RSCRIPT_BIN=$(R RHOME)/bin/Rscript)." >&2
  exit 1
fi

features_default=(
  GlobalSkeletonMeanFA
  GlobalSkeletonMeanMD
  GlobalSkeletonMeanAD
  GlobalSkeletonMeanRD
)

FEATURES=()
if [[ $# -gt 0 ]]; then
  FEATURES=("$@")
else
  FEATURES=("${features_default[@]}")
fi

fflag_for_feature() {
  local feat="$1"
  case "$feat" in
    *.FA|*.MD|*.AD|*.RD|GlobalSkeletonMeanFA|GlobalSkeletonMeanMD|GlobalSkeletonMeanAD|GlobalSkeletonMeanRD)
      echo "DTI"
      ;;
    CerebralWhiteMatterVol|WhiteSurfArea)
      echo "Global"
      ;;
    *)
      echo "ERROR: unsupported feature in Code_and_Data: $feat" >&2
      return 1
      ;;
  esac
}

subset_tag_for_feature() {
  local feat="$1"
  if [[ "$OUTPUT_LAYOUT" == "grouped" ]]; then
    printf '%s\n' "$feat"
  else
    printf '%s_%s\n' "$DATATAG" "$feat"
  fi
}

subset_dir_for_feature() {
  local feat="$1"
  printf '%s/%s\n' "$MODEL_ROOT" "$(subset_tag_for_feature "$feat")"
}

for feat in "${FEATURES[@]}"; do
  FFlag="$(fflag_for_feature "$feat")"
  TAG="$(subset_tag_for_feature "$feat")"
  OUT_DIR="$(subset_dir_for_feature "$feat")"

  echo ""
  echo "============================================================"
  echo "Feature: $feat"
  echo "  DATATAG:   $DATATAG"
  echo "  LAYOUT:    $OUTPUT_LAYOUT"
  if [[ "$OUTPUT_LAYOUT" == "grouped" ]]; then
    echo "  GROUP:     $MODEL_GROUP"
  fi
  echo "  DATA_PATH: $DATA_PATH"
  echo "  DATA_RDS:  $DATA_CACHE_DIR"
  echo "  FFlag:     $FFlag"
  echo "  Tag:       $TAG"
  echo "  OUT_DIR:   $OUT_DIR"
  echo "============================================================"

  "$RSCRIPT_BIN" 211.data-setup_Population-specific-data.r "$DATATAG" "$feat" "$DATA_PATH" "$FFlag"

  model_dir="$OUT_DIR/MODEL"
  if [[ ! -d "$model_dir" ]]; then
    echo "ERROR: missing candidate model dir: $model_dir" >&2
    exit 1
  fi

  # Count candidate fp models. (bfpNA models are created during fitting.)
  candidate_models=()
  while IFS= read -r candidate_model; do
    candidate_models+=("$candidate_model")
  done < <(find "$model_dir" -maxdepth 1 -name '*.fp.rds' -print | sort)
  if [[ "${STUDY_RANDOM_MODE:-mu_and_mu_sigma}" == "mu_sigma_only" || "${STUDY_RANDOM_MODE:-mu_and_mu_sigma}" == "mu_sigma" || "${STUDY_RANDOM_MODE:-mu_and_mu_sigma}" == "R110" ]]; then
    filtered_candidate_models=()
    while IFS= read -r candidate_model; do
      [[ -n "$candidate_model" ]] && filtered_candidate_models+=("$candidate_model")
    done < <(printf '%s\n' "${candidate_models[@]}" | grep 'R110' || true)
    candidate_models=("${filtered_candidate_models[@]}")
  fi
  if [[ -n "${FP_MODEL_SET:-}" ]]; then
    fp_regex="$(printf '%s' "$FP_MODEL_SET" | awk -F',' '{for(i=1;i<=NF;i++){gsub(/^[ \t]+|[ \t]+$/,"",$i); if($i!=""){printf "%s%s",sep,$i; sep="|"}}}')"
    filtered_candidate_models=()
    while IFS= read -r candidate_model; do
      [[ -n "$candidate_model" ]] && filtered_candidate_models+=("$candidate_model")
    done < <(printf '%s\n' "${candidate_models[@]}" | grep -E "baseFO(${fp_regex})" || true)
    candidate_models=("${filtered_candidate_models[@]}")
  fi
  N="${#candidate_models[@]}"
  if [[ "$N" -le 0 ]]; then
    echo "ERROR: no candidate fp models found under $model_dir" >&2
    exit 1
  fi
  echo "Candidate models (fp): $N"

  for ((i=1; i<=N; i++)); do
    "$RSCRIPT_BIN" 310.fitting_singlecore.r "$DATATAG" "$feat" "$i"
  done

  "$RSCRIPT_BIN" 320.best-fit.r "$DATATAG" "$feat"

  echo "Done: $OUT_DIR/{SUBSET.rds,MODEL.rds,FIT.EXTRACT.rds}"
done

echo "All features completed."
