#!/usr/bin/env bash
# Train selected global and DTI features from one CSV. Run from any directory.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then
    printf 'Usage: %s TRAIN.csv MODEL_GROUP [FEATURE_JOBS]\n' "$0" >&2
    printf 'MODEL_GROUP is relative to Code_and_Data/Model.\n' >&2
    return 2 2>/dev/null || exit 2
fi
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
input="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
export DATA_PATH="$(dirname "$input")"
export DATATAG="$(basename "$input" .csv)"
export MODEL_GROUP="$2"
jobs="${3:-1}"
export OUTPUT_LAYOUT=grouped
export STUDY_SOURCE="${STUDY_SOURCE:-SITE_Manufacturer}"
export STUDY_RANDOM_MODE="${STUDY_RANDOM_MODE:-mu_sigma_only}"
export FP_MODEL_SET="${FP_MODEL_SET:-210,220,320,330}"
export MODEL_FAMILY_SET="${MODEL_FAMILY_SET:-GGalt}"
export MODEL_PRIMARY_FAMILY="${MODEL_PRIMARY_FAMILY:-GGalt}"
export STRICT_GGALT_ONLY="${STRICT_GGALT_ONLY:-1}"
export TRANSFORMED_3SIGMA_FILTER="${TRANSFORMED_3SIGMA_FILTER:-1}"
export TRANSFORMED_3SIGMA_THRESHOLD="${TRANSFORMED_3SIGMA_THRESHOLD:-3}"
export GLOBAL_WM_ZZSCORE="${GLOBAL_WM_ZZSCORE:-100000}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd "$repo"
python3 - "$input" <<'PY' | xargs -0 -r -n 1 -P "$jobs" bash Code_and_Data/run_ccbd_batch.sh
import csv,sys
with open(sys.argv[1], newline='', encoding='utf-8-sig') as f:
    header=next(csv.reader(f))
global_features={'CerebralWhiteMatterVol','WhiteSurfArea','GlobalSkeletonMeanFA','GlobalSkeletonMeanMD','GlobalSkeletonMeanAD','GlobalSkeletonMeanRD'}
if 'CerebralWhiteMatterVol' not in header:
    raise SystemExit('Missing CerebralWhiteMatterVol in CSV header')
features=[s for s in header[header.index('CerebralWhiteMatterVol'):] if s in global_features or s.endswith(('.FA','.MD','.AD','.RD'))]
if not features:
    raise SystemExit('No eligible features found')
print(f'Training features: {len(features)}',file=sys.stderr)
for feature in features: sys.stdout.write(feature+'\0')
PY
