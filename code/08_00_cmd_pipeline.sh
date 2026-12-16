#!/bin/bash
# =============================================================================
# 08_00_cmd_pipeline.sh — run the whole cluster CMD pipeline in order
#                         성단 CMD 파이프라인 전체를 차례로 실행
#
# English
#   08_01 reduction (copy -> calibrate -> QC -> align/stack) -> 08_04 diagnostics
#   -> 08_02 photometry/standardization/members -> 08_03 literature, extinction maps, isochrones
#   -> R cmd_fit.R (isochrone fit, reddening, distance, verdict)
#   Raw frames are needed: set ASTRO_DATA_DIR to the data root (folder with A3_CCD_obs_raw/).
#   Job folders are written to <data root>/C5-CMD/_cmd/<job>/, tables and figures to output/cmd/.
#   It takes hours (31 jobs); start it from outside a network share, e.g.
#       ASTRO_DATA_DIR=/data/archive nohup bash code/08_00_cmd_pipeline.sh --workers 2 > cmd.log 2>&1 &
#   Options: --workers N (08_01 jobs in parallel), --force (rebuild existing stacks)
#   Programs: CMD_PY (python, default "python"), CMD_RSCRIPT (default "Rscript").
#   Public version: paths only (repository-relative, no default data root); the 08_04 call that the
#   observatory ran separately before the summary of 08_02 is included here so that cmd_jobs.csv
#   carries the diagnostic columns.
#
# 한국어
#   08_01 → 08_04 → 08_02 → 08_03 → cmd_fit.R 순서로 실행한다. 원자료가 필요하다(ASTRO_DATA_DIR).
#   작업 폴더는 <데이터 루트>/C5-CMD/_cmd/<작업>/, 요약표·그림은 저장소 output/cmd/ 에 생긴다.
#   공개판에서 바꾼 것: 경로(저장소 기준, 데이터 루트 기본값 없음), 08_04 실행을 순서에 넣음.
# =============================================================================
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"
: "${ASTRO_DATA_DIR:?set ASTRO_DATA_DIR to the data root / ASTRO_DATA_DIR 에 데이터 루트를 넣으세요}"
PY="${CMD_PY:-python}"
RS="${CMD_RSCRIPT:-Rscript}"
WORKERS=3
FORCE=""
while [ $# -gt 0 ]; do
  case "$1" in
    --workers) WORKERS="$2"; shift 2 ;;
    --force) FORCE="--force"; shift ;;
    *) echo "unknown option / 모르는 인자 $1"; exit 2 ;;
  esac
done
echo "[$(date '+%F %T')] 08_01 image reduction / 영상 처리 (${WORKERS} jobs at once)"
"$PY" "$HERE/08_01_cmd_reduce.py" --all --workers "$WORKERS" $FORCE
echo "[$(date '+%F %T')] 08_04 diagnostics / 진단"
"$PY" "$HERE/08_04_cmd_diagnostics.py"
echo "[$(date '+%F %T')] 08_02 photometry, standardization / 측광·표준화"
"$PY" "$HERE/08_02_cmd_photometry.py" --all
echo "[$(date '+%F %T')] 08_03 literature, extinction maps, isochrones / 문헌·소광 지도·등연령곡선"
"$PY" "$HERE/08_03_cmd_references.py"
echo "[$(date '+%F %T')] R isochrone fit, verdict / 등연령곡선 맞춤·판정"
cd "$REPO" && "$RS" code/R/cmd_fit.R
echo "[$(date '+%F %T')] done / 끝 — robustness checks: Rscript code/R/cmd_robustness.R"
