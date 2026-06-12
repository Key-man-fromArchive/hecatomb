#!/usr/bin/env bash
#
# setup_schedule.sh — Hecatomb DB 주기적 자동 업데이트를 cron 에 등록/해제한다.
#
# 사용법:
#   ./setup_schedule.sh install [--cron "<expr>"] [--threads N] [--env NAME]
#   ./setup_schedule.sh remove
#   ./setup_schedule.sh status
#
#   --cron    cron 표현식 (기본: "0 3 1 * *" = 매월 1일 03:00)
#   --threads update_all_databases.sh 에 넘길 스레드 (기본 24)
#   --env     활성화할 conda env 이름 (기본: hecatomb-dbbuild)
#
# 등록되는 작업은 update_all_databases.sh 를 실행하고 로그를 남긴다.
# 도구(mmseqs/datasets/taxonkit)와 hecatomb 패키지가 보이도록 conda 를 활성화한다.
# ----------------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
UPDATER="$HERE/update_all_databases.sh"
LOGDIR="${LOGDIR:-$HOME/hecatomb_dbbuild/logs}"
MARKER="# HECATOMB_DB_AUTOUPDATE"

ACTION="${1:-status}"; shift || true
CRON="0 3 1 * *"
THREADS=24
ENVNAME="hecatomb-dbbuild"
HCENV="hecatomb"   # hecatomb 패키지(배치 경로 탐지)용

while [[ $# -gt 0 ]]; do
    case "$1" in
        --cron) CRON="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --env) ENVNAME="$2"; shift 2 ;;
        *) echo "알 수 없는 옵션: $1" >&2; exit 1 ;;
    esac
done

CONDA_SH="$HOME/mambaforge/etc/profile.d/conda.sh"
[[ -f "$CONDA_SH" ]] || CONDA_SH="$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh"

# cron 한 줄: 빌드 도구 env + hecatomb env 의 mmseqs/패키지가 보이도록 PATH 구성
build_cron_line() {
    mkdir -p "$LOGDIR"
    local cmd="source $CONDA_SH; conda activate $ENVNAME; export PATH=\"\$(conda info --base)/envs/$HCENV/bin:\$PATH\"; bash $UPDATER --threads $THREADS >> $LOGDIR/update_\$(date +\\%Y\\%m\\%d).log 2>&1"
    echo "$CRON $cmd $MARKER"
}

case "$ACTION" in
    install)
        [[ -f "$UPDATER" ]] || { echo "ERROR: $UPDATER 없음" >&2; exit 1; }
        line="$(build_cron_line)"
        # 기존 마커 제거 후 추가 (빈 crontab 에서 grep -v 의 exit 1 을 흡수)
        cur="$(crontab -l 2>/dev/null | grep -v "$MARKER" || true)"
        printf '%s\n' "$cur" "$line" | grep -v '^$' | crontab -
        echo "등록 완료:"
        echo "  schedule : $CRON"
        echo "  threads  : $THREADS"
        echo "  env      : $ENVNAME"
        echo "  log dir  : $LOGDIR"
        echo "확인: crontab -l | grep HECATOMB"
        ;;
    remove)
        cur="$(crontab -l 2>/dev/null | grep -v "$MARKER" || true)"
        printf '%s\n' "$cur" | grep -v '^$' | crontab - 2>/dev/null || crontab -r 2>/dev/null || true
        echo "자동 업데이트 cron 제거 완료"
        ;;
    status)
        echo "=== 현재 등록 상태 ==="
        if crontab -l 2>/dev/null | grep -q "$MARKER"; then
            crontab -l | grep "$MARKER"
        else
            echo "(등록된 자동 업데이트 없음)"
        fi
        ;;
    *)
        sed -n '2,18p' "$0"; exit 1 ;;
esac
