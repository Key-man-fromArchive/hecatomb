#!/usr/bin/env bash
#
# update_all_databases.sh
# ============================================================================
# Hecatomb 의 모든 참조 DB 를 최신 공개 데이터로 재빌드 -> 검증 -> 배치한다.
# cron / systemd-timer 로 주기 실행하여 DB 를 항상 최신으로 유지하는 진입점.
#
# 사용법:
#   ./update_all_databases.sh [옵션] [db이름 ...]
#
#   db이름 생략 시 전체. 지정 시 해당 DB만.
#     virus_primary_aa  virus_secondary_aa  virus_primary_nt  virus_secondary_nt
#
# 옵션:
#   --threads N     mmseqs 스레드 (기본 8)
#   --workroot DIR  중간/출력 산출물 루트 (기본 /home/bio3/hecatomb_dbbuild)
#   --no-deploy     빌드+검증만 하고 hecatomb 에 배치하지 않음
#   --keep-work     완료 후 중간 산출물 보존(기본은 정리)
#
# 예: 주기 실행(매월) ->  crontab:  0 3 1 * *  .../update_all_databases.sh --threads 24
# ============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/common.sh"

THREADS=8
WORKROOT="${WORKROOT:-/home/bio3/hecatomb_dbbuild}"
DEPLOY=1
KEEP_WORK=0
SELECT=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        --threads)  THREADS="$2"; shift 2 ;;
        --workroot) WORKROOT="$2"; shift 2 ;;
        --no-deploy) DEPLOY=0; shift ;;
        --keep-work) KEEP_WORK=1; shift ;;
        -h|--help) sed -n '2,30p' "$0"; exit 0 ;;
        *) SELECT+=("$1"); shift ;;
    esac
done

# DB 레지스트리: 이름 | 빌드디렉토리 | 빌드스크립트 | 검증스크립트경로($HERE기준) | hecatomb상대경로
# 검증 스크립트는 공용이라 디렉토리 포함 경로로 지정(secondary 는 primary 의 것을 재사용)
DBS=(
  "virus_primary_aa|virus_primary_aa|build_virus_primary_aa.sh|virus_primary_aa/validate_roundtrip.sh|aa/virus_primary_aa"
  "virus_primary_nt|virus_primary_nt|build_virus_primary_nt.sh|virus_primary_nt/validate_nt.sh|nt/virus_primary_nt"
  "virus_secondary_aa|virus_secondary_aa|build_virus_secondary_aa.sh|virus_primary_aa/validate_roundtrip.sh|aa/virus_secondary_aa"
  "virus_secondary_nt|virus_secondary_nt|build_virus_secondary_nt.sh|virus_primary_nt/validate_nt.sh|nt/virus_secondary_nt"
)

selected() {
    [[ ${#SELECT[@]} -eq 0 ]] && return 0
    local n="$1"; local s
    for s in "${SELECT[@]}"; do [[ "$s" == "$n" ]] && return 0; done
    return 1
}

mkdir -p "$WORKROOT"
SUMMARY=()
START=$(date '+%Y-%m-%d %H:%M:%S')
log "===== Hecatomb DB 업데이트 시작 (threads=$THREADS, deploy=$DEPLOY) ====="

for entry in "${DBS[@]}"; do
    IFS='|' read -r name dir build validate rel <<< "$entry"
    selected "$name" || continue

    bscript="$HERE/$dir/$build"
    vscript="$HERE/$validate"
    if [[ ! -x "$bscript" && ! -f "$bscript" ]]; then
        warn "[$name] 빌드 스크립트 없음($bscript) -> 건너뜀"; SUMMARY+=("$name: SKIP(no-script)"); continue
    fi

    outdir="$WORKROOT/out_$name"
    workdir="$WORKROOT/work_$name"
    log "######## [$name] 빌드 시작 ########"

    if ! THREADS="$THREADS" OUTDIR="$outdir" WORKDIR="$workdir" bash "$bscript"; then
        warn "[$name] 빌드 실패"; SUMMARY+=("$name: BUILD-FAIL"); continue
    fi

    if [[ -f "$vscript" ]]; then
        log "[$name] 검증"
        if ! bash "$vscript" "$outdir/sequenceDB"; then
            warn "[$name] 검증 실패 -> 배치하지 않음"; SUMMARY+=("$name: VALIDATE-FAIL"); continue
        fi
    fi

    if [[ "$DEPLOY" -eq 1 ]]; then
        deploy_db "$outdir" "$rel"
        SUMMARY+=("$name: DEPLOYED ($(mmseqs_seq_count "$outdir/sequenceDB") seqs)")
    else
        SUMMARY+=("$name: BUILT(no-deploy)")
    fi

    [[ "$KEEP_WORK" -eq 0 ]] && rm -rf "$workdir"
done

[[ "$DEPLOY" -eq 1 ]] && update_version_summary

log "===== 완료 (시작 $START) ====="
printf '%s\n' "----- 요약 -----"
printf '  %s\n' "${SUMMARY[@]}"

# 배치 후 DB 무결성 자동 점검
if [[ "$DEPLOY" -eq 1 && -x "$HERE/check_databases.sh" ]]; then
    echo; log "----- 배치 후 DB 점검 -----"
    bash "$HERE/check_databases.sh" || warn "DB 점검에서 이상 발견 — 위 출력 확인"
fi
