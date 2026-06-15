#!/usr/bin/env bash
#
# check_databases.sh — Hecatomb 참조 DB 상태 점검
# ----------------------------------------------------------------------------
# 배치된 4개 DB 의 무결성을 점검한다:
#   - 디렉토리/필수 파일 존재 여부 (aa: 13개, nt: 8개)
#   - dbtype 정확성 (aa=aminoacid, nt=nucleotide)
#   - index/lookup 행 수 일치 (서열 수)
#   - 빌드 정보(DB_BUILD_INFO.txt) 및 빌드 경과일
#
# 사용법:  ./check_databases.sh          # 사람용 표 출력
#          ./check_databases.sh --quiet  # 요약만, 이상 시 exit 1 (cron/CI 용)
#
# exit code: 0 = 모든 DB 정상, 1 = 이상 발견
# ----------------------------------------------------------------------------
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/common.sh"

QUIET=0
[[ "${1:-}" == "--quiet" ]] && QUIET=1

root=$(hc_db_root) || die "hecatomb DB 루트를 찾을 수 없습니다 (HECATOMB_DB 또는 hecatomb 설치 확인)"

# DB 레지스트리: 이름 | 상대경로 | 타입(aa/nt)
DBS=(
  "virus_primary_aa|aa/virus_primary_aa|aa"
  "virus_secondary_aa|aa/virus_secondary_aa|aa"
  "virus_primary_nt|nt/virus_primary_nt|nt"
  "virus_secondary_nt|nt/virus_secondary_nt|nt"
)
# 타입별 필수 파일
AA_FILES=(sequenceDB sequenceDB.dbtype sequenceDB.index sequenceDB.lookup
          sequenceDB.source sequenceDB_h sequenceDB_h.dbtype sequenceDB_h.index
          sequenceDB_mapping sequenceDB_nodes.dmp sequenceDB_names.dmp
          sequenceDB_merged.dmp sequenceDB_delnodes.dmp)
NT_FILES=(sequenceDB sequenceDB.dbtype sequenceDB.index sequenceDB.lookup
          sequenceDB.source sequenceDB_h sequenceDB_h.dbtype sequenceDB_h.index)

# dbtype 첫 4바이트 (aa=00000000, nt=01000000)
dbtype_hex() { xxd -p -l4 "$1" 2>/dev/null | tr -d '\n'; }

problems=0
printf '%s\n' "Hecatomb DB 점검 — 루트: $root"
printf '%s\n' "------------------------------------------------------------"

for entry in "${DBS[@]}"; do
    IFS='|' read -r name rel typ <<< "$entry"
    dir="$root/$rel"
    status="OK"; notes=()

    if [[ ! -d "$dir" ]]; then
        problems=$((problems+1))
        [[ "$QUIET" -eq 0 ]] && printf '  [MISSING] %-20s 디렉토리 없음: %s\n' "$name" "$dir"
        continue
    fi

    # 필수 파일
    if [[ "$typ" == "aa" ]]; then files=("${AA_FILES[@]}"); else files=("${NT_FILES[@]}"); fi
    miss=0
    for f in "${files[@]}"; do [[ -s "$dir/$f" ]] || { miss=$((miss+1)); notes+=("missing:$f"); }; done
    [[ "$miss" -gt 0 ]] && status="FILES(${miss})"

    # dbtype 검증
    want="00000000"; [[ "$typ" == "nt" ]] && want="01000000"
    got=$(dbtype_hex "$dir/sequenceDB.dbtype")
    [[ "$got" == "$want" ]] || { status="DBTYPE"; notes+=("dbtype=$got!=$want"); }

    # 서열 수 (index vs lookup 일치)
    nidx=$(wc -l < "$dir/sequenceDB.index" 2>/dev/null || echo 0)
    nlk=$(wc -l < "$dir/sequenceDB.lookup" 2>/dev/null || echo 0)
    [[ "$nidx" -gt 0 ]] || { status="EMPTY"; notes+=("index=0"); }
    [[ "$nidx" == "$nlk" ]] || notes+=("index($nidx)!=lookup($nlk)")

    # 빌드 정보 / 경과일
    info="$dir/DB_BUILD_INFO.txt"; built="?"; src="?"
    if [[ -s "$info" ]]; then
        built=$(awk -F': ' '/^built_date/{print $2}' "$info" | cut -d' ' -f1)
        src=$(awk -F': ' '/^source/{print $2}' "$info")
    else
        notes+=("no DB_BUILD_INFO")
    fi

    [[ "$status" != "OK" ]] && problems=$((problems+1))

    if [[ "$QUIET" -eq 0 ]]; then
        printf '  [%-9s] %-20s seqs=%-10s built=%-11s\n' "$status" "$name" "$nidx" "$built"
        [[ ${#notes[@]} -gt 0 ]] && printf '              ! %s\n' "${notes[*]}"
        printf '              src: %s\n' "$src"
    fi
done

printf '%s\n' "------------------------------------------------------------"
if [[ "$problems" -eq 0 ]]; then
    printf '결과: 4개 DB 모두 정상 ✅\n'; exit 0
else
    printf '결과: 이상 발견 %d건 ⚠️  (위 [..] 표시 확인)\n' "$problems"; exit 1
fi
