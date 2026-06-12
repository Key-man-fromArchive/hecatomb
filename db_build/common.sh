#!/usr/bin/env bash
#
# common.sh — Hecatomb DB 재빌드 공통 함수
# 각 build_*.sh 와 update_all_databases.sh 에서 source 하여 사용한다.
# ----------------------------------------------------------------------------

# 로그
log()  { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
warn() { printf '[%s] WARN: %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; }
die()  { printf '[%s] ERROR: %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; exit 1; }

need() { command -v "$1" >/dev/null 2>&1 || die "'$1' 가 PATH 에 없습니다."; }

# hecatomb 이 사용하는 DB 루트 경로 탐지
#   1) HECATOMB_DB 환경변수  2) 설치된 hecatomb 패키지 내부 databases
hc_db_root() {
    if [[ -n "${HECATOMB_DB:-}" ]]; then
        echo "$HECATOMB_DB"; return 0
    fi
    # hecatomb env 의 python 으로 패키지 경로 조회
    local p
    p=$(python -c "import hecatomb,os;print(os.path.join(os.path.dirname(hecatomb.__file__),'snakemake','databases'))" 2>/dev/null) || true
    [[ -n "$p" ]] && { echo "$p"; return 0; }
    return 1
}

# mmseqs DB(sequenceDB 접두) 의 서열 수
mmseqs_seq_count() {
    local db="$1"
    [[ -s "${db}.index" ]] && wc -l < "${db}.index" || echo 0
}

# 빌드 정보 파일 기록 (각 DB 디렉토리에 DB_BUILD_INFO.txt)
#   인자: <DB디렉토리> <db이름> <소스설명> <서열수>
write_build_info() {
    local dir="$1" name="$2" source="$3" count="$4"
    cat > "$dir/DB_BUILD_INFO.txt" <<EOF
database   : $name
built_date : $(date '+%Y-%m-%d %H:%M:%S %z')
source     : $source
sequences  : $count
mmseqs     : $(mmseqs version 2>/dev/null | head -1)
builder    : hecatomb/db_build (fork)
EOF
}

# 검증된 빌드 결과를 hecatomb DB 경로에 원자적으로 배치 (기존본 백업)
#   인자: <빌드된 OUTDIR> <대상 상대경로 예: aa/virus_primary_aa>
#   기존 디렉토리는 <name>.bak.YYYYMMDD 로 1회 백업(이미 있으면 .prev 로 회전)
deploy_db() {
    local src="$1" rel="$2"
    local root; root=$(hc_db_root) || die "hecatomb DB 루트를 찾을 수 없습니다."
    local dst="$root/$rel"
    local stamp; stamp=$(date '+%Y%m%d')
    [[ -d "$src" ]] || die "빌드 산출물 없음: $src"

    if [[ -d "$dst" ]]; then
        local bak="${dst}.bak.${stamp}"
        if [[ -e "$bak" ]]; then
            rm -rf "${bak}.prev"; mv "$bak" "${bak}.prev"
        fi
        log "기존 DB 백업: $dst -> $bak"
        mv "$dst" "$bak"
    fi
    log "배치: $src -> $dst"
    mkdir -p "$(dirname "$dst")"
    cp -r "$src" "$dst"
}

# DB 루트의 통합 버전 요약 갱신 (DB_VERSION.txt)
update_version_summary() {
    local root; root=$(hc_db_root) || return 0
    local out="$root/DB_VERSION.txt"
    {
        echo "# Hecatomb database version summary"
        echo "# updated: $(date '+%Y-%m-%d %H:%M:%S %z')"
        echo
        local f
        for f in "$root"/*/*/DB_BUILD_INFO.txt "$root"/*/DB_BUILD_INFO.txt; do
            [[ -s "$f" ]] || continue
            [[ "$f" == *.bak.* ]] && continue   # 백업 디렉토리 제외
            echo "## ${f#$root/}"
            grep -E "^(database|built_date|source|sequences)" "$f" | sed 's/^/  /'
            echo
        done
    } > "$out"
    log "버전 요약 갱신: $out"
}
