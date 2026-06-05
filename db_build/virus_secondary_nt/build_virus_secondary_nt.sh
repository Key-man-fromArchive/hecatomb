#!/usr/bin/env bash
#
# build_virus_secondary_nt.sh
# ----------------------------------------------------------------------------
# Hecatomb 의 'virus_secondary_nt' DB(2차 핵산 DB)를 재빌드한다.
# 이 DB 는 "바이러스가 아닌" 흔한 오염원(숙주/식이 유래) genome 모음으로,
# 바이러스 후보 read 의 false-positive 를 거르는 데 쓰인다.
#
# 원본 DB 재현 분석 결과:
#   - source 표기 : dietary_bacteria.fna.gz
#   - 약 182만 서열
#   - dbtype     : nucleotide (0x01000000)
#   - 헤더 포맷  : tid|<taxid>|<accession> <description>   (primary_nt 와 동일 규약)
#   - 구성       : 숙주/식이 동식물·미생물 RefSeq genome (효모/벼/소/사람 등)
#
# !!! 원본의 정확한 taxon 목록은 공개되어 있지 않다. 아래 TAXA 는 hecatomb
#     의 host DB 및 흔한 식이/오염원을 근거로 한 합리적 기본값이며, 환경변수
#     TAXA_FILE(한 줄에 taxon 하나) 로 교체할 수 있다. => best-effort 재구성.
#
# 헤더 규약은 primary_nt 와 동일(tid|taxid|)하므로 hecatomb 파싱과 호환된다.
# ----------------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../common.sh"

THREADS="${THREADS:-8}"
OUTDIR="${OUTDIR:-$(pwd)/virus_secondary_nt}"
WORKDIR="${WORKDIR:-$(pwd)/work_secondary_nt}"
MIN_SEQ_ID="${MIN_SEQ_ID:-1.0}"; COV="${COV:-1.0}"; COV_MODE="${COV_MODE:-1}"

# 기본 taxon 목록 (host + 흔한 식이/오염원). TAXA_FILE 로 덮어쓰기 가능.
DEFAULT_TAXA=(
  "Homo sapiens" "Mus musculus" "Rattus norvegicus" "Bos taurus" "Sus scrofa"
  "Gallus gallus" "Saccharomyces cerevisiae" "Oryza sativa" "Triticum aestivum"
  "Zea mays" "Solanum lycopersicum" "Escherichia coli" "Bacillus subtilis"
  "Lactobacillus" "Canis lupus familiaris" "Felis catus"
)

need mmseqs; need datasets; need dataformat; need awk
mkdir -p "$OUTDIR" "$WORKDIR"; cd "$WORKDIR"

if [[ -n "${TAXA_FILE:-}" && -s "${TAXA_FILE:-}" ]]; then
    mapfile -t TAXA < "$TAXA_FILE"; log "taxon 목록: $TAXA_FILE (${#TAXA[@]}개)"
else
    TAXA=("${DEFAULT_TAXA[@]}"); log "기본 taxon 목록 사용 (${#TAXA[@]}개)"
fi

# ---------------------------------------------------------------------------
# 1) 각 taxon 의 reference genome 다운로드 + tid| 헤더 변환
# ---------------------------------------------------------------------------
: > tagged_all.fna
for taxon in "${TAXA[@]}"; do
    [[ -z "$taxon" ]] && continue
    safe=$(echo "$taxon" | tr ' /' '__')
    z="g_${safe}.zip"
    log "[$taxon] reference genome 다운로드"
    if datasets download genome taxon "$taxon" --reference --include genome \
            --filename "$z" 2>/dev/null; then :; else
        warn "[$taxon] 다운로드 실패 -> 건너뜀"; continue
    fi
    rm -rf "dl_$safe"; unzip -q -o "$z" -d "dl_$safe" || { warn "[$taxon] unzip 실패"; continue; }
    fna=$(find "dl_$safe" -name "*.fna" | head -1)
    rep=$(find "dl_$safe" -name "*.jsonl" | head -1)
    [[ -s "$fna" && -s "$rep" ]] || { warn "[$taxon] fna/report 없음"; continue; }
    dataformat tsv genome --inputfile "$rep" \
        --fields accession,organism-tax-id 2>/dev/null | tail -n +2 > "map_$safe.tsv" || true
    # 헤더 tid| 변환 (accession -> taxid). 매핑 없으면 taxon 단일 taxid fallback 생략.
    awk 'BEGIN{FS="\t"} NR==FNR{tx[$1]=$2; next}
         /^>/ { acc=$0; sub(/^>/,"",acc); sub(/[ \t].*/,"",acc);
                t=(acc in tx)?tx[acc]:"";
                if(t==""){skip=1;next} skip=0;
                d=$0; sub(/^>[^ \t]+[ \t]*/,"",d);
                print ">tid|" t "|" acc " " d; next }
         { if(!skip) print }' "map_$safe.tsv" "$fna" >> tagged_all.fna
done
N=$(grep -c '^>' tagged_all.fna || true)
log "총 태깅 서열 수: $N"
[[ "$N" -gt 0 ]] || die "태깅된 서열이 없음 (taxon 목록/네트워크 점검)"

# ---------------------------------------------------------------------------
# 2) mmseqs DB + 100% 클러스터(중복 제거) -> 대표서열
# ---------------------------------------------------------------------------
log "mmseqs createdb (nucleotide)"
rm -f rawDB rawDB.* rawDB_* cluDB cluDB.* cluDB_*; rm -rf tmp_clu
mmseqs createdb tagged_all.fna rawDB --dbtype 2
log "mmseqs linclust (c100)"
mmseqs linclust rawDB cluDB tmp_clu --min-seq-id "$MIN_SEQ_ID" -c "$COV" \
    --cov-mode "$COV_MODE" --threads "$THREADS"
mmseqs createsubdb cluDB rawDB repDB
mmseqs convert2fasta repDB rep.fasta
rm -f "$OUTDIR"/sequenceDB "$OUTDIR"/sequenceDB.* "$OUTDIR"/sequenceDB_*
mmseqs createdb rep.fasta "$OUTDIR/sequenceDB" --dbtype 2
CNT=$(mmseqs_seq_count "$OUTDIR/sequenceDB")
log "대표서열 수: $CNT"

# ---------------------------------------------------------------------------
# 3) source + 빌드정보 + 검증
# ---------------------------------------------------------------------------
printf '0\thost_dietary_genomes_%s.fna.gz\n' "$(date +%Y%m%d)" > "$OUTDIR/sequenceDB.source"
write_build_info "$OUTDIR" "virus_secondary_nt" "RefSeq host/dietary genomes (${#TAXA[@]} taxa)" "$CNT"

log "=== 산출물 검증 ==="
REQUIRED=( sequenceDB sequenceDB.dbtype sequenceDB.index sequenceDB.lookup
           sequenceDB.source sequenceDB_h sequenceDB_h.dbtype sequenceDB_h.index )
miss=0
for f in "${REQUIRED[@]}"; do
    if [[ -s "$OUTDIR/$f" ]]; then printf '  [OK]   %s (%s)\n' "$f" "$(du -h "$OUTDIR/$f"|cut -f1)"
    else printf '  [MISS] %s\n' "$f"; miss=$((miss+1)); fi
done
[[ "$miss" -eq 0 ]] || die "누락 파일 ${miss}개"
log "완료. 검증: bash ../virus_primary_nt/validate_nt.sh '$OUTDIR/sequenceDB'"
