#!/usr/bin/env bash
#
# build_virus_primary_nt.sh
# ----------------------------------------------------------------------------
# Hecatomb 의 'virus_primary_nt' DB(1차 바이러스 핵산 DB)를
# 최신 NCBI Virus(GenBank+RefSeq) genome 으로 재빌드한다.
#
# 원본 DB 재현 분석 결과:
#   - source 표기 : genbank_virus_cluster_c100_rep_seq_taxID.fna.gz
#   - 약 176만 서열
#   - dbtype     : nucleotide (0x01000000)
#   - 헤더 포맷  : tid|<NCBI_taxid>|<accession> <description...>
#   - taxID 는 헤더에 직접 인코딩 (mmseqs createtaxdb / mapping / *.dmp 불필요)
#
# !!! 중요 - 파싱 호환성 (hecatomb 본체가 하드코딩으로 의존) !!!
#   read_annotation.smk : sed 's/tid|//' | sed 's/|.*//'  로 taxID 추출
#   contig_annotation.smk: sed 's/tid|//' | sed 's/|/\t/'
#   => 헤더가 반드시 "tid|<숫자taxid>|<accession> ..." 형태여야 한다.
#
# 산출물(원본과 동일, 8개):
#   sequenceDB, sequenceDB.dbtype, sequenceDB.index, sequenceDB.lookup,
#   sequenceDB.source, sequenceDB_h, sequenceDB_h.dbtype, sequenceDB_h.index
# ----------------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../common.sh"

# ------------------------- 사용자 조정 파라미터 -----------------------------
THREADS="${THREADS:-8}"
OUTDIR="${OUTDIR:-$(pwd)/virus_primary_nt}"
WORKDIR="${WORKDIR:-$(pwd)/work_primary_nt}"
MIN_SEQ_ID="${MIN_SEQ_ID:-1.0}"     # c100 = 100% identity (중복 제거)
COV="${COV:-1.0}"
COV_MODE="${COV_MODE:-1}"
TAXON="${TAXON:-Viruses}"            # NCBI Virus 다운로드 대상 taxon
# 전체 Viruses 는 단일 다운로드가 끊기기 쉬움(HTTP/2 stream error).
# complete-only 로 크기를 줄이고(부분서열 제외), 재시도로 안정성 확보.
COMPLETE_ONLY="${COMPLETE_ONLY:-true}"
# RefSeq 바이러스 genome 만 사용(기본). 전체 GenBank 바이러스는 단일
# 다운로드가 20GB+ 로 NCBI 가 스트림을 끊어 사실상 불가능하다. RefSeq 는
# 큐레이션된 대표 genome 으로 작고 안정적이며 taxid 메타를 포함한다.
# GenBank 전체가 필요하면 REFSEQ_ONLY=false + 분류군 분할 다운로드 사용.
REFSEQ_ONLY="${REFSEQ_ONLY:-true}"
DL_RETRY="${DL_RETRY:-6}"
# ----------------------------------------------------------------------------

need mmseqs; need datasets; need dataformat; need seqkit; need awk

mkdir -p "$OUTDIR" "$WORKDIR"
cd "$WORKDIR"

# ---------------------------------------------------------------------------
# 1) NCBI Virus genome 다운로드
#    REFSEQ_ONLY=true  : 단일 다운로드(RefSeq, 작고 안정적)
#    REFSEQ_ONLY=false : GenBank 전체 -> 단일 다운로드는 20GB+ 로 NCBI 가
#                        스트림을 끊으므로, accession 목록을 받아 배치로 분할
#                        다운로드한다(각 배치가 작아 안정적, 누락 없음).
# ---------------------------------------------------------------------------
BATCH_SIZE="${BATCH_SIZE:-20000}"

retry_run() {  # retry_run <설명> <명령...>
    local desc="$1"; shift; local i
    for i in $(seq 1 "$DL_RETRY"); do
        if "$@"; then return 0; fi
        warn "  [$desc] 시도 $i/$DL_RETRY 실패 -> 20초 후 재시도"; sleep 20
    done
    return 1
}

if [[ "$REFSEQ_ONLY" == "true" ]]; then
    # ---- 단일 다운로드 (RefSeq) ----
    ZIP="virus_genomes.zip"
    if [[ ! -s "$ZIP" ]]; then
        DL_OPTS=(--include genome --no-progressbar --refseq)
        [[ "$COMPLETE_ONLY" == "true" ]] && DL_OPTS+=(--complete-only)
        log "datasets download virus genome (RefSeq, complete_only=$COMPLETE_ONLY)"
        retry_run "refseq-dl" bash -c "datasets download virus genome taxon '$TAXON' ${DL_OPTS[*]} --filename '${ZIP}.part' && mv '${ZIP}.part' '$ZIP'" \
            || die "RefSeq 다운로드 실패"
    fi
    rm -rf dl; mkdir -p dl; unzip -q -o "$ZIP" -d dl
    FNA=$(find dl -name "*.fna" | head -1)
    REPORT=$(find dl -name "*.jsonl" | head -1)
else
    # ---- 분할 다운로드 (GenBank 전체) ----
    # NCBI API 는 전체 Viruses 요청(summary/download 모두)을 거부하므로,
    # 바이러스 'family' 단위로 나눠 받는다(각 family 는 작아 안정적).
    # taxdump 준비 (family 목록 추출용)
    TAXDUMP_DIR="$WORKDIR/ncbi_taxdump"
    if [[ ! -s "$TAXDUMP_DIR/nodes.dmp" ]]; then
        log "NCBI taxdump 다운로드 (family 목록용)"; mkdir -p "$TAXDUMP_DIR"
        curl -fsSL --retry 5 "https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz" -o taxdump.tar.gz
        tar xzf taxdump.tar.gz -C "$TAXDUMP_DIR"
    fi
    export TAXONKIT_DB="$TAXDUMP_DIR"

    FAM="families.txt"
    if [[ ! -s "$FAM" ]]; then
        log "바이러스 family taxid 추출 (nodes.dmp + lineage)"
        awk -F'\t\\|\t' '$3=="family"{print $1}' "$TAXDUMP_DIR/nodes.dmp" > all_families.txt
        taxonkit lineage -t all_families.txt 2>/dev/null \
            | awk -F'\t' '$3 ~ /(^|;)10239(;|$)/{print $1}' > "$FAM"
    fi
    NF=$(wc -l < "$FAM")
    log "바이러스 family 수: $NF (complete_only=$COMPLETE_ONLY)"
    [[ "$NF" -gt 0 ]] || die "family 목록이 비어있음"

    DL_OPTS=(--include genome --no-progressbar)
    [[ "$COMPLETE_ONLY" == "true" ]] && DL_OPTS+=(--complete-only)
    : > all_genomic.fna; : > all_report.jsonl
    fi_i=0; failed=0; empty=0
    while read -r fam; do
        fi_i=$((fi_i+1))
        log "family $fi_i/$NF (taxid $fam) 다운로드"
        if retry_run "fam$fam" bash -c "datasets download virus genome taxon $fam ${DL_OPTS[*]} --filename f.zip"; then
            rm -rf fdl; unzip -q -o f.zip -d fdl 2>/dev/null || { empty=$((empty+1)); rm -f f.zip; continue; }
            f=$(find fdl -name "*.fna" | head -1); r=$(find fdl -name "*.jsonl" | head -1)
            [[ -s "$f" ]] && cat "$f" >> all_genomic.fna
            [[ -s "$r" ]] && cat "$r" >> all_report.jsonl
            rm -rf fdl f.zip
        else
            warn "family $fam 다운로드 실패 -> 건너뜀"; failed=$((failed+1))
        fi
    done < "$FAM"
    [[ "$failed" -eq 0 ]] || warn "실패 family ${failed}/${NF}개 (부분 누락 가능)"
    log "데이터 없는 family: ${empty}개"
    FNA="all_genomic.fna"; REPORT="all_report.jsonl"
fi

[[ -s "$FNA" ]]    || die "genomic FASTA 를 찾지 못함"
[[ -s "$REPORT" ]] || die "data_report.jsonl 을 찾지 못함"
log "FASTA: $FNA / report: $REPORT"
log "원본 서열 수: $(grep -c '^>' "$FNA" || true)"

# ---------------------------------------------------------------------------
# 2) accession -> taxid 매핑 (dataformat)
# ---------------------------------------------------------------------------
log "accession -> virus-tax-id 매핑 추출"
dataformat tsv virus-genome --inputfile "$REPORT" \
    --fields accession,virus-tax-id | tail -n +2 > acc2taxid.tsv
log "  매핑 행 수: $(wc -l < acc2taxid.tsv)"

# ---------------------------------------------------------------------------
# 3) 헤더를 tid|<taxid>|<accession> <desc> 로 재작성
#    (hecatomb 의 sed 파싱이 기대하는 포맷)
# ---------------------------------------------------------------------------
log "헤더 tid|taxid| 재작성"
awk 'BEGIN{FS="\t"} NR==FNR{tax[$1]=$2; next}
     /^>/ {
        acc=$0; sub(/^>/,"",acc); sub(/[ \t].*/,"",acc);   # 공백/탭 무관 accession 추출
        t=(acc in tax)?tax[acc]:"";
        if(t==""){skip=1; next} skip=0;
        desc=$0; sub(/^>[^ \t]+[ \t]*/,"",desc);           # accession 뒤 설명
        print ">tid|" t "|" acc " " desc; next
     }
     { if(!skip) print }' acc2taxid.tsv "$FNA" > tagged.fna
log "  태깅된 서열 수: $(grep -c '^>' tagged.fna || true)"
[[ -s tagged.fna ]] || die "태깅 결과가 비어있음"

# ---------------------------------------------------------------------------
# 4) mmseqs DB 생성 (nucleotide)
# ---------------------------------------------------------------------------
log "mmseqs createdb (nucleotide)"
rm -f rawDB rawDB.* rawDB_* cluDB cluDB.* cluDB_*
rm -rf tmp_clu
mmseqs createdb tagged.fna rawDB --dbtype 2

# ---------------------------------------------------------------------------
# 5) 100% identity 클러스터링 (c100) -> 대표서열
# ---------------------------------------------------------------------------
log "mmseqs linclust (min-seq-id=$MIN_SEQ_ID, c=$COV)"
mmseqs linclust rawDB cluDB tmp_clu \
    --min-seq-id "$MIN_SEQ_ID" -c "$COV" --cov-mode "$COV_MODE" \
    --threads "$THREADS"

log "대표서열 추출 -> FASTA -> 새 createdb"
mmseqs createsubdb cluDB rawDB repDB
mmseqs convert2fasta repDB rep.fasta
rm -f "$OUTDIR"/sequenceDB "$OUTDIR"/sequenceDB.* "$OUTDIR"/sequenceDB_*
mmseqs createdb rep.fasta "$OUTDIR/sequenceDB" --dbtype 2
CNT=$(mmseqs_seq_count "$OUTDIR/sequenceDB")
log "대표서열 수: $CNT"

# ---------------------------------------------------------------------------
# 6) source 표식 + 빌드 정보
# ---------------------------------------------------------------------------
printf '0\tncbi_virus_%s_cluster_c100_rep_seq_taxID.fna.gz\n' "$(date +%Y%m%d)" \
    > "$OUTDIR/sequenceDB.source"
SRC_DESC="NCBI Virus genome taxon:$TAXON"
if [[ "$REFSEQ_ONLY" == "true" ]]; then SRC_DESC="$SRC_DESC [RefSeq only, complete_only=$COMPLETE_ONLY]"
else SRC_DESC="$SRC_DESC [GenBank+RefSeq, complete_only=$COMPLETE_ONLY]"; fi
write_build_info "$OUTDIR" "virus_primary_nt" "$SRC_DESC" "$CNT"

# ---------------------------------------------------------------------------
# 7) 산출물 검증
# ---------------------------------------------------------------------------
log "=== 산출물 검증 ==="
REQUIRED=( sequenceDB sequenceDB.dbtype sequenceDB.index sequenceDB.lookup
           sequenceDB.source sequenceDB_h sequenceDB_h.dbtype sequenceDB_h.index )
miss=0
for f in "${REQUIRED[@]}"; do
    if [[ -s "$OUTDIR/$f" ]]; then printf '  [OK]   %s (%s)\n' "$f" "$(du -h "$OUTDIR/$f"|cut -f1)"
    else printf '  [MISS] %s\n' "$f"; miss=$((miss+1)); fi
done
# dbtype 가 nucleotide(01 00 00 00) 인지 확인
DBT=$(xxd "$OUTDIR/sequenceDB.dbtype" | head -1 | awk '{print $2$3}')
log "dbtype bytes: $DBT (nucleotide=0100)"
[[ "$miss" -eq 0 ]] || die "누락 파일 ${miss}개"

log "헤더 포맷 샘플 (tid|taxid| 유지 확인):"
{ grep '^>' rep.fasta | head -3 || true; } 2>/dev/null

log "완료. 검증: ../virus_primary_nt/validate_nt.sh '$OUTDIR/sequenceDB'"
