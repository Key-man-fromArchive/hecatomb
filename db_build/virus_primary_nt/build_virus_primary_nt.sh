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
# ----------------------------------------------------------------------------

need mmseqs; need datasets; need dataformat; need seqkit; need awk

mkdir -p "$OUTDIR" "$WORKDIR"
cd "$WORKDIR"

# ---------------------------------------------------------------------------
# 1) NCBI Virus genome 다운로드 (GenBank + RefSeq)
# ---------------------------------------------------------------------------
ZIP="virus_genomes.zip"
if [[ -s "$ZIP" ]]; then
    log "이미 받은 패키지 사용: $ZIP (재다운로드 생략)"
else
    log "datasets download virus genome taxon '$TAXON' (대용량, 시간 소요)"
    datasets download virus genome taxon "$TAXON" \
        --include genome --filename "${ZIP}.part"
    mv "${ZIP}.part" "$ZIP"
fi
log "패키지 크기: $(du -h "$ZIP" | cut -f1)"

log "압축 해제"
rm -rf dl; mkdir -p dl
unzip -q -o "$ZIP" -d dl

FNA=$(find dl -name "*.fna" -o -name "genomic.fna" | head -1)
REPORT=$(find dl -name "*.jsonl" | head -1)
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
write_build_info "$OUTDIR" "virus_primary_nt" "NCBI Virus genome taxon:$TAXON (GenBank+RefSeq)" "$CNT"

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
