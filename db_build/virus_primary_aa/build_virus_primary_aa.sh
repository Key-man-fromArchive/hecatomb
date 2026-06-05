#!/usr/bin/env bash
#
# build_virus_primary_aa.sh
# ----------------------------------------------------------------------------
# Hecatomb 의 'virus_primary_aa' DB(번역 검색용 1차 바이러스 단백질 DB)를
# 최신 UniProtKB 바이러스 단백질로 재빌드한다.
#
# 원본 DB 재현 분석 결과 (현재 설치본):
#   - source 표기 : virus_uniprot_c99.fa.gz  (UniProt 바이러스 단백질, 99% 클러스터)
#   - 약 184만 서열
#   - 헤더 포맷  : tr|ACC|ENTRY desc OS=... OX=<taxid> GN=... PE=... SV=...   (UniProt 표준)
#   - taxID 매핑 : mmseqs createtaxdb 가 헤더의 OX= 필드에서 추출 -> sequenceDB_mapping
#   - dbtype     : amino acid (0x00000000)
#
# !!! 중요 - 파싱 호환성 (hecatomb 본체가 하드코딩으로 의존) !!!
#   aaBigtable.py 의 정규식  re.sub(r".*\||[a-zA-Z]+=.*", "", theader) 가
#   UniProt 헤더( db|acc|entry ... KEY=value )를 가정한다.
#   => 입력 FASTA 헤더를 UniProt 원형 그대로 유지해야 targetName 컬럼이 정상 파싱된다.
#
# 산출물(원본과 동일한 파일 세트):
#   sequenceDB, sequenceDB.dbtype, sequenceDB.index, sequenceDB.lookup,
#   sequenceDB.source, sequenceDB_h, sequenceDB_h.dbtype, sequenceDB_h.index,
#   sequenceDB_mapping, sequenceDB_nodes.dmp, sequenceDB_names.dmp,
#   sequenceDB_merged.dmp, sequenceDB_delnodes.dmp
# ----------------------------------------------------------------------------
set -euo pipefail

# ------------------------- 사용자 조정 파라미터 -----------------------------
THREADS="${THREADS:-8}"
OUTDIR="${OUTDIR:-$(pwd)/virus_primary_aa}"     # 최종 DB 출력 디렉토리
WORKDIR="${WORKDIR:-$(pwd)/work_primary_aa}"    # 중간 산출물(완료 후 삭제 가능)
MIN_SEQ_ID="${MIN_SEQ_ID:-0.99}"                # c99 = 99% identity 클러스터
COV="${COV:-0.8}"                               # 커버리지 임계
COV_MODE="${COV_MODE:-1}"                        # 1 = target coverage
# UniProt 바이러스 = NCBI taxonomy 10239 (Viruses) 하위 전체
UNIPROT_TAXID="${UNIPROT_TAXID:-10239}"
# reviewed=Swiss-Prot, unreviewed=TrEMBL. 둘 다 받으면 원본과 동등(권장).
INCLUDE_UNREVIEWED="${INCLUDE_UNREVIEWED:-true}"
# ----------------------------------------------------------------------------

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
need() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR: '$1' 가 PATH 에 없습니다." >&2; exit 1; }; }

need mmseqs
need curl

mkdir -p "$OUTDIR" "$WORKDIR"
cd "$WORKDIR"

# ---------------------------------------------------------------------------
# 1) UniProtKB 바이러스 단백질 FASTA 다운로드 (UniProt REST stream API)
#    대용량(TrEMBL 포함 시 수 GB). 중단 시 이어받기 위해 파일 존재하면 건너뜀.
# ---------------------------------------------------------------------------
RAW="virus_uniprot_raw.fasta.gz"
if [[ -s "$RAW" ]]; then
    log "이미 받은 원본 FASTA 사용: $RAW (재다운로드 생략)"
else
    if [[ "$INCLUDE_UNREVIEWED" == "true" ]]; then
        QUERY="(taxonomy_id:${UNIPROT_TAXID})"
    else
        QUERY="(taxonomy_id:${UNIPROT_TAXID})%20AND%20(reviewed:true)"
    fi
    URL="https://rest.uniprot.org/uniprotkb/stream?query=${QUERY}&format=fasta&compressed=true"
    log "UniProt 다운로드 시작 (query=${QUERY})"
    log "  -> $URL"
    # --retry 로 네트워크 단절 대비. stream API 는 단일 응답이라 -C 이어받기는 불가.
    curl -fsSL --retry 5 --retry-delay 10 "$URL" -o "${RAW}.part"
    mv "${RAW}.part" "$RAW"
    log "다운로드 완료: $(du -h "$RAW" | cut -f1)"
fi
log "원본 서열 수: $(zcat "$RAW" | grep -c '^>' || true)"

# ---------------------------------------------------------------------------
# 2) mmseqs DB 생성
# ---------------------------------------------------------------------------
log "mmseqs createdb"
# 멱등성: 이전 실행의 중간 mmseqs DB 가 남아있으면 제거 (mmseqs 는 기존 파일에 에러)
rm -f rawDB rawDB.* rawDB_* cluDB cluDB.* cluDB_*
rm -rf tmp_clu tmp_tax
mmseqs createdb "$RAW" rawDB

# ---------------------------------------------------------------------------
# 3) 99% identity 클러스터링 후 대표서열만 추출 (원본 'c99' 재현)
# ---------------------------------------------------------------------------
log "mmseqs linclust (min-seq-id=${MIN_SEQ_ID}, c=${COV}, cov-mode=${COV_MODE})"
mmseqs linclust rawDB cluDB tmp_clu \
    --min-seq-id "$MIN_SEQ_ID" -c "$COV" --cov-mode "$COV_MODE" \
    --threads "$THREADS"

log "클러스터 대표서열 추출 -> FASTA -> 새 createdb"
# createsubdb 로 만든 subset 은 .lookup 이 불완전하다.
# 대표서열을 FASTA 로 뽑은 뒤 새로 createdb 하면 lookup/헤더가 온전히 생성된다.
mmseqs createsubdb cluDB rawDB repDB
mmseqs convert2fasta repDB rep.fasta          # UniProt 원형 헤더 보존
rm -f "$OUTDIR"/sequenceDB "$OUTDIR"/sequenceDB.* "$OUTDIR"/sequenceDB_*
mmseqs createdb rep.fasta "$OUTDIR/sequenceDB"
log "대표서열 수: $(wc -l < "$OUTDIR/sequenceDB.index")"

# ---------------------------------------------------------------------------
# 4) taxID 매핑 + NCBI taxonomy dump 번들 (sequenceDB_mapping, *.dmp)
#    UniProt 헤더의 OX=<taxid> 를 직접 파싱해 accession->taxid 매핑 파일을
#    만들어 제공한다.
#    (createtaxdb 기본 동작은 UniProt idmapping.dat.gz 수십 GB 를 받아
#     accession->taxid 를 매핑하므로, 이를 회피하기 위함)
# ---------------------------------------------------------------------------
# 4a) NCBI taxdump 준비 (없으면 다운로드)
TAXDUMP_DIR="$WORKDIR/ncbi_taxdump"
if [[ -s "$TAXDUMP_DIR/nodes.dmp" ]]; then
    log "기존 NCBI taxdump 재사용: $TAXDUMP_DIR"
else
    log "NCBI taxdump 다운로드"
    mkdir -p "$TAXDUMP_DIR"
    curl -fsSL --retry 5 --retry-delay 10 \
        "https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz" -o taxdump.tar.gz
    tar xzf taxdump.tar.gz -C "$TAXDUMP_DIR"
fi

# 4b) 대표서열 헤더의 OX= 에서 accession<TAB>taxid 매핑 생성
#     lookup 식별자(= UniProt accession, 'db|ACC|ENTRY' 의 ACC)와 매칭되어야 함
log "헤더 OX= 파싱 -> accession->taxid 매핑 생성"
grep '^>' rep.fasta | awk '
{
    split(substr($1,2), a, "|");          # ">db|ACC|ENTRY" -> a[2]=ACC (파이프 없으면 a[1])
    acc = (length(a) >= 2 ? a[2] : a[1]);
    tax = "";
    if (match($0, /OX=[0-9]+/)) tax = substr($0, RSTART+3, RLENGTH-3);
    if (acc != "" && tax != "") print acc "\t" tax;
}' > acc2taxid.tsv
log "  매핑 행 수: $(wc -l < acc2taxid.tsv) / 대표서열 $(wc -l < "$OUTDIR/sequenceDB.index")"

# 4c) createtaxdb: 사전 준비한 taxdump + 매핑 파일 사용 (idmapping 다운로드 없음)
log "mmseqs createtaxdb (--ncbi-tax-dump + --tax-mapping-file, .dmp flat 출력)"
# --tax-db-mode 0 : 원본과 동일하게 human-readable .dmp flat 파일 생성
mmseqs createtaxdb "$OUTDIR/sequenceDB" tmp_tax \
    --ncbi-tax-dump "$TAXDUMP_DIR" \
    --tax-mapping-file acc2taxid.tsv \
    --tax-db-mode 0 \
    --threads "$THREADS"

# ---------------------------------------------------------------------------
# 5) source 표식 파일 (원본 포맷: "0\t<원본파일명>")
# ---------------------------------------------------------------------------
printf '0\tvirus_uniprot_c%s.fa.gz\n' "${MIN_SEQ_ID#0.}" > "$OUTDIR/sequenceDB.source"

# ---------------------------------------------------------------------------
# 6) 산출물 검증
# ---------------------------------------------------------------------------
log "=== 산출물 검증 ==="
REQUIRED=( sequenceDB sequenceDB.dbtype sequenceDB.index sequenceDB.lookup
           sequenceDB.source sequenceDB_h sequenceDB_h.dbtype sequenceDB_h.index
           sequenceDB_mapping sequenceDB_nodes.dmp sequenceDB_names.dmp
           sequenceDB_merged.dmp sequenceDB_delnodes.dmp )
missing=0
for f in "${REQUIRED[@]}"; do
    if [[ -s "$OUTDIR/$f" ]]; then
        printf '  [OK]   %s (%s)\n' "$f" "$(du -h "$OUTDIR/$f" | cut -f1)"
    else
        printf '  [MISS] %s\n' "$f"; missing=$((missing+1))
    fi
done
[[ "$missing" -eq 0 ]] || { echo "ERROR: 누락 파일 ${missing}개" >&2; exit 1; }

log "헤더 포맷 샘플 (UniProt 원형 유지 확인):"
{ grep '^>' rep.fasta | head -3 || true; } 2>/dev/null

log "완료. 검증용 소규모 테스트는 ../validate_roundtrip.sh 참고."
log "정상 확인 후 중간 산출물 삭제 가능: rm -rf '$WORKDIR'"
