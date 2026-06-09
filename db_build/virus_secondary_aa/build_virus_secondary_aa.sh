#!/usr/bin/env bash
#
# build_virus_secondary_aa.sh
# ----------------------------------------------------------------------------
# Hecatomb 의 'virus_secondary_aa' DB(2차/광역 단백질 DB, false-positive 필터용)를
# 최신 UniRef50 + UniProt 바이러스 단백질로 재빌드한다.
#
# 원본 DB 재현 분석 결과:
#   - source 표기 : uniref50_no_uniparc_headers_fixed_plus_virus.fasta.gz
#   - 약 4,490만 서열
#   - 헤더 포맷  : UniProt 스타일  tr|ACC|ENTRY desc OS=.. OX=<taxid> ...
#   - taxID 매핑 : createtaxdb 가 헤더 OX= 에서 추출 (mapping + *.dmp 번들, LCA용)
#   - "no_uniparc" : UniParc(UPI*) 항목 제외
#   - "headers_fixed": UniRef50 헤더(TaxID=)를 UniProt 스타일(OX=)로 변환
#   - "plus_virus" : UniProt 바이러스 단백질 보강
#   - 클러스터링 없음 (UniRef50 자체가 50% 대표 클러스터)
#
# !!! 파싱 호환성 !!! AA secondary 검색은 mmseqs easy-taxonomy --lca-mode 2 로
#   sequenceDB_mapping + 번들 *.dmp 를 사용해 LCA 를 계산한다. 두 산출물 필수.
#   헤더는 aaBigtable.py 정규식(UniProt 포맷)과 호환되어야 한다.
#
# 주의: UniRef50 ~12.7GB(gz). 압축해제+DB 생성에 수백 GB 디스크/수 시간 필요.
# ----------------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../common.sh"

THREADS="${THREADS:-8}"
OUTDIR="${OUTDIR:-$(pwd)/virus_secondary_aa}"
WORKDIR="${WORKDIR:-$(pwd)/work_secondary_aa}"
UNIPROT_TAXID="${UNIPROT_TAXID:-10239}"        # 바이러스 보강용
EXCLUDE_UNIPARC="${EXCLUDE_UNIPARC:-true}"      # no_uniparc 재현
UNIREF50_URL="https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref50/uniref50.fasta.gz"

need mmseqs; need curl; need awk

mkdir -p "$OUTDIR" "$WORKDIR"; cd "$WORKDIR"

# ---------------------------------------------------------------------------
# 1) UniRef50 다운로드
# ---------------------------------------------------------------------------
UNIREF="uniref50.fasta.gz"
if [[ -s "$UNIREF" ]]; then
    log "이미 받은 UniRef50 사용: $UNIREF"
else
    log "UniRef50 다운로드 (~12.7GB, HTTP/1.1 + 이어받기 재시도)"
    # HTTP/2 stream error 회피(--http1.1) + 끊겨도 이어받기(-C -) 반복
    ok=0
    for attempt in $(seq 1 10); do
        if curl -fSL --http1.1 --retry 5 --retry-delay 15 -C - "$UNIREF50_URL" -o "${UNIREF}.part"; then
            ok=1; break
        fi
        warn "UniRef50 다운로드 시도 $attempt 끊김 -> 이어받기 재시도"; sleep 20
    done
    [[ "$ok" -eq 1 ]] || die "UniRef50 다운로드 실패(10회)"
    mv "${UNIREF}.part" "$UNIREF"
fi

# ---------------------------------------------------------------------------
# 2) UniProt 바이러스 단백질 다운로드 (plus_virus)
# ---------------------------------------------------------------------------
VIRUS="virus_uniprot.fasta.gz"
if [[ -s "$VIRUS" ]]; then
    log "이미 받은 바이러스 단백질 사용: $VIRUS"
else
    log "UniProt 바이러스 단백질 다운로드 (taxid:$UNIPROT_TAXID, HTTP/1.1 재시도)"
    ok=0
    for attempt in $(seq 1 8); do
        if curl -fsSL --http1.1 --retry 5 --retry-delay 10 \
            "https://rest.uniprot.org/uniprotkb/stream?query=(taxonomy_id:${UNIPROT_TAXID})&format=fasta&compressed=true" \
            -o "${VIRUS}.part"; then
            ok=1; break
        fi
        warn "바이러스 단백질 다운로드 시도 $attempt 끊김 -> 재시도"; sleep 15
    done
    [[ "$ok" -eq 1 ]] || die "바이러스 단백질 다운로드 실패"
    mv "${VIRUS}.part" "$VIRUS"
fi

# ---------------------------------------------------------------------------
# 3) UniRef50 헤더를 UniProt 스타일(OX=)로 변환 + UniParc 제외
#    UniRef50 헤더: >UniRef50_<ACC> <desc> n=N Tax=<name> TaxID=<id> RepID=<rep>
#    변환 결과   : >tr|<ACC>|<ACC> <desc> OX=<id>
# ---------------------------------------------------------------------------
log "UniRef50 헤더 변환 (UniParc 제외=$EXCLUDE_UNIPARC)"
zcat "$UNIREF" | awk -v excl="$EXCLUDE_UNIPARC" '
    /^>/ {
        acc=$1; sub(/^>UniRef50_/,"",acc);
        if (excl=="true" && acc ~ /^UPI/) { skip=1; next } skip=0;
        tax=""; if (match($0,/TaxID=[0-9]+/)) tax=substr($0,RSTART+6,RLENGTH-6);
        desc=$0; sub(/^>[^ ]+ */,"",desc);
        sub(/ n=[0-9]+ Tax=.*/,"",desc);        # 트레일링 메타 제거
        printf(">tr|%s|%s %s OX=%s\n", acc, acc, desc, tax); next
    }
    { if(!skip) print }
' > uniref_fixed.fasta
log "  변환 후 서열 수: $(grep -c '^>' uniref_fixed.fasta || true)"

# ---------------------------------------------------------------------------
# 4) 바이러스 단백질 병합 (plus_virus)
# ---------------------------------------------------------------------------
log "바이러스 단백질 병합"
cat uniref_fixed.fasta > merged.fasta
zcat "$VIRUS" >> merged.fasta
log "  병합 후 서열 수: $(grep -c '^>' merged.fasta || true)"

# ---------------------------------------------------------------------------
# 5) mmseqs DB 생성 (클러스터링 없음 — UniRef50 자체가 대표)
# ---------------------------------------------------------------------------
log "mmseqs createdb"
rm -f "$OUTDIR"/sequenceDB "$OUTDIR"/sequenceDB.* "$OUTDIR"/sequenceDB_*
mmseqs createdb merged.fasta "$OUTDIR/sequenceDB"
CNT=$(mmseqs_seq_count "$OUTDIR/sequenceDB")
log "서열 수: $CNT"

# ---------------------------------------------------------------------------
# 6) taxID 매핑 + taxdump 번들 (LCA용) — primary_aa 와 동일 방식
# ---------------------------------------------------------------------------
TAXDUMP_DIR="$WORKDIR/ncbi_taxdump"
if [[ ! -s "$TAXDUMP_DIR/nodes.dmp" ]]; then
    log "NCBI taxdump 다운로드"; mkdir -p "$TAXDUMP_DIR"
    curl -fsSL --retry 5 "https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz" -o taxdump.tar.gz
    tar xzf taxdump.tar.gz -C "$TAXDUMP_DIR"
fi
log "헤더 OX= -> accession->taxid 매핑"
mmseqs convert2fasta "$OUTDIR/sequenceDB" rep.fasta
grep '^>' rep.fasta | awk '
{
    split(substr($1,2),a,"|"); acc=(length(a)>=2?a[2]:a[1]);
    t=""; if(match($0,/OX=[0-9]+/)) t=substr($0,RSTART+3,RLENGTH-3);
    if(acc!=""&&t!="") print acc"\t"t;
}' > acc2taxid.tsv
log "  매핑 행 수: $(wc -l < acc2taxid.tsv)"
log "mmseqs createtaxdb (--tax-db-mode 0)"
mmseqs createtaxdb "$OUTDIR/sequenceDB" tmp_tax \
    --ncbi-tax-dump "$TAXDUMP_DIR" --tax-mapping-file acc2taxid.tsv \
    --tax-db-mode 0 --threads "$THREADS"

# ---------------------------------------------------------------------------
# 7) source + 빌드 정보 + 검증
# ---------------------------------------------------------------------------
printf '0\tuniref50_no_uniparc_headers_fixed_plus_virus_%s.fasta.gz\n' "$(date +%Y%m%d)" \
    > "$OUTDIR/sequenceDB.source"
write_build_info "$OUTDIR" "virus_secondary_aa" "UniRef50 + UniProt virus (taxid:$UNIPROT_TAXID)" "$CNT"

log "=== 산출물 검증 ==="
REQUIRED=( sequenceDB sequenceDB.dbtype sequenceDB.index sequenceDB.lookup
           sequenceDB.source sequenceDB_h sequenceDB_h.dbtype sequenceDB_h.index
           sequenceDB_mapping sequenceDB_nodes.dmp sequenceDB_names.dmp
           sequenceDB_merged.dmp sequenceDB_delnodes.dmp )
miss=0
for f in "${REQUIRED[@]}"; do
    if [[ -s "$OUTDIR/$f" ]]; then printf '  [OK]   %s (%s)\n' "$f" "$(du -h "$OUTDIR/$f"|cut -f1)"
    else printf '  [MISS] %s\n' "$f"; miss=$((miss+1)); fi
done
[[ "$miss" -eq 0 ]] || die "누락 파일 ${miss}개"
log "완료. 검증: bash ../virus_primary_aa/validate_roundtrip.sh '$OUTDIR/sequenceDB'"
