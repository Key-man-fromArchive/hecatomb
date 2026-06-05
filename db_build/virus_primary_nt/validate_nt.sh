#!/usr/bin/env bash
#
# validate_nt.sh — 재빌드한 NT DB(virus_primary_nt / virus_secondary_nt)가
# hecatomb 의 tid| 헤더 파싱과 호환되는지 검증한다.
#
# 점검 항목:
#   1) easy-search --search-type 3 (nucleotide) 가 동작하고 self-hit 발생
#   2) 모든 헤더가 "tid|<숫자>|<accession> ..." 포맷인가
#   3) hecatomb 의 taxID 추출과 동일한 파이프라인으로 숫자 taxID 가 나오는가
#        sed 's/tid|//' | sed 's/|.*//'
# ----------------------------------------------------------------------------
set -euo pipefail

DB="${1:-./virus_primary_nt/sequenceDB}"
THREADS="${THREADS:-4}"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
[[ -s "$DB" ]] || { echo "ERROR: DB 없음: $DB" >&2; exit 1; }
command -v mmseqs >/dev/null || { echo "ERROR: mmseqs 필요" >&2; exit 1; }
fail() { echo "FAIL: $*" >&2; exit 1; }

echo "[1/3] easy-search (nucleotide, --search-type 3)"
mmseqs convert2fasta "$DB" "$TMP/all.fasta" >/dev/null 2>&1
head -40 "$TMP/all.fasta" > "$TMP/q.fasta"
echo "      쿼리 서열 수: $(grep -c '^>' "$TMP/q.fasta")"
mmseqs easy-search "$TMP/q.fasta" "$DB" "$TMP/aln.tsv" "$TMP/es" \
    --search-type 3 --min-length 90 -e 1e-20 -s 7 --threads "$THREADS" \
    --format-output "query,target,evalue,pident,theader" >/dev/null 2>&1
hits=$(wc -l < "$TMP/aln.tsv")
echo "      정렬 히트 수: $hits"
[[ "$hits" -gt 0 ]] || fail "self-search 히트 0 -> DB 손상 의심"

echo "[2/3] 헤더 tid| 포맷 검사 (전수)"
grep '^>' "$TMP/all.fasta" > "$TMP/hdr.txt"
tot=$(wc -l < "$TMP/hdr.txt")
bad=$(grep -vcE '^>tid\|[0-9]+\|' "$TMP/hdr.txt" || true)
echo "      전체 $tot / tid|숫자| 패턴 위반 $bad"
[[ "$bad" -eq 0 ]] || { grep -vE '^>tid\|[0-9]+\|' "$TMP/hdr.txt" | head -3; fail "헤더 포맷 위반"; }

echo "[3/3] hecatomb taxID 추출 파이프라인 시뮬레이션 (sed 's/tid|//' | sed 's/|.*//')"
# target 헤더(theader) 에 대해 hecatomb 과 동일하게 추출
cut -f5 "$TMP/aln.tsv" | sed 's/tid|//' | sed 's/|.*//' > "$TMP/taxids.txt"
nz=$(grep -cE '^[0-9]+$' "$TMP/taxids.txt" || true)
all=$(wc -l < "$TMP/taxids.txt")
echo "      추출 taxID 중 순수 숫자: $nz / $all"
echo "      예시: $(grep -E '^[0-9]+$' "$TMP/taxids.txt" | head -3 | tr '\n' ' ')"
[[ "$nz" -eq "$all" && "$all" -gt 0 ]] || fail "taxID 추출 결과에 비숫자 존재 -> 헤더 포맷 점검"

echo "=== 검증 완료: 모든 항목 PASS ==="
