#!/usr/bin/env bash
#
# validate_roundtrip.sh
# ----------------------------------------------------------------------------
# 재빌드한 virus_primary_aa DB 가 hecatomb 본체의 파싱과 호환되는지
# 소규모 end-to-end 로 검증한다. (전체 파이프라인 실행 없이 핵심 의존성만 점검)
#
# 점검 항목:
#   1) mmseqs easy-search 가 정상 수행되는가 (primary AA 검색과 동일 옵션)
#   2) easy-taxonomy(secondary 와 동일) 가 taxid/taxlineage 컬럼을 채우는가
#   3) theader 가 UniProt 포맷이라 aaBigtable.py 정규식이 targetName 을 뽑아내는가
#      => re.sub(r".*\||[a-zA-Z]+=.*", "", theader) 결과가 비어있지 않아야 함
# ----------------------------------------------------------------------------
set -euo pipefail

DB="${1:-./virus_primary_aa/sequenceDB}"
THREADS="${THREADS:-4}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

[[ -s "$DB" ]] || { echo "ERROR: DB 없음: $DB" >&2; exit 1; }
command -v mmseqs >/dev/null || { echo "ERROR: mmseqs 필요" >&2; exit 1; }

# 1) DB 자신에서 서열 몇 개를 뽑아 쿼리로 사용 (반드시 self-hit 발생해야 정상)
echo "[1/4] 테스트 쿼리 생성 (DB 서열 5개 발췌)"
mmseqs convert2fasta "$DB" "$TMP/all.fasta" 2>/dev/null
head -20 "$TMP/all.fasta" > "$TMP/query.fasta"
echo "      쿼리 서열 수: $(grep -c '^>' "$TMP/query.fasta")"

# 2) primary AA 검색과 동일한 옵션으로 easy-search
echo "[2/4] mmseqs easy-search (primary AA 옵션)"
mmseqs easy-search "$TMP/query.fasta" "$DB" "$TMP/aln.m8" "$TMP/es" \
    --min-length 30 -e 1e-5 --start-sens 2 --sens-steps 3 -s 7 \
    --threads "$THREADS" >/dev/null 2>&1
hits=$(wc -l < "$TMP/aln.m8")
echo "      정렬 히트 수: $hits"
[[ "$hits" -gt 0 ]] || { echo "FAIL: self-search 히트 0 → DB 손상 의심" >&2; exit 1; }

# 3) secondary AA 와 동일한 easy-taxonomy 로 taxid/lineage 확인
echo "[3/4] mmseqs easy-taxonomy (secondary AA 옵션, taxid 채움 확인)"
mmseqs easy-taxonomy "$TMP/query.fasta" "$DB" "$TMP/tax" "$TMP/et" \
    --min-length 30 -e 1e-5 --start-sens 2 --sens-steps 3 -s 7 \
    -a --tax-output-mode 2 --search-type 2 --tax-lineage 1 \
    --lca-ranks "superkingdom,phylum,class,order,family,genus,species" \
    --format-output "query,target,evalue,pident,theader,taxid,taxname,taxlineage" \
    --lca-mode 2 --threads "$THREADS" >/dev/null 2>&1
TOPHIT="$TMP/tax_tophit_aln"
[[ -s "$TOPHIT" ]] || TOPHIT=$(ls "$TMP"/tax*tophit* 2>/dev/null | head -1 || true)
echo "      tophit 출력: ${TOPHIT:-(없음)}"
if [[ -n "${TOPHIT:-}" && -s "$TOPHIT" ]]; then
    nz=$(awk -F'\t' '$6 ~ /^[0-9]+$/ && $6>0' "$TOPHIT" | wc -l)
    echo "      taxid 채워진 행: $nz"
    [[ "$nz" -gt 0 ]] || echo "      WARN: taxid 미할당 → createtaxdb/OX= 매핑 점검 필요"
fi

# 4) aaBigtable.py 와 동일한 정규식으로 targetName 파싱 시뮬레이션
echo "[4/4] targetName 파싱 호환성 (aaBigtable.py 정규식)"
python3 - "$TOPHIT" <<'PY'
import re, sys
path = sys.argv[1] if len(sys.argv) > 1 else ""
ok = bad = 0
samples = []
try:
    with open(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 5:
                continue
            theader = c[4]                      # validate 포맷의 5번째 = theader
            name = re.sub(r".*\||[a-zA-Z]+=.*", "", theader)
            if name.strip():
                ok += 1
                if len(samples) < 3:
                    samples.append((theader[:60], name.strip()[:40]))
            else:
                bad += 1
except FileNotFoundError:
    print("      (tophit 파일 없음 - 스킵)"); sys.exit(0)
print(f"      파싱 성공 {ok} / 빈 결과 {bad}")
for h, n in samples:
    print(f"        '{h}...' -> '{n}'")
if bad > ok:
    print("      FAIL: 헤더 파싱 대부분 실패 → UniProt 헤더 포맷 깨짐"); sys.exit(1)
print("      PASS: UniProt 헤더 포맷 호환 OK")
PY

echo "=== 검증 완료 ==="
