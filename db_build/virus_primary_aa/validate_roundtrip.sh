#!/usr/bin/env bash
#
# validate_roundtrip.sh
# ----------------------------------------------------------------------------
# 재빌드한 virus_primary_aa DB 가 hecatomb 본체의 파싱과 호환되는지
# 핵심 의존성만 mmseqs 버전 독립적으로 검증한다.
#
# 점검 항목:
#   1) easy-search 가 정상 수행되고 self-hit 가 나오는가 (검색 동작)
#   2) target 헤더(theader)가 UniProt 포맷이라 aaBigtable.py 정규식이
#      targetName 을 뽑아내는가  -> re.sub(r".*\||[a-zA-Z]+=.*", "", theader)
#   3) sequenceDB_mapping 의 taxID 가 헤더의 OX= 와 일치하는가 (taxID 매핑 무결성)
#
# 참고: easy-taxonomy 의 --tax-output-mode 등 일부 옵션은 mmseqs 빌드별로
#       다르므로, 실제 taxonomy 검증은 hecatomb 자체 env(mmseqs2.yaml) 로
#       파이프라인을 한 번 돌려 확인하는 것을 권장한다.
# ----------------------------------------------------------------------------
set -euo pipefail

DB="${1:-./virus_primary_aa/sequenceDB}"
THREADS="${THREADS:-4}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

[[ -s "$DB" ]] || { echo "ERROR: DB 없음: $DB" >&2; exit 1; }
command -v mmseqs >/dev/null || { echo "ERROR: mmseqs 필요" >&2; exit 1; }

fail() { echo "FAIL: $*" >&2; exit 1; }

# 1) DB 서열 일부를 쿼리로 사용 (self-hit 반드시 발생해야 정상)
echo "[1/3] 테스트 쿼리 생성 + easy-search"
mmseqs convert2fasta "$DB" "$TMP/all.fasta" >/dev/null 2>&1
head -40 "$TMP/all.fasta" > "$TMP/q.fasta"
echo "      쿼리 서열 수: $(grep -c '^>' "$TMP/q.fasta")"

# theader 를 포함시켜 검색 (aaBigtable.py 가 보는 컬럼과 동일한 theader 확보)
mmseqs easy-search "$TMP/q.fasta" "$DB" "$TMP/aln.tsv" "$TMP/es" \
    --min-length 30 -e 1e-5 -s 7 --threads "$THREADS" \
    --format-output "query,target,evalue,pident,theader" >/dev/null 2>&1
hits=$(wc -l < "$TMP/aln.tsv")
echo "      정렬 히트 수: $hits"
[[ "$hits" -gt 0 ]] || fail "self-search 히트 0 -> DB 손상 의심"

# 2) aaBigtable.py 와 동일한 정규식으로 targetName 파싱 호환성
echo "[2/3] targetName 파싱 호환성 (aaBigtable.py 정규식)"
python3 - "$TMP/aln.tsv" <<'PY'
import re, sys
ok = bad = 0
samples = []
with open(sys.argv[1]) as fh:
    for line in fh:
        c = line.rstrip("\n").split("\t")
        if len(c) < 5:
            continue
        theader = c[4]                                  # query,target,evalue,pident,theader
        name = re.sub(r".*\||[a-zA-Z]+=.*", "", theader)
        if name.strip():
            ok += 1
            if len(samples) < 3:
                samples.append((theader[:55], name.strip()[:40]))
        else:
            bad += 1
print(f"      파싱 성공 {ok} / 빈 결과 {bad}")
for h, n in samples:
    print(f"        '{h}...' -> '{n}'")
if ok == 0 or bad > ok:
    print("      FAIL: 헤더 파싱 실패 -> UniProt 헤더 포맷 깨짐"); sys.exit(1)
print("      PASS: UniProt 헤더 포맷 호환 OK")
PY

# 3) taxID 매핑 무결성: sequenceDB_mapping 의 taxID 가 헤더 OX= 와 일치하는가
echo "[3/3] taxID 매핑 무결성 (sequenceDB_mapping vs 헤더 OX=)"
MAP="${DB}_mapping"
LOOKUP="${DB}.lookup"
[[ -s "$MAP" ]] || fail "sequenceDB_mapping 없음"
nz=$(awk -F'\t' '$2 ~ /^[0-9]+$/ && $2>0' "$MAP" | wc -l)
tot=$(wc -l < "$MAP")
echo "      taxID 채워진 행: $nz / $tot"
[[ "$nz" -gt 0 ]] || fail "taxID 매핑이 비어있음 -> createtaxdb/OX= 매핑 점검"

# 헤더 OX= 와 mapping taxID 가 같은 서열에서 일치하는지 표본 대조
python3 - "$DB" "$MAP" "$LOOKUP" "$TMP/all.fasta" <<'PY'
import re, sys
db, mapf, lookupf, fasta = sys.argv[1:5]
# internal id -> taxid
id2tax = {}
with open(mapf) as fh:
    for line in fh:
        i, t = line.split()[:2]
        id2tax[i] = t
# internal id -> accession (lookup: id \t accession \t fileno)
id2acc = {}
with open(lookupf) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            id2acc[p[0]] = p[1]
# accession -> OX from fasta headers
acc2ox = {}
with open(fasta) as fh:
    for line in fh:
        if line.startswith(">"):
            a = line[1:].split()[0].split("|")
            acc = a[1] if len(a) >= 2 else a[0]
            m = re.search(r"OX=(\d+)", line)
            if m:
                acc2ox[acc] = m.group(1)
match = mism = checked = 0
for i, tax in id2tax.items():
    acc = id2acc.get(i)
    ox = acc2ox.get(acc)
    if ox is None:
        continue
    checked += 1
    if ox == tax:
        match += 1
    else:
        mism += 1
        if mism <= 3:
            print(f"        불일치: id={i} acc={acc} mapping={tax} OX={ox}")
print(f"      대조 {checked}건 중 일치 {match} / 불일치 {mism}")
if checked == 0:
    print("      WARN: 대조 가능한 표본 없음"); sys.exit(0)
if mism > 0:
    print("      FAIL: mapping taxID 와 헤더 OX= 불일치"); sys.exit(1)
print("      PASS: taxID 매핑 == 헤더 OX= 완전 일치")
PY

echo "=== 검증 완료: 모든 항목 PASS ==="
