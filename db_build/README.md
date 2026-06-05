# Hecatomb DB 재빌드 (db_build)

Hecatomb 의 참조 DB는 원본 저장소에 빌드 스크립트 없이 **미리 빌드된 결과물만 S3로 배포**됩니다.
그 S3 원본은 **2021-09-20** 빌드 이후 갱신되지 않았습니다. 이 디렉토리는 동일한 DB를
**최신 공개 서열로 직접 재빌드**하기 위한 스크립트와 문서를 담습니다.

## 배경: DB 구성 (역공학 결과)

| DB | 소스 | 빌드 방식 | taxID 매핑 |
|----|------|-----------|-----------|
| `virus_primary_aa`   | UniProtKB Viruses 단백질 | linclust 99% 대표서열 | `createtaxdb`(헤더 `OX=`) |
| `virus_secondary_aa` | UniRef50 + virus       | createdb + createtaxdb (LCA용 taxdump 번들) | `sequenceDB_mapping` + `*.dmp` |
| `virus_primary_nt`   | GenBank virus 클러스터  | createdb (`--search-type 3`) | 헤더 `tid\|taxid\|` |
| `virus_secondary_nt` | GenBank virus 클러스터  | createdb                | 헤더 `tid\|taxid\|` |

## ⚠️ 절대 깨면 안 되는 호환성 규약

hecatomb 본체 파싱이 **하드코딩으로 가정**하는 포맷. 재빌드 시 반드시 유지:

1. **AA 헤더 = UniProt 원형**: `db|accession|entry_name desc OS=.. OX=<taxid> GN=.. PE=.. SV=..`
   - `scripts/aaBigtable.py:66` : `re.sub(r".*\||[a-zA-Z]+=.*", "", theader)` 가 이 포맷에 의존
   - taxID는 헤더 `OX=` 에서 mmseqs `createtaxdb` 가 추출 → `sequenceDB_mapping`
2. **NT 헤더 = `tid|<NCBI_taxid>|<accession> description`**
   - `rules/annotation/read_annotation.smk:283-285` : `sed 's/tid|//' | sed 's/|.*//'` 로 taxID 추출
   - `rules/annotation/contig_annotation.smk:78` 도 동일 가정
3. **AA secondary DB**: `sequenceDB_mapping` + 번들 `*.dmp` 5종 필수 (`--lca-mode 2` 내장 LCA)
4. **bigtable 32컬럼 고정**, ICTV Baltimore 분류는 `family` 컬럼명으로 조회
5. 최종 lineage는 표준 taxonkit 이 아닌 **`taxonkit reformat2`(커스텀 포크)** 사용

## 진행 현황

- [x] `virus_primary_aa` — 빌드 스크립트 + 검증 스크립트 (이 디렉토리)
- [ ] `virus_secondary_aa`
- [ ] `virus_primary_nt`
- [ ] `virus_secondary_nt`

## 사용법 (virus_primary_aa)

```bash
conda activate hecatomb        # mmseqs 15+, curl 필요
cd db_build/virus_primary_aa

# 1) 빌드 (UniProt 다운로드 → 99% 클러스터 → taxdb)
THREADS=16 ./build_virus_primary_aa.sh

# 2) 호환성 검증 (전체 파이프라인 없이 핵심 의존성만 확인)
./validate_roundtrip.sh ./virus_primary_aa/sequenceDB

# 3) 검증 통과 시, hecatomb DB 경로에 배치하거나 --custom-aa 로 지정
#    예) hecatomb run ... --custom-aa /path/to/virus_primary_aa/sequenceDB
```

### 주요 환경변수

| 변수 | 기본값 | 설명 |
|------|--------|------|
| `THREADS` | 8 | mmseqs 스레드 |
| `MIN_SEQ_ID` | 0.99 | 클러스터 identity (c99) |
| `INCLUDE_UNREVIEWED` | true | TrEMBL 포함 여부(원본 동등) |
| `OUTDIR` / `WORKDIR` | (cwd) | 출력/중간 산출물 경로 |

> 참고: TrEMBL 포함 시 UniProt 다운로드가 수 GB, 클러스터링에 수 시간/대용량 메모리가 필요할 수 있습니다.
> 먼저 `INCLUDE_UNREVIEWED=false`(Swiss-Prot only)로 파이프라인 동작을 검증한 뒤 전체 빌드를 권장합니다.
