# Hecatomb DB 재빌드 & 자동 업데이트 (db_build)

Hecatomb 의 참조 DB는 원본 저장소에 빌드 스크립트 없이 **미리 빌드된 결과물만 S3로 배포**되며,
그 S3 원본은 **2021-09-20** 빌드 이후 갱신되지 않았습니다. 이 디렉토리는 동일한 DB를
**최신 공개 서열로 직접 재빌드**하고, **주기적으로 자동 업데이트**하기 위한 도구 모음입니다.

## 구성

```
db_build/
├── common.sh                     # 공통 함수(경로탐지/배치/백업/버전기록)
├── update_all_databases.sh       # 통합 오케스트레이터 (빌드→검증→배치→점검)
├── check_databases.sh            # 배치된 DB 무결성 점검
├── setup_schedule.sh             # cron 주기 실행 등록/해제
├── virus_primary_aa/             # ✅ 검증·배치 완료
│   ├── build_virus_primary_aa.sh
│   └── validate_roundtrip.sh
├── virus_primary_nt/
│   ├── build_virus_primary_nt.sh
│   └── validate_nt.sh
├── virus_secondary_aa/
│   └── build_virus_secondary_aa.sh
└── virus_secondary_nt/
    └── build_virus_secondary_nt.sh
```

## DB별 빌드 방식 (역공학 결과)

| DB | 소스 | 빌드 방식 | taxID |
|----|------|-----------|-------|
| `virus_primary_aa`   | UniProtKB Viruses 단백질 | linclust 99% 대표서열 | `createtaxdb`(헤더 `OX=`) |
| `virus_secondary_aa` | UniRef50 + virus       | 헤더 OX= 변환, 클러스터 없음 | `createtaxdb`(헤더 `OX=`) + `*.dmp` |
| `virus_primary_nt`   | NCBI Virus genome      | tid\| 헤더 + linclust 100% | 헤더 `tid\|taxid\|` |
| `virus_secondary_nt` | RefSeq host/dietary genome | tid\| 헤더 + linclust 100% | 헤더 `tid\|taxid\|` |

## ⚠️ 절대 깨면 안 되는 호환성 규약

hecatomb 본체 파싱이 **하드코딩으로 가정**하는 포맷. 재빌드 시 반드시 유지:

1. **AA 헤더 = UniProt 원형**: `db|accession|entry desc OS=.. OX=<taxid> ..`
   - `scripts/aaBigtable.py:66` : `re.sub(r".*\||[a-zA-Z]+=.*", "", theader)`
   - taxID는 헤더 `OX=` → mmseqs `createtaxdb` → `sequenceDB_mapping`
2. **NT 헤더 = `tid|<taxid>|<accession> desc`**
   - `rules/annotation/read_annotation.smk:283-285` : `sed 's/tid|//' | sed 's/|.*//'`
3. **AA secondary**: `sequenceDB_mapping` + 번들 `*.dmp` 필수 (`--lca-mode 2` 내장 LCA)
4. 최종 lineage는 `taxonkit reformat2`(커스텀 포크) 사용

## 사용법

### 사전 준비 (빌드 도구 env)
```bash
mamba create -y -n hecatomb-dbbuild -c conda-forge -c bioconda \
  ncbi-datasets-cli taxonkit seqkit pigz
# mmseqs 는 hecatomb env 의 검증된 바이너리를 사용(PATH 우선)
```

### 전체 업데이트 (권장 진입점)
```bash
conda activate hecatomb-dbbuild
export PATH="$(conda info --base)/envs/hecatomb/bin:$PATH"   # 검증된 mmseqs

# 전체 DB 빌드 → 검증 → 배치(기존본 자동 백업)
./update_all_databases.sh --threads 24

# 특정 DB만
./update_all_databases.sh --threads 24 virus_primary_nt

# 빌드/검증만, 배치 안 함
./update_all_databases.sh --threads 24 --no-deploy
```

### 개별 빌드
```bash
THREADS=24 OUTDIR=/path/out WORKDIR=/path/work \
  virus_primary_aa/build_virus_primary_aa.sh
virus_primary_aa/validate_roundtrip.sh /path/out/sequenceDB
```

### DB 점검 (무결성 확인)
```bash
./check_databases.sh           # 4개 DB 의 파일완비/dbtype/서열수/빌드정보 표 출력
./check_databases.sh --quiet   # 요약만, 이상 시 exit 1 (cron/CI 용)
```
- 점검 항목: 필수 파일(aa 13개·nt 8개) 존재, dbtype(aa=aminoacid/nt=nucleotide),
  index↔lookup 서열 수 일치, `DB_BUILD_INFO.txt` 빌드일·소스
- `update_all_databases.sh` 는 배치 후 이 점검을 자동 호출한다.

### 주기적 자동 업데이트 (cron)
```bash
./setup_schedule.sh install --cron "0 3 1 * *" --threads 24   # 매월 1일 03:00
./setup_schedule.sh status
./setup_schedule.sh remove
```

## 배치·백업·버전

- 배치 시 기존 DB는 `<name>.bak.YYYYMMDD` 로 자동 백업 → 문제 시 즉시 롤백
- 각 DB 디렉토리에 `DB_BUILD_INFO.txt`(빌드일/소스/서열수) 기록
- DB 루트에 `DB_VERSION.txt` 통합 요약 갱신

## 진행 현황

- [x] `virus_primary_aa` — 재빌드·검증·배치 완료 (1.84M → **2.28M** 서열)
- [~] `virus_primary_nt` — 빌드 스크립트 + 소규모 검증
- [~] `virus_secondary_aa` — 빌드 스크립트 (UniRef50 ~12.7GB, 대용량)
- [~] `virus_secondary_nt` — 빌드 스크립트 (host/dietary, best-effort)

> 참고: UniProt/NCBI 다운로드 속도와 디스크 여유에 따라 전체 빌드에 수 시간이 걸릴 수 있습니다.
> `virus_secondary_aa`(UniRef50)는 압축 12.7GB로 가장 무거우며 수백 GB 임시 공간이 필요합니다.
