# Query to SKKU (Ji-San Ha) — genome pipeline details for the HS6 manuscript

Drafted 1 Dec 2026. Covers all ten SKKU items from the open list in
`DRAFT_genome_transcriptome_full.md`, plus the STREME provenance question
(reassigned from the RNA-seq provider — see the note at the end) and authorship.

Written in Korean, since the recipient is a Korean colleague, with technical
terms left in English. An English version of the same questions is at the end
for checking. Fill in the recipient's title and your own name before sending.

**Recipient:** 하지산, 성균관대학교 — consider cc'ing Dr. Yoon.

---

## 제목

Schizochytrium HS6 유전체 분석 관련 문의 — 논문 Methods 작성용 (TBD230999)

## 본문

[하지산 박사님]께

안녕하십니까, [성명]입니다.

HS6(*Schizochytrium* sp. #4 유래 비유전자변형 돌연변이주) 관련 논문을 준비하고
있으며, Chemical Engineering Journal 투고를 목표로 하고 있습니다. 2025년 9월에
전달받은 분석 자료를 바탕으로 Materials and Methods의 유전체·전사체 부분을
작성하였는데, 재현 가능한 수준으로 기술하기 위해 확인이 필요한 항목들을 아래와
같이 정리하였습니다.

대부분은 버전 정보나 설정값이어서 바로 답해주실 수 있을 것으로 생각됩니다.
각 항목의 화살표 뒤에 바로 적어 회신해 주시면 그대로 반영하겠습니다.
확인이 어려운 항목은 "확인 불가"로 표시해 주셔도 괜찮습니다. 그 경우 해당
내용은 논문에서 제외하겠습니다.

### A. 어셈블리

1. hifiasm, Flye, MaSuRCA, NextDenovo 네 가지 어셈블리 중 최종적으로 선택된
   것은 무엇이며, 선택 기준은 무엇이었습니까?
   →

2. Polishing을 수행하셨습니까? NextPolish2를 사용하신 것으로 추정하였으나,
   전달받은 파이프라인에는 polishing 단계가 명시되어 있지 않습니다.
   →

3. Theragen에서 생산한 HS6 Illumina short read(36,524,854 reads, 5.52 Gb)가
   어셈블리 과정에서 사용된 곳이 있습니까? 현재 저희가 파악한 바로는 HiFi read
   만으로 어셈블리가 이루어진 것으로 보여, 이 데이터의 용도를 특정하지 못하고
   있습니다. Polishing에 사용되었다면 2번과 함께 답해주시면 됩니다.
   →

4. 다음 도구들의 버전을 알려주실 수 있겠습니까?
   Rascaf / LR_gapcloser / tidk / earlGrey / Delly / mosdepth / MUMmer /
   Circos / RNAfold (ViennaRNA)
   →

### B. BUSCO

5. 최종 annotated 어셈블리의 BUSCO 값을 하나의 수치로 특정해 주시기 바랍니다.
   전달받은 자료에는 90.2–90.6% complete로 범위가 기재되어 있으나, 단일
   어셈블리는 단일 수치를 가져야 합니다. 또한 별도로 받은 `BUSCO_results.txt`
   에는 226/255 complete(88.6%), 7 fragmented, 22 missing으로 되어 있어 서로
   맞지 않습니다. 논문에 기재할 어셈블리에 해당하는 run과 그 수치를
   알려주십시오.
   →

6. 최종 어셈블리에 대해 `stramenopiles_odb10` lineage BUSCO를 추가로 돌려주실
   수 있겠습니까? Theragen 보고서의 95.0% complete 값은 이전 Canu 어셈블리
   기준이므로 사용할 수 없습니다. 어려우시면 `eukaryota_odb10` 결과만으로
   기재하겠습니다.
   →

### C. 유전자 예측

7. BRAKER3(RNA mode)에 입력된 RNA library는 무엇입니까? 자료의 trimming table
   에 mRNA pair 약 7.9 Gb가 기재되어 있어, Theragen TBD230999(order 18593,
   TruSeq Stranded mRNA, 8.36 Gb) 샘플로 추정하였습니다. 발현 분석에 사용한
   Lexogen CORALL library 6종과는 별개인지 확인이 필요합니다. annotation이
   발현 분석과 독립적인지 여부가 달라지므로 심사 과정에서 지적될 수 있는
   부분입니다.
   →

### D. Variant 분석

8. Consensus 비교 scan의 filter 설정값을 알려주십시오. permissive와 strict
   각각의 기준이 필요합니다. 참고로 저희 쪽 예비 분석에서는 bcftools mpileup
   `-Q 30 -q 30`에 biallelic SNP / MAF / depth filter를 적용하였습니다.
   →

9. Structural variant 검출에 Delly 외에 사용하신 두 번째 방법은 무엇입니까?
   결과에 "두 가지 이상의 방법에서 공통으로 지지된 SV는 없음"으로 기재하려면
   두 방법을 모두 명시해야 합니다.
   →

10. 모주(#4)에 대해 생성된 short-read 어셈블리(RGAAT, SPAdes)가 최종 분석에
    사용되었습니까, 아니면 예비 검토용이었습니까?
    →

### E. Promoter motif 분석

11. Promoter 영역의 cis-regulatory motif 분석(STREME)을 수행하신 적이
    있습니까? 원고에 STREME 결과(MCAT, long-chain fatty acid–CoA ligase,
    alkane monooxygenase 유전자의 promoter에서 공통 motif, *P* = 3.2 × 10⁻⁷)가
    인용되어 있으나, 저희 쪽에 해당 출력 파일이 없고 전달받은 자료에도 관련
    내용이 없어 출처를 확인하고 있습니다. 수행하지 않으셨다면 저희가 다시
    분석하거나 해당 내용을 원고에서 삭제할 예정입니다.
    →

### F. 저자 관련

12. 유전체 분석 기여에 대해 공동저자로 기재하고자 합니다. 아래 정보를
    알려주시면 반영하겠습니다.
    - 영문 성명:
    - 영문 소속:
    - ORCID:
    - CRediT 해당 항목(예: Formal analysis, Software, Data curation,
      Writing – review & editing):
    →

바쁘신 중에 번거롭게 해서 죄송합니다. 회신 주시면 Methods에 정확히 반영하고,
초고가 정리되는 대로 공유드리겠습니다.

감사합니다.

[성명]
[소속 / 연락처]

---

## English key (not for sending — for checking the Korean above)

| # | Question | Open-list item |
|---|---|---|
| 1 | Which of the four assemblies was selected, and on what criterion | 3 |
| 2 | Was polishing run (NextPolish2 assumed, pipeline records none) | 4 |
| 3 | What were the HS6 Illumina short reads used for | 12 |
| 4 | Versions for the nine tools | 5 |
| 5 | Single BUSCO value for the deposited assembly; range vs 88.6% conflict | 6 |
| 6 | Can `stramenopiles_odb10` be run on the final assembly | 7 |
| 7 | Which RNA library fed BRAKER3 | 11 |
| 8 | Filter settings for the consensus-comparison scan | 9 |
| 9 | The second structural-variant method | 8 |
| 10 | Were the parental RGAAT / SPAdes assemblies used | 10 |
| 11 | Did they run the STREME promoter-motif analysis | 14, reassigned |
| 12 | Name, affiliation, ORCID and CRediT roles | 15 |

All ten SKKU items (3–12) are covered, plus two.

### Note on the STREME question

Item 14 was filed under "RNA-seq provider", which cannot be right — a provider
supplying Lexogen CORALL libraries and NextSeq runs would not perform motif
discovery. Checked on 1 Dec 2026:

- no STREME or motif output anywhere under the RNA-seq analysis tree or the
  manuscript folders
- the SKKU deck contains none of `STREME`, `MEME`, `motif`, `promoter`, `MCAT`
  or `alkane` in any slide

So the *P* = 3.2 × 10⁻⁷ figure in §3.4 currently has no retrievable source.
Question 11 exists to rule SKKU in or out. If they did not run it, the options
are to rerun it (the MEME suite is not installed locally, and win-64 has the
same packaging problem as BUSCO) or to delete the claim. A specific *P* value
with no file behind it is the kind of thing that does not survive a data
availability request.

### Still to send elsewhere

Two items go to Theragen Bio, not SKKU (quote project TBD230999):

1. SMRT Link version used for CCS calling
2. Confirmation of the DNA extraction kit, if the CTAB protocol differed

And one is internal: RNA extraction method and RNA integrity values (item 13),
which should be in the lab records rather than with any provider.
