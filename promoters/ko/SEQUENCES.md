# 후보 프로모터 서열

이 영역의 모든 서열 파일과 그 내용, 용도별 선택 기준입니다.
파일 자체에서 자동 생성되므로 수치가 데이터와 어긋나지 않습니다.

*번역본입니다. 수치나 설명이 다를 경우
[영문 `SEQUENCES.md`](../SEQUENCES.md)가 기준입니다. 주문은 번역문이 아니라
`.fasta` / `.tsv` 파일의 실제 서열을 기준으로 하십시오.*

모든 프로모터 서열의 3' 말단은 개시 코돈이 아니라 **RNA-seq 커버리지에서 추정한
전사 개시점(TSS)에 맞춰져 있습니다.** 따라서 프로모터를 짧게 자르면 *상류* 쪽
서열이 제거되고 코어 프로모터는 남습니다. 여기서 오해하기 쉬운 점 한 가지: 짧은
등급은 "유전자에서 먼 쪽을 뺀 같은 프로모터"가 아니라, **상류 문맥이 줄어든 같은
코어**입니다.

## 서열 파일

| 파일 | 등급·종류 | 레코드 | 유전자 | 최단 | 최장 | 내용 |
|---|---|---|---|---|---|---|
| [`key_promoters_TSS_anchored_500bp.fasta`](../key_promoters_TSS_anchored_500bp.fasta) | 500 bp 등급 | 53 | 53 | 346 bp | 500 bp | 추정 전사 개시점(TSS)에서 500 bp로 자른 전체 주요 프로모터 |
| [`key_promoters_TSS_anchored_1000bp.fasta`](../key_promoters_TSS_anchored_1000bp.fasta) | 1,000 bp 등급 | 53 | 53 | 346 bp | 1,000 bp | 같은 프로모터의 1,000 bp 판 |
| [`key_promoters_TSS_anchored_1500bp.fasta`](../key_promoters_TSS_anchored_1500bp.fasta) | 1,500 bp 등급 | 53 | 53 | 346 bp | 1,500 bp | 같은 프로모터의 1,500 bp 판 |
| [`key_promoters_trimmed.fasta`](../key_promoters_trimmed.fasta) | 이웃 유전자 고려 절단 | 51 | 51 | 310 bp | 1,500 bp | 상류 유전자의 터미네이터 또는 자체 프로모터를 남기도록 뒤로 물린 것 |
| [`key_promoters_5UTR.fasta`](../key_promoters_5UTR.fasta) | 5'UTR 단독 | 41 | 41 | 8 bp | 1,603 bp | 스플라이싱된 리더 단독, TACT…AATG |
| [`key_promoters_promUTR_spliced.fasta`](../key_promoters_promUTR_spliced.fasta) | 프로모터 + 리더 (스플라이싱됨) | 38 | 38 | 350 bp | 1,945 bp | 스플라이싱된 5'UTR와 융합한 프로모터, GGAG…AATG |
| [`key_promoters_promUTR_genomic.fasta`](../key_promoters_promUTR_genomic.fasta) | 프로모터 + 리더 (인트론 포함) | 38 | 38 | 350 bp | 3,103 bp | 같은 구성이되 리더 인트론을 남긴 것 |
| [`order_sheet_round1_synthesis.fasta`](../order_sheet_round1_synthesis.fasta) | 1차 주문본 | 23 | 12 | 812 bp | 1,956 bp | 측면 서열과 도메스티케이션을 마친 12개 프로모터 1차분 |
| [`runfree_variants_synthesis.fasta`](../runfree_variants_synthesis.fasta) | 호모폴리머 대안 | 12 | 4 | 324 bp | 1,877 bp | 업체가 거부할 수 있는 연속 염기를 가진 프로모터 4개의 대안 |
| [`validation/REPLACEMENT_ORDER.fasta`](../validation/REPLACEMENT_ORDER.fasta) | 교체분 | 7 | 3 | 1,525 bp | 1,605 bp | 초판에서 오버행이 잘못되었던 7개 단편 |
| [`validation/ordering_additions.fasta`](../validation/ordering_additions.fasta) | 기준 부품 | 5 | 3 | 76 bp | 1,576 bp | 기준 프로모터 g7110 및 g14250, 그리고 표준 리더 |
| [`validation/low_anchors.fasta`](../validation/low_anchors.fasta) | 저발현 기준점 | 8 | 4 | 498 bp | 1,653 bp | 예측 변수 범위를 넓히는 기준점 프로모터 4개 (§6.5) |
| [`validation/crosscheck_parts.fasta`](../validation/crosscheck_parts.fasta) | 교차 검증 | 5 | 3 | 1,526 bp | 1,605 bp | 생성 코드 검증용으로 독립 재구성한 것이므로 주문 대상 아님 |

합계: **387개 레코드, 파일 13개**, 서열 431,488 bp.

## 어떤 파일을 쓰면 되나요?

| 목적 | 파일 |
|---|---|
| 지금 1차분을 주문한다 | [`order_sheet_round1_synthesis.fasta`](../order_sheet_round1_synthesis.fasta) + 교체된 7개 단편 [`validation/REPLACEMENT_ORDER.fasta`](../validation/REPLACEMENT_ORDER.fasta) + 기준 부품 [`validation/ordering_additions.fasta`](../validation/ordering_additions.fasta) |
| 주요 프로모터 56개를 모두 본다 | `key_promoters_TSS_anchored_*` 세 등급 |
| 천연 리더를 유지한다 | [`key_promoters_promUTR_spliced.fasta`](../key_promoters_promUTR_spliced.fasta) |
| 상류 유전자를 건드리지 않는다 | [`key_promoters_trimmed.fasta`](../key_promoters_trimmed.fasta) |
| RNA-seq가 세기를 예측하는지 검증한다 | [`validation/low_anchors.fasta`](../validation/low_anchors.fasta)를 함께 사용 |
| 선정 근거를 확인한다 | [`key_promoters_final.tsv`](../key_promoters_final.tsv) |
| 추정된 전사 개시점을 본다 | [`tss_estimates_6libs.tsv`](../tss_estimates_6libs.tsv) |

## 명명 규칙

FASTA 헤더는 `유전자|주석|…` 형식이며, 뒤쪽 항목에 부품 종류, 길이, 그리고 주문
가능한 단편의 경우 사용 효소가 기록되어 있습니다. 헤더에 `synthesis`가 있는 단편은
type IIS 측면 서열을 포함한 **실제 주문 대상 분자**이고, 없는 것은 생물학적 서열
자체입니다.

## 검증

주문 대상 단편은 모두 모의 제한효소 절단으로 검증했습니다
([`code/verify_overhangs.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/verify_overhangs.py)).
효소마다 실제 절단 위치를 적용합니다: **55개 단편 중 오버행이 잘못된 것은 0개**.
초판 주문서에서는 7개가 잘못되어 있었는데, 모든 효소에 BsaI의 1 nt 간격을 가정했기
때문입니다. BbsI는 인식 부위에서 2 nt 떨어진 곳을 자르고, SapI는 3 nt 오버행을
남겨 4 nt 융합 부위를 아예 만들 수 없습니다. 해당 7개는
[`validation/REPLACEMENT_ORDER.md`](../validation/REPLACEMENT_ORDER.md)에
있습니다. **나머지 28개는 초판과 바이트 단위로 동일하므로 다시 주문하면 안 됩니다.**

## 이것은 예측입니다

여기 있는 프로모터는 **세포에서 검증된 것이 하나도 없습니다.** RNA-seq 6개
라이브러리의 전사체 존재량으로 선정했으며, 전사체 존재량은 프로모터 세기가
아닙니다. mRNA 안정성, 잘못 추정된 전사 개시점, 누락된 리더나 인트론이 각각 그
연결을 끊을 수 있습니다. 검증 계획과 그 검증이 무엇을 밝힐 수 있고 무엇을 밝힐 수
없는지는 [`ko/VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md)에 정리했습니다.
