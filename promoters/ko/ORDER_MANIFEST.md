# 무엇을 주문해야 하는가

주문 파일 자체에서 생성한 통합 목록입니다. 세포에서 검증된 것은 하나도 없습니다.

*번역본입니다. 수치가 다를 경우 [영문 `ORDER_MANIFEST.md`](../ORDER_MANIFEST.md)가
기준이며, **주문은 반드시 `.fasta` 파일의 실제 서열로 하십시오.***

**상황이 두 가지이고, 각각 주문 내용이 다릅니다. 해당하는 쪽만 보십시오.**

## A. 처음 주문하는 경우 (아직 아무것도 주문하지 않음)

[`validation/order_manifest_fresh.fasta`](../validation/order_manifest_fresh.fasta)를
주문하십시오 — **단편 36개, 49,282 bp**. 이 파일에는 **이미 교정된 오버행이
들어 있으므로, `validation/REPLACEMENT_ORDER.fasta`를 함께 주문하면 안 됩니다.**
그 파일은 B의 경우에만 필요합니다.

| 구성 | 부품 수 | bp | 내용 |
|---|---|---|---|
| 12개 프로모터 패널 | 15 | 22,073 | 1차 패널 (4개는 아래 대안으로 대체) |
| 호모폴리머 대안 (선택된 변이체) | 8 | 10,802 | 해당 유전자의 패널 부품을 **대체** |
| 기준 프로모터 + 표준 리더 | 5 | 6,277 | in-cis 기준 프로모터와 표준 리더 |
| 저발현 기준점 | 8 | 10,130 | 예측 변수 범위를 넓히는 기준점 |
| **합계** | **36** | **49,282** | |

## B. 초판 주문서로 이미 주문한 경우

초판 주문서는 단편 35개 중 7개의 오버행이 잘못되어 있었습니다. 이미 주문했다면
다음만 추가하면 됩니다.

| | |
|---|---|
| 교정된 7개 단편 | [`validation/REPLACEMENT_ORDER.fasta`](../validation/REPLACEMENT_ORDER.fasta), [`REPLACEMENT_ORDER.md`](../validation/REPLACEMENT_ORDER.md) |
| 기준 부품 5개 | [`validation/ordering_additions.fasta`](../validation/ordering_additions.fasta) |
| 저발현 기준점 8개 | [`validation/low_anchors.fasta`](../validation/low_anchors.fasta) |

> **초판의 나머지 28개 단편은 이미 가지고 계신 것과 바이트 단위로 동일합니다.
> 다시 주문하지 마십시오.**

## 왜 일부 패널 부품이 처음 주문 목록에 없는가

프로모터 4개는 업체가 거부할 수 있는 연속 염기(호모폴리머)를 가지고 있어, 패널
부품 **대신** 대안 변이체를 주문합니다. 패널과 12개 변이체를 모두 주문하면 이 4개
프로모터를 두세 번 사는 셈이 됩니다.

| 유전자 | 대신 주문할 것 | 이유 |
|---|---|---|
| `g11838` | truncated 변이체 | 1,169 bp 천연 절단으로 9 bp T 연속을 제거 |
| `g10467` | runcollapsed 변이체 | 20 bp T 연속이 TSS에서 298 bp 떨어져 있어, 절단하면 298 bp만 남으므로 축약판이 낫습니다 |
| `g7377` | runcollapsed 변이체 | 축약만 가능. 연속을 제거하는 절단 지점이 없음 |
| `g4898` | runcollapsed 변이체 | 축약만 가능. BsaI용 도메스티케이션도 적용됨 |

## 합성 대신 PCR로 증폭하는 경우의 프라이머

| 구성 | 파일 |
|---|---|
| 패널 | [`order_sheet_round1_primers.tsv`](../order_sheet_round1_primers.tsv) |
| 교정된 7개 | [`validation/REPLACEMENT_PRIMERS.tsv`](../validation/REPLACEMENT_PRIMERS.tsv) |
| 기준점 | [`validation/low_anchors_primers.tsv`](../validation/low_anchors_primers.tsv) |

프라이머의 tail은 모든 경우에 완성된 단편에서 그대로 잘라내므로, PCR 산물과 합성본이
같은 오버행을 갖는 것이 구조적으로 보장됩니다.

## 검증

처음 주문 목록의 모든 단편을 모의 제한효소 절단으로 재검증했습니다. 이 검증은
단편을 만든 생성 코드와 **독립적인 구현**으로 수행합니다:
**36개 중 오버행이 잘못된 것은 0개.**

> **돈을 쓰기 전에:** [`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md)의
> "한눈에 보기"를 먼저 읽으십시오. **전체 패널보다 0단계가 먼저이며**, 약 3주가
> 걸립니다.
