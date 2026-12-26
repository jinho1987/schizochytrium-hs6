# 1차 클로닝 세트 주문서

영문 원본: [`ORDER_SHEET_round1`](../ORDER_SHEET_round1.html) —
`code/make_order_sheet.py`가 `cloning_round1_proposed.tsv`,
`key_promoters_trimmed.fasta`, `key_promoters_promUTR_spliced.fasta`에서
생성합니다.

> **번역본입니다.** 영문 페이지가 자동 생성되는 기준 문서이고 이 문서는 사람이
> 번역한 것이므로, 파이프라인을 다시 돌리면 어긋날 수 있습니다. 실제 주문 시에는
> [`order_sheet_round1.tsv`](../order_sheet_round1.tsv),
> [`order_sheet_round1_primers.tsv`](../order_sheet_round1_primers.tsv),
> [`order_sheet_round1_synthesis.fasta`](../order_sheet_round1_synthesis.fasta)를
> 기준으로 하십시오.

여기 나오는 서열은 **등록번호가 없는 미출판 조립본에서 계산으로 예측한 결과**이며,
세포에서 검증된 것은 하나도 없습니다.

## 무엇을 주문하는가

프로모터마다 부품 유형이 두 가지이고, 둘 다 같은 추정 TSS를 기준으로 합니다.

- **`promoter`** — 절단된 프로모터 단독, MoClo overhang `GGAG ... TACT`
- **`promoter_5UTR`** — 절단된 프로모터 + 스플라이싱된 천연 5'UTR, `GGAG ... AATG`

프로모터 단독 세트만 주문하면 조각 12개에 합성 16,764 bp입니다. 두 유형을 모두
주문하면 조각 23개에 33,571 bp입니다. PCR 경로를 택하면 대신 올리고 46개가
필요합니다.

| 유전자 | 산물 | TPM | 부품 bp | 조각 bp | 효소 | 비고 |
|---|---|---|---|---|---|---|
| `g1020` | Peptidyl-prolyl cis-trans isomerase | 2759 | 1500 | 1526 | BsaI | – |
| `g7001` | Large ribosomal subunit protein P1 | 1144 | 1500 | 1526 | BsaI | – |
| `g35` | Ubiquitin-conjugating enzyme E2-17 kDa | 1846 | 1500 | 1526 | BsaI | – |
| `g227` | Elongation factor 2 | 1605 | 1500 | 1528 | BbsI | – |
| `g3711` | Large ribosomal subunit protein eL28 | 1055 | 1088 | 1114 | BsaI | – |
| `g5973` | Cytochrome c oxidase subunit 6b-3 | 2087 | 1500 | 1528 | BbsI | – |
| `g10972` | Legumain | 1113 | 1074 | 1100 | BsaI | – |
| `g1827` | Probable dual specificity protein phosphatase | 929 | 1500 | 1526 | BsmBI | – |
| `g4898` | Oxidoreductase NAD-binding domain protein 1 | 734 | 1500 | 1526 | BsaI | 단일염기 반복 8 bp; 인식서열 제거(domesticated) |
| `g11838` | *SwissProt 히트 없음* | 292 | 1500 | 1526 | BsaI | 단일염기 반복 9 bp |
| `g7377` | Sulfotransferase ssu-1 | 139 | 786 | 812 | BsaI | 단일염기 반복 9 bp |
| `g10467` | Carnitine monooxygenase oxygenase subunit | 102 | 1500 | 1526 | BsaI | 단일염기 반복 20 bp |

## 타입 IIS 효소 선택

인식서열 수는 **실제로 주문할 서열에 대해 다시 계산했습니다.**
`cloning_round1_proposed.tsv`의 `type_IIS_sites` 열은 이전 단계의 길이 보정
영역에서 측정한 값이므로 이 서열들에는 적용되지 않습니다.

모든 부품에는 내부를 전혀 자르지 않으면서 4-nt 융합 부위(fusion site)를 만들 수
있는 효소가 최소 하나 존재합니다. 예외는 `g4898`(내부 인식서열: BsaI 2개,
BsmBI 2개, BbsI 1개)입니다. SapI는 3-nt overhang을 남기므로 선택지가 아닙니다.
그래서 이 프로모터는 BsaI용으로 **인식서열 제거(domestication)를 했으며**,
인식서열마다 염기 1개를 바꿨습니다(`domestication_changes` 열, FASTA 머리글의
`domesticated` 표기). 나머지 프로모터는 천연 서열을 그대로 씁니다. 대안은 타입
IIS 효소 없이 천연 서열을 조립하는 것입니다(HiFi 또는 Gibson 조립). 12개 중
8개는 그대로 BsaI로 조립되고, `g1827`은 BsmBI, `g227`과 `g5973`은 BbsI를 씁니다.

`g5973`은 따로 설명할 가치가 있습니다. BsaI는 이 프로모터 내부를 전혀 자르지
않지만, 부품이 `ACC`로 시작하므로 앞에 MoClo `GGAG` overhang이 붙으면
`GGAGACC`가 되고, 여기에는 역방향 BsaI 인식서열인 `GAGACC`가 포함됩니다. 이
서열은 overhang을 붙인 뒤에야 생기므로 부품 서열만 세면 놓칩니다. 그래서 BbsI를
씁니다. `enzymes_rejected_junction_site` 열에 이 내용이 기록되어 있습니다.

## 합성 위험

`g10467`은 TSS 상류 298–318 bp에 **20 bp poly-T 반복**이 있습니다. 대부분의
업체가 거부하거나 추가 비용을 청구하며, 시퀀싱에서도 polymerase slippage가
일어날 수 있는 지점입니다. `g11838`과 `g7377`(9 bp), `g4898`(8 bp)은 상대적으로
경미합니다. GC 함량은 12개 전체에서 35–51%이므로 GC는 어디서도 문제가 되지
않습니다.

프로모터는 **3' 쪽**에 정렬되어 있으므로, 반복 아래에서 절단한다는 것은 TSS 쪽을
남기고 상류 전체를 버린다는 뜻입니다. `g10467`에서는 그 결과 298 bp만 남으며,
프로모터 대부분이 남는 것이 아닙니다. 두 가지 대처법을 모두 만들어 두었습니다 —
[`단일염기 반복 대처`](RUNFREE_VARIANTS.md) 참조.

## 증폭을 택할 경우의 프라이머

[`order_sheet_round1_primers.tsv`](../order_sheet_round1_primers.tsv)에 있습니다.
프라이머 tail은 합성 조각과 동일한 인식서열, spacer, overhang을 담고 있으므로
PCR 산물과 합성 조각은 같은 분자가 됩니다. 결합 부위의 Tm은 61.2–62.9 °C이고,
쌍 내부의 최대 차이는 1.0 °C입니다. 올리고 전체 길이는 31–57 nt입니다. 5' 말단이
부품 경계에 고정되어 길이만 조절할 수 있으므로, AT가 풍부한 경계에서는 62 °C에
도달하기 위해 결합 구간이 길어집니다.

인식서열 제거를 한 `g4898`의 프라이머는 내부 인식서열이 그대로 남아 있는 천연
주형을 증폭합니다. 따라서 Golden Gate 전에 PCR 산물에 같은 염기 변경을 넣어야
합니다(예: overlap PCR). 프라이머 표의 `note` 열에도 이 내용이 적혀 있습니다.

주문 전에 반드시 확인해야 할, 이 문서가 **하지 않은** 두 가지:

- **특이성 검사를 하지 않았습니다.** 프라이머를 조립본에 대해 대조하지 않았습니다.
- **Tm은 최근접 이웃(nearest-neighbour) 추정값**입니다(SantaLucia 통합 파라미터,
  1가 이온 50 mM, 프라이머 250 nM). 업체 계산기의 값과 다를 수 있습니다.

## 파일

| 파일 | 내용 |
|---|---|
| [`order_sheet_round1.tsv`](../order_sheet_round1.tsv) | 부품별 길이, GC, 효소별 인식서열 수, 위험 |
| [`order_sheet_round1_primers.tsv`](../order_sheet_round1_primers.tsv) | 정방향·역방향 프라이머, Tm, GC |
| [`order_sheet_round1_synthesis.fasta`](../order_sheet_round1_synthesis.fasta) | overhang이 부착된 합성용 조각 |
| [`runfree_variants.tsv`](../runfree_variants.tsv) | 반복이 표시된 4개 부품의 대처 변이체 |
| [`runfree_variants_synthesis.fasta`](../runfree_variants_synthesis.fasta) | 위 변이체, overhang 부착 |
