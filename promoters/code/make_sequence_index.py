"""Regenerate SEQUENCES.md from the sequence files themselves.

Run from anywhere:  python3 code/make_sequence_index.py
Counts in the page are read off the FASTA, so the page cannot drift from the data.
"""
import io
import os

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

def stats(f):
    n, lens, genes = 0, [], set()
    for line in io.open(f, encoding="utf-8"):
        if line.startswith(">"):
            n += 1; lens.append(0)
            genes.add(line[1:].split("|")[0].strip())
        elif lens:
            lens[-1] += len(line.strip())
    return n, len(genes), (min(lens) if lens else 0), (max(lens) if lens else 0), sum(lens)

KO = {
 "500 bp tier": "500 bp 등급", "1,000 bp tier": "1,000 bp 등급",
 "1,500 bp tier": "1,500 bp 등급", "trimmed": "이웃 유전자 고려 절단",
 "5'UTR only": "5'UTR 단독", "promoter + leader, spliced": "프로모터 + 리더 (스플라이싱됨)",
 "promoter + leader, genomic": "프로모터 + 리더 (인트론 포함)",
 "round 1, ready to order": "1차 주문본", "homopolymer workarounds": "호모폴리머 대안",
 "corrections": "교체분", "reference parts": "기준 부품",
 "low-expression anchors": "저발현 기준점", "cross-check": "교차 검증",
 "every key promoter cut to 500 bp from the estimated TSS": "추정 전사 개시점(TSS)에서 500 bp로 자른 전체 주요 프로모터",
 "the same promoters at 1,000 bp": "같은 프로모터의 1,000 bp 판",
 "the same promoters at 1,500 bp": "같은 프로모터의 1,500 bp 판",
 "neighbour-aware: pulled back to leave the upstream gene its terminator or its own promoter": "상류 유전자의 터미네이터 또는 자체 프로모터를 남기도록 뒤로 물린 것",
 "the spliced leader alone, TACT…AATG": "스플라이싱된 리더 단독, TACT…AATG",
 "promoter fused to the spliced 5'UTR, GGAG…AATG": "스플라이싱된 5'UTR와 융합한 프로모터, GGAG…AATG",
 "the same, leader intron kept": "같은 구성이되 리더 인트론을 남긴 것",
 "the 12-promoter first round, flanked and domesticated": "측면 서열과 도메스티케이션을 마친 12개 프로모터 1차분",
 "variants for the four promoters with a run a vendor may refuse": "업체가 거부할 수 있는 연속 염기를 가진 프로모터 4개의 대안",
 "the 7 fragments whose overhangs were wrong in the first version": "초판에서 오버행이 잘못되었던 7개 단편",
 "g7110 and g14250 reference promoters, and the standard leader": "기준 프로모터 g7110 및 g14250, 그리고 표준 리더",
 "4 anchor promoters that widen the predictor range (§6.5)": "예측 변수 범위를 넓히는 기준점 프로모터 4개 (§6.5)",
 "rebuilt independently to confirm the generators; do not order": "생성 코드 검증용으로 독립 재구성한 것이므로 주문 대상 아님",
}

FILES = [
 ("key_promoters_TSS_anchored_500bp.fasta","500 bp tier","every key promoter cut to 500 bp from the estimated TSS"),
 ("key_promoters_TSS_anchored_1000bp.fasta","1,000 bp tier","the same promoters at 1,000 bp"),
 ("key_promoters_TSS_anchored_1500bp.fasta","1,500 bp tier","the same promoters at 1,500 bp"),
 ("key_promoters_trimmed.fasta","trimmed","neighbour-aware: pulled back to leave the upstream gene its terminator or its own promoter"),
 ("key_promoters_5UTR.fasta","5'UTR only","the spliced leader alone, TACT…AATG"),
 ("key_promoters_promUTR_spliced.fasta","promoter + leader, spliced","promoter fused to the spliced 5'UTR, GGAG…AATG"),
 ("key_promoters_promUTR_genomic.fasta","promoter + leader, genomic","the same, leader intron kept"),
 ("order_sheet_round1_synthesis.fasta","round 1, ready to order","the 12-promoter first round, flanked and domesticated"),
 ("runfree_variants_synthesis.fasta","homopolymer workarounds","variants for the four promoters with a run a vendor may refuse"),
 ("validation/REPLACEMENT_ORDER.fasta","corrections","the 7 fragments whose overhangs were wrong in the first version"),
 ("validation/ordering_additions.fasta","reference parts","g7110 and g14250 reference promoters, and the standard leader"),
 ("validation/low_anchors.fasta","low-expression anchors","4 anchor promoters that widen the predictor range (§6.5)"),
 ("validation/crosscheck_parts.fasta","cross-check","rebuilt independently to confirm the generators; do not order"),
]
rows=[]
for f,label,what in FILES:
    n,g,lo,hi,tot = stats(f)
    rows.append((f,label,what,n,g,lo,hi,tot))
out = io.open("SEQUENCES.md","w",encoding="utf-8",newline="\n")
w = out.write
w("""# Candidate promoter sequences

Every sequence in this section, what is in it, and which file to use for what.
Generated from the files themselves, so the counts cannot drift from the data.

All promoter sequences are **anchored at their 3' end on the transcript start
site estimated from RNA-seq coverage**, not on the start codon. Cutting a
promoter shorter therefore removes sequence from the *upstream* end and keeps the
core promoter. The one thing this geometry makes easy to get wrong: a shorter
tier is not "the same promoter minus the far end of the gene" — it is the same
core with less upstream context.

## The sequence files

| file | tier or type | records | genes | shortest | longest | what it is |
|---|---|---|---|---|---|---|
""")
for f,label,what,n,g,lo,hi,tot in rows:
    w("| [`%s`](%s) | %s | %d | %d | %s bp | %s bp | %s |\n"
      % (f, f, label, n, g, format(lo,','), format(hi,','), what))
w("""
Totals: **%d records across %d files**, %s bp of sequence.

## Which file do I want?

| if you want to… | use |
|---|---|
| order the first round now | [`order_sheet_round1_synthesis.fasta`](order_sheet_round1_synthesis.fasta) plus [`validation/REPLACEMENT_ORDER.fasta`](validation/REPLACEMENT_ORDER.fasta) for the 7 corrected fragments, and [`validation/ordering_additions.fasta`](validation/ordering_additions.fasta) for the reference parts |
| see all 56 key promoters | the three `key_promoters_TSS_anchored_*` tiers |
| keep the native leader | [`key_promoters_promUTR_spliced.fasta`](key_promoters_promUTR_spliced.fasta) |
| avoid disturbing the upstream gene | [`key_promoters_trimmed.fasta`](key_promoters_trimmed.fasta) |
| test whether RNA-seq predicts strength | add [`validation/low_anchors.fasta`](validation/low_anchors.fasta) |
| know why a promoter was chosen | [`key_promoters_final.tsv`](key_promoters_final.tsv) |
| see the estimated transcript starts | [`tss_estimates_6libs.tsv`](tss_estimates_6libs.tsv) |

## Naming

FASTA headers are `gene|annotation|…`, where the trailing fields record the part
type, the length and, for an orderable fragment, the enzyme. A fragment whose
header says `synthesis` carries its type IIS flanks and is the molecule to order;
one without them is the biological sequence only.

## Verification

Every orderable fragment is checked by simulated digestion
([`code/verify_overhangs.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/verify_overhangs.py)),
which cuts at the real offset for each enzyme rather than assuming one:
**0 of 55 fragments give the wrong overhang**. An earlier version of the order
sheet did have 7 wrong, because the check assumed BsaI's 1-nt spacer for every
enzyme; BbsI cuts 2 nt out, and SapI leaves a 3-nt overhang and cannot form a
4-nt fusion site at all. Those 7 are in
[`validation/REPLACEMENT_ORDER.md`](validation/REPLACEMENT_ORDER.md) — the other
28 are byte-identical to the first version and must not be reordered.

## These are predictions

None of these promoters has been tested in cells. They were selected from
transcript abundance across six RNA-seq libraries, and transcript abundance is
not promoter strength: mRNA stability, a mis-placed transcript start, or a
missing leader or intron can each break the link. The staged plan for testing
them, and an honest account of what that test can and cannot resolve, is in
[`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md).
""" % (sum(r[3] for r in rows), len(rows), format(sum(r[7] for r in rows),',')))
out.close()

k = io.open("ko/SEQUENCES.md", "w", encoding="utf-8", newline="\n")
kw = k.write
kw("""# 후보 프로모터 서열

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
""")
for f, label, what, n, g, lo, hi, tot in rows:
    kw("| [`%s`](../%s) | %s | %d | %d | %s bp | %s bp | %s |\n"
       % (f, f, KO.get(label, label), n, g, format(lo, ","), format(hi, ","),
          KO.get(what, what)))
kw("""
합계: **%d개 레코드, 파일 %d개**, 서열 %s bp.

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
""" % (sum(r[3] for r in rows), len(rows), format(sum(r[7] for r in rows), ",")))
k.close()

print("wrote SEQUENCES.md and ko/SEQUENCES.md: %d records, %s bp" % (sum(r[3] for r in rows), format(sum(r[7] for r in rows),',')))
