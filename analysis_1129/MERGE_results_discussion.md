# Merging Results and Discussion — section map

Measured from `HS6_manuscript_30 Nov 2026.docx` (30 Nov, 10:30). Word counts
exclude tracked deletions. Savings are estimates, flagged as such.

**Current state:** Results §3 = 4,174 words across 10 subsections.
Discussion §4 = 3,310 words across 6 subsections plus an 80-word opener.
Combined = **7,484 words**. Total body = 16,953.

---

## Where each Discussion subsection goes

| Now | Words | Moves into | Why |
|---|---|---|---|
| 4. opener | 80 | **cut** | "This study set out to improve…" duplicates the Conclusions opener once the sections merge |
| 4.1 Screening design and its limits | 600 | **3.1** | directly interprets the screen described in 3.1 |
| 4.2 Scale transfer, bottle stage | 443 | **3.3** | mostly literature argument (kLa, shear, power input); little restatement, high value |
| 4.3 Process performance | 828 | **split: 3.2 / 3.4 / 3.5** | the heaviest duplication — see below |
| 4.4 Downstream and operational | 529 | **3.6** | interprets the recovery and flocculation data in 3.6 |
| 4.5 Mutation load and molecular basis | 586 | **keep standalone** | spans every result; see below |
| 4.6 Limitations and outlook | 164 | **keep standalone** | belongs with 4.5 |

## Proposed structure

```
3. Results and discussion
   3.1  EMS mutagenesis and combined growth–lipid screening   (267 + 4.1)
   3.2  Shake-flask validation                                (724 + part of 4.3)
   3.3  Aerated 1-L bottle, and what scale transfer costs     (387 + 4.2)
   3.4  5-L batch: faster substrate conversion                (447 + part of 4.3)
   3.5  Fed-batch operation                                   (567 + part of 4.3)
   3.6  Centrifugal recovery and alkaline flocculation        (705 + 4.4)
   3.7  Fermentation odor                                     (96)
   3.8  Comparative genomics and expression profiling         (84 + 365 + 532)
        3.8.1  Genome: few sites differ
        3.8.2  Expression: coordinated reallocation
4. Mechanistic synthesis and limitations                       (4.5 + 4.6 = 750)
5. Conclusions
```

## The two things that must not be merged

**4.5, the genome–expression synthesis.** Its argument is that *no* mutation
sits in any of the three coordinated programs, so the cause must act in trans —
which only works by holding the genome, the transcriptome and the phenotype
together. Pushed into 3.8.1 it becomes a comment on the variant table and loses
its force. It is also where the g14345 candidate and the trans-acting
hypothesis live.

**4.6, limitations.** Belongs beside 4.5, not scattered. Reviewers look for it
in one place.

## Where the duplication actually is

**4.3 is the main one.** Its opening re-narrates results already given:

> "The faster growth of HS6 is supported across three liquid systems: in shake
> flasks the OD600 at 48 h was 2.25-fold and the growth and glucose-consumption
> AUCs 1.8- and 2.1-fold those of the parent (n = 3, P < 0.001), in aerated
> bottles the OD600 at 48 h was 1.6-fold (n = 2), and in a 5-L batch run HS6
> consumed glucose…"

Every number there is already in 3.2, 3.3 and 3.4. Sitting directly beneath
each result, that scaffolding is unnecessary. **Estimated saving 150–250 words**
from this passage alone, and more from the paragraph transitions that follow it.

**Three smaller restatement openers** disappear the same way, because the
reader has just read the data:

- 4.1 — "The screening stage was deliberately compact." Then re-describes the
  48-h pre-culture and 24-h microplate screen already in 2.3 and 3.1.
- 4.4 — "The sedimentation behavior of HS6 cells has practical consequences."
  Pure setup; 3.6 now ends on exactly that observation.
- 4. opener — 80 words restating the study aim.

**Estimated total saving: 900–1,400 words**, bringing §3 + §4 from 7,484 to
roughly 6,100–6,600 without losing a single argument.

## Order-of-work suggestion

1. Move 4.5 and 4.6 out first, into a new standalone section. They are
   self-contained and this makes the rest easier to see.
2. Merge 4.4 into 3.6 and 4.2 into 3.3. Both are near-lift-and-drop; delete
   only the setup sentence.
3. Merge 4.1 into 3.1, cutting the re-description of the screen protocol.
4. Dismember 4.3 last. It is the hardest because it touches three subsections,
   and it is where most of the saving is.
5. Renumber, then fix every internal cross-reference — the draft refers to
   "Section 4.2" and similar in several places, and those will all be stale.

## Separate from the merge — journal fit

**CEJ**, 10,000 words: achievable. After the merge the body would be roughly
15,500–16,000, so a further ~5,500 still has to come out. The genome and
transcriptome methods (2.10–2.12) plus 3.8 are the obvious candidates if the
omics splits into its own paper.

**LWT**, 5,500 words including the abstract, maximum 5 figures and 5 tables:
not reachable by editing. Results and discussion alone exceed the whole limit.
LWT also excludes *"raw materials (plant or animal) production, breeding and
characterisation without connection to their processability."* A different,
much shorter paper centred on food application would be needed.

**Back matter**, either way: the draft carries BMC-style *Ethics approval* and
*Consent for publication* (both "Not applicable") plus *Abbreviations* and
*Declarations*. Elsevier wants none of those. CRediT and the competing-interest
declaration are already present and stay.
