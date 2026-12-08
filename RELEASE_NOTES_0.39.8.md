# Swig 0.39.8

Swig 0.39.8 corrects the V framework (FWR) and CDR boundaries of germline
sets whose IMGT gapping is off the human grid. V, D and J calls, junctions
and CDR3 do not change.

## The problem

Swig cut an IMGT-gapped V-REGION at fixed gapped columns: FWR1 ends at
column 78, CDR1 at 114, FWR2 at 165, CDR2 at 195. Those columns are the
human grid. IMGT gaps some sets elsewhere. Rhesus IGHV, for example, has a
gap codon at codon 16 as well as at codon 10. There the fixed columns cut
FWR1 one codon early and CDR1, FWR2 and CDR2 two codons early, although
Cys23 sits where it does in human. All 103 rhesus IGHV in the bundled pack
carried `SWIGMETA=…,0,72,72,93,93,144,144,168,…`, whereas IgBLAST puts
them at 75, 99, 150 and 174.

`prepare-reference` transfers the pack's cuts to the alleles of a user's
germline set by alignment, so the shift reached every reference prepared
for rhesus. On GenAIRR rhesus IGH reads, swig's FWR1–FWR3 boundaries
differed from IgBLAST's by 1.5–6 nt on average, while MiXCR, which places
its regions on conserved anchors, differed only in FWR3.

## What changes

- **Cuts follow Cys23 and Trp41** (`src/v-region-anchors.ts`). Swig checks
  the gapped-column cuts against the in-frame Cys23 and Trp41. If either
  one is off its cut, the cuts are rebuilt from them: FWR1 ends 12 nt after
  Cys23's first base, CDR1 ends 6 nt before Trp41's, FWR2 is 17 codons, and
  CDR2's end moves as far as Trp41 did. If an anchor needed to rebuild the
  cuts is missing (a mutated Trp41, say), the gapped cuts are refused rather
  than guessed. Human and other species follow the same rule.
- **Every transfer is checked.** A V's cuts transferred from a relative must
  end FWR1 12 nt after the V's own Cys23. If that Cys is mutated, the
  relative's Cys codon must align to it base for base. Cuts that land inside
  a codon are moved to the nearest codon boundary, and a relative whose cuts
  already keep the codon frame is preferred. A transfer from a shifted
  relative is re-cut or rejected (diagnostics: `shifted_v_anchor`,
  `missing_cys23`).
- **The bundled pack is re-cut**: `imgt-202632-7-swig-0.8`. Across the pack,
  2,238 V alleles were re-cut and 137 took their cuts from an annotated
  relative. 47, whose anchors could not be found, now carry no region
  coordinates instead of wrong ones. `scripts/reanchor-reference-pack.mjs`
  re-cuts a pack, and `scripts/build-imgt-reference-pack.mjs` applies the
  same step.

**Rerun `swig-cli prepare-reference`** for references prepared with 0.39.7
or earlier: their `SWIGMETA` holds the shifted cuts.

## Validation

GenAIRR 2.3.1's IMGT V sets (human, mouse, rat, rabbit, rhesus; 3,428
alleles) were scored against IgBLAST 1.22's annotation of each allele. The
number of alleles that agree on all four FWR1–CDR2 cuts rose from 2,550 to
3,377. Every set that was already right (human, mouse IGH/IGK/TRB, rat IGK,
rabbit) is unchanged.

`prepare-reference -organism rhesus_monkey` on GenAIRR's `rhesus_igh`
V set (125 alleles):

| | FWR1 end | Alleles matching IgBLAST on all cuts |
|---|---|---|
| 0.39.7 | 72 ×122, 66 ×2, 75 ×1 | 0 |
| 0.39.8 | 75 ×122, 78 ×1, 2 unresolved | 123 of 123 |

On 5,000 GenAIRR rhesus IGH reads at 5 % S5F SHM, this table gives the mean
absolute difference from IgBLAST in region start and end (nt):

| | FWR1 | CDR1 | FWR2 | CDR2 | FWR3 | CDR3 | FWR4 |
|---|---|---|---|---|---|---|---|
| 0.39.7 | 1.49 | 4.48 | 6.00 | 6.00 | 3.01 | 0.00 | 0.04 |
| 0.39.8 | 0.07 | 0.06 | 0.00 | 0.00 | 0.01 | 0.00 | 0.04 |

V, D and J calls, junctions and productivity are identical on every read.

## Known limits

- IGHV3-35*01 and *02 (rhesus) lose codons 24–26 right after Cys23. IMGT
  ends their FWR1 3 nt after Cys23, which the Cys23 + 12 rule cannot
  express, so they are left without region coordinates.
- No anchor closes CDR2. In a few rhesus IGLV5 alleles the gaps misplaced
  inside FWR2 and CDR2 leave CDR2's end 6 nt short of IgBLAST's.
