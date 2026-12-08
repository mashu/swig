/**
 * IMGT FWR/CDR cuts of a V gene, placed by its conserved residues.
 *
 * The IMGT-gapped grid (FWR1 ends at gapped column 78, CDR1 at 114, FWR2 at
 * 165, CDR2 at 195, FWR3 at 312) holds only when the gaps sit in their
 * canonical columns. Some IMGT exports, the rhesus macaque IGHV set among
 * them, put a gap codon in FWR1 at a non-canonical column: the grid then cuts
 * FWR1 one codon early and CDR1 two codons early, although Cys23 sits where
 * it does in human. The cuts here are checked against, and if need be rebuilt
 * from, the anchors that IMGT numbering itself is defined by:
 *
 *   Cys23   FWR1 ends 12 nt after its first base (IMGT 24-26 close FWR1)
 *   Trp41   CDR1 ends 6 nt before its first base (IMGT 39-40 open FWR2)
 *   Cys104  FWR3 ends after its last base (handled by the callers)
 *
 * FWR2-IMGT (39-55) is 17 codons, so FWR2 ends 45 nt after Trp41. No anchor
 * closes CDR2, so its end moves by as much as Trp41 did.
 *
 * Checked against IgBLAST's own annotation of GenAIRR's IMGT V sets (human,
 * mouse, rat, rabbit, rhesus): on the canonical sets nothing changes, and on
 * rhesus IGH, IGK, IGL, rat IGH and mouse TRA/TRD the FWR1 end moves to
 * Cys23 + 12 for every allele whose Cys23 and Trp41 are intact.
 */

/** FWR1/CDR1/FWR2/CDR2/FWR3 start/end pairs, 0-based, end-exclusive. */
export type VRegionBounds = number[];

export type VAnchorStatus =
  /** The anchors found sit where the cuts put them. */
  | "canonical"
  /** The cuts were rebuilt from Cys23 and Trp41. */
  | "repaired"
  /** Neither Cys23 nor Trp41 lies near its cut: nothing to check against. */
  | "unanchored";

export interface VAnchorResult {
  status: VAnchorStatus;
  bounds: VRegionBounds;
  /** First base of the in-frame Cys23 codon, when found. */
  cys23?: number;
  /** First base of the in-frame Trp41 codon, when found. */
  trp41?: number;
}

/** How far (nt) an anchor may sit from where the approximate cuts put it. */
export const V_ANCHOR_WINDOW = 9;
const FWR2_LENGTH = 51;

function positiveModulo(value: number, modulus: number): number {
  return ((value % modulus) + modulus) % modulus;
}

function isCys(codon: string): boolean {
  return codon === "TGT" || codon === "TGC";
}

function isTrp(codon: string): boolean {
  return codon === "TGG";
}

/** Gln44 (IMGT), three codons after Trp41, is as conserved: W-[VYF]-[RQ]-Q. */
function isGln(codon: string): boolean {
  return codon === "CAG" || codon === "CAA";
}

/**
 * The in-frame codon passing `test` nearest at or after `predicted`, up to
 * `window` nt 3'. Only 3' moves are searched: an extra gap codon makes the
 * gapped grid cut early, never late.
 */
function nextInFrameCodon(
  sequence: string,
  predicted: number,
  phase: number,
  window: number,
  test: (codon: string) => boolean,
): number | undefined {
  for (let index = Math.max(0, predicted); index <= predicted + window && index + 3 <= sequence.length; index += 1) {
    if (positiveModulo(index - phase, 3) === 0 && test(sequence.slice(index, index + 3))) return index;
  }
  return undefined;
}

/** True when every cut from FWR1 end to CDR2 end lies on a codon boundary of the FWR1 frame. */
export function codonConsistentVCuts(bounds: readonly number[]): boolean {
  const phase = positiveModulo(bounds[1], 3);
  return [bounds[3], bounds[5], bounds[7]].every((cut) => positiveModulo(cut, 3) === phase);
}

/**
 * Move the CDR1, FWR2 and CDR2 ends to the nearest codon boundary of the
 * FWR1 frame. A projection through an alignment gap that is not a whole
 * codon (or a frameshifted pseudogene) otherwise cuts mid-codon.
 */
export function snapVCutsToCodons(bounds: readonly number[]): number[] {
  const snapped = [...bounds];
  for (const index of [3, 5, 7]) {
    const offset = positiveModulo(snapped[index] - snapped[1], 3);
    snapped[index] += offset === 1 ? -1 : offset === 2 ? 1 : 0;
    snapped[index + 1] = snapped[index];
  }
  return snapped;
}

/** True when the codon 12 nt before `fwr1End` (IMGT 23) is a Cys. */
export function cys23AtFwr1End(sequence: string, fwr1End: number): boolean {
  return fwr1End >= 12 && isCys(sequence.slice(fwr1End - 12, fwr1End - 9));
}

/**
 * Check approximate V cuts (`approx`, 10 numbers) against Cys23 and Trp41 of
 * `sequence`, and rebuild them from the anchors when either sits off its cut.
 * `frame` is the 0-based coding frame (-1 if unknown, then the FWR1 cut's phase
 * is used). Returns undefined when the anchors disagree with the cuts and
 * cannot replace them (an anchor missing, or the rebuilt regions impossible).
 * The FWR3 end is returned unchanged; callers place it on Cys104.
 */
export function anchorVRegions(sequence: string, frame: number, approx: readonly number[]): VAnchorResult | undefined {
  if (approx.length !== 10 || approx.some((value) => !Number.isInteger(value) || value < 0)) return undefined;
  const phase = frame >= 0 ? frame : positiveModulo(approx[1], 3);
  const cys23 = nextInFrameCodon(sequence, approx[1] - 12, phase, V_ANCHOR_WINDOW, isCys);
  const fwr1End = cys23 === undefined ? approx[1] : cys23 + 12;
  // A gap codon misplaced upstream moves Trp41 at least as far as Cys23.
  const predictedTrp = approx[3] + (fwr1End - approx[1]) + 6;
  // When Cys23 confirms FWR1, a Trp 3' of the CDR1 cut moves it only if it
  // also carries Gln44: a stray TGG past a mutated Trp41 must not.
  const trp41 = nextInFrameCodon(sequence, predictedTrp, phase, V_ANCHOR_WINDOW, isTrp);
  const trp41Checked = trp41 !== undefined
    && (trp41 === predictedTrp || fwr1End !== approx[1] || isGln(sequence.slice(trp41 + 9, trp41 + 12)))
    ? trp41
    : undefined;
  if (cys23 === undefined && trp41Checked === undefined) return { status: "unanchored", bounds: [...approx] };
  const cdr1End = trp41Checked === undefined ? approx[3] : trp41Checked - 6;
  if (fwr1End === approx[1] && cdr1End === approx[3]) return { status: "canonical", bounds: [...approx], cys23, trp41: trp41Checked };
  // The grid is not canonical, and both anchors are needed to replace it.
  if (cys23 === undefined || trp41Checked === undefined) return undefined;
  const cdr1Length = cdr1End - fwr1End;
  if (cdr1Length < 3 || cdr1Length > 39 || cdr1Length % 3) return undefined;
  const fwr2End = cdr1End + FWR2_LENGTH;
  // No anchor closes CDR2: its end moves with Trp41.
  const cdr2End = approx[7] + (cdr1End - approx[3]);
  const fwr3End = approx[9];
  const cdr2Length = cdr2End - fwr2End;
  if (cdr2Length < 3 || cdr2Length > 36 || cdr2Length % 3 || cdr2End >= fwr3End || fwr3End > sequence.length) return undefined;
  return {
    status: "repaired",
    bounds: [approx[0], fwr1End, fwr1End, cdr1End, cdr1End, fwr2End, fwr2End, cdr2End, cdr2End, fwr3End],
    cys23,
    trp41: trp41Checked,
  };
}
