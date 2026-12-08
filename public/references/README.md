# Bundled IMGT/GENE-DB reference pack

`imgt-202632-7-swig-0.8.json.gz` is a modified, compact derivative of the
official [IMGT/GENE-DB reference sequences](https://www.imgt.org/download/GENE-DB/),
release `202632-7`, retrieved on `2026-08-08`.

Copyright © 1995-2026 IMGT®, the international ImMunoGeneTics information
system®. IMGT® and its logo are registered marks of CNRS. IMGT data and
metadata are provided under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the official
[terms of use](https://www.imgt.org/about/termsofuse.php) and
[citation guidance](https://www.imgt.org/about/CitingIMGT.php).

Attribution: IMGT®, the international ImMunoGeneTics information system®,
https://www.imgt.org/, Institute of Human Genetics, Université de Montpellier
and CNRS.

Swig selects and reorganizes IG/TR V/D/J/C records, ungaps and normalizes
nucleotide sequences, derives compact coordinate metadata, selects one source
sequence per allele identifier, and joins selected coding IGH/TR constant
exons. Membrane-only and untranslated constant exons are omitted. IMGT,
Université de Montpellier, and CNRS do not endorse Swig or warrant this modified
pack.

V FWR/CDR coordinates are anchored on the conserved Cys23 and Trp41 (IMGT
numbering), not read from the fixed human gap columns alone: where an IMGT
record is gapped off the human grid (rhesus macaque IGHV/IGKV/IGLV, rat IGHV,
mouse TRAV/TRDV, among others) FWR1 ends 12 nt after Cys23 and CDR1 6 nt before
Trp41. `scripts/build-imgt-reference-pack.mjs` applies this while building;
`scripts/reanchor-reference-pack.mjs` applied it to the `swig-0.7` pack to
produce `swig-0.8` (2,238 V alleles re-cut, 137 taken from an annotated
relative, 47 left without region coordinates). Reference FASTAs written by
`swig-cli prepare-reference` before `swig-0.8` carry the shifted cuts and should
be prepared again.

Requested IMGT/GENE-DB citation:

> Giudicelli V, Chaume D, Lefranc M-P. IMGT/GENE-DB: a comprehensive database
> for human and mouse immunoglobulin and T cell receptor genes. Nucleic Acids
> Research. 2005;33:D593-D597. https://doi.org/10.1093/nar/gki010
