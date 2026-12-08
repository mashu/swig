#!/usr/bin/env node
// Re-cut the V FWR/CDR metadata of a Swig reference pack on Cys23/Trp41.
//
// Packs up to imgt-202632-7-swig-0.7 cut every IMGT V-REGION on the fixed
// human gap columns. Where IMGT gaps a record off that grid (rhesus IGHV,
// IGKV, IGLV; rat IGHV; mouse TRAV/TRDV, ...) FWR1 ended one codon early.
// A pack's stored bounds are exactly those grid cuts, so re-anchoring them
// here gives what build-imgt-reference-pack.mjs now writes from the IMGT
// FASTA. A V allele whose grid disagrees with its anchors and cannot be
// re-cut (Trp41 mutated, say) takes its cuts from an annotated allele of the
// same species and locus by the same validated transfer as prepare-reference,
// or loses its region metadata.
//
//   node scripts/reanchor-reference-pack.mjs IN.json.gz OUT.json.gz

import fs from "node:fs";
import zlib from "node:zlib";
import { pathToFileURL } from "node:url";

import { anchorVRegions } from "../src/v-region-anchors.ts";
import { preprocessGermlineFasta } from "../src/germline-preprocess.ts";

const SOURCE_IMGT_GAPPED = 1;
const ANCHORLESS_MODIFICATION = "derived compact V/J coordinate metadata;";
export const ANCHORED_MODIFICATION = "derived compact V/J coordinate metadata (V FWR/CDR cuts anchored on Cys23/Trp41);";

function hasRegions(metadata) {
  return Boolean(metadata && metadata.slice(2, 12).every((value) => value >= 0));
}

function transferInto(alleles, templates, locus) {
  const transferred = new Map();
  if (!alleles.length || !templates.length) return transferred;
  const fasta = alleles.map(([name, sequence]) => `>${name}\n${sequence}\n`).join("");
  const report = preprocessGermlineFasta(fasta, "V", templates, [locus]);
  for (const record of report.fasta.split(">").slice(1)) {
    const match = /^(\S+) SWIGMETA=([\d,\-]+)/.exec(record);
    const metadata = match?.[2].split(",").map(Number);
    if (match && hasRegions(metadata)) transferred.set(match[1], metadata);
  }
  return transferred;
}

/** Re-anchor every V allele of `pack` in place; returns per species/locus counts. */
export function reanchorPackV(pack) {
  const rows = [];
  for (const species of pack.species) {
    for (const [locus, reference] of Object.entries(species.loci)) {
      const alleles = reference.V ?? [];
      const row = { species: species.name, locus, alleles, repaired: 0, transferred: 0, dropped: 0, unresolved: [], unanchored: new Set() };
      for (const allele of alleles) {
        const [, sequence, metadata] = allele;
        if (!hasRegions(metadata) || metadata[12] !== SOURCE_IMGT_GAPPED) continue;
        const anchored = anchorVRegions(sequence, metadata[0], metadata.slice(2, 12));
        if (anchored?.status === "repaired") {
          allele[2] = [metadata[0], metadata[1], ...anchored.bounds, metadata[12]];
          row.repaired += 1;
        } else if (!anchored || anchored.status === "unanchored") {
          // Without Cys23 or Trp41 the grid cannot be checked: a relative's
          // cuts are preferred, the grid kept only if none transfers.
          row.unresolved.push(allele);
          if (anchored) row.unanchored.add(allele);
        }
      }
      rows.push(row);
    }
  }
  // Cuts the anchors could not fix come from an annotated relative: the same
  // species and locus first, then that locus in any species.
  const pending = new Set(rows.flatMap((row) => row.unresolved));
  const changed = (allele, metadata) => JSON.stringify(allele[2].slice(2, 12)) !== JSON.stringify(metadata.slice(2, 12));
  const annotated = (alleles) => alleles.filter((allele) => !pending.has(allele) && hasRegions(allele[2]));
  const resolve = (row, allele, metadata) => {
    if (changed(allele, metadata)) {
      allele[2] = metadata;
      row.transferred += 1;
    }
    pending.delete(allele);
  };
  for (const row of rows) {
    const found = transferInto(row.unresolved, annotated(row.alleles), row.locus);
    for (const allele of row.unresolved) if (found.has(allele[0])) resolve(row, allele, found.get(allele[0]));
  }
  for (const row of rows) {
    const left = row.unresolved.filter((allele) => pending.has(allele));
    const templates = annotated(rows.filter((other) => other.locus === row.locus && other !== row).flatMap((other) => other.alleles));
    const found = transferInto(left, templates, row.locus);
    for (const allele of left) {
      if (found.has(allele[0])) resolve(row, allele, found.get(allele[0]));
      else if (!row.unanchored.has(allele)) {
        allele[2] = [allele[2][0], allele[2][1], ...Array(10).fill(-1), 0];
        row.dropped += 1;
      }
    }
  }
  return rows
    .filter((row) => row.repaired || row.transferred || row.dropped)
    .map(({ species, locus, alleles, repaired, transferred, dropped }) => ({ species, locus, alleles: alleles.length, repaired, transferred, dropped }));
}

if (import.meta.url === pathToFileURL(process.argv[1]).href) {
  const [, , inputPath, outputPath] = process.argv;
  if (!inputPath || !outputPath) {
    console.error("Usage: node scripts/reanchor-reference-pack.mjs <IN.json.gz> <OUT.json.gz>");
    process.exit(2);
  }
  const pack = JSON.parse(zlib.gunzipSync(fs.readFileSync(inputPath)).toString("utf8"));
  const summary = reanchorPackV(pack);
  pack.license.modifications = pack.license.modifications.replace(ANCHORLESS_MODIFICATION, ANCHORED_MODIFICATION);
  const json = `${JSON.stringify(pack)}\n`;
  fs.writeFileSync(outputPath, zlib.gzipSync(Buffer.from(json), { level: 9, mtime: 0 }));
  for (const row of summary) {
    console.log(`${row.species}\t${row.locus}\tV=${row.alleles}\trepaired=${row.repaired}\ttransferred=${row.transferred}\tdropped=${row.dropped}`);
  }
  const total = (key) => summary.reduce((sum, row) => sum + row[key], 0);
  console.log(`Re-anchored ${total("repaired")} V alleles, transferred ${total("transferred")}, dropped region metadata of ${total("dropped")}; wrote ${outputPath}`);
}
