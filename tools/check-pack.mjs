// Checks that the page reads a packed results document (wallaby/pack.py) as the document it was made from.
// node tools/check-pack.mjs results.json [results.packed.json]
// Reads wallaby/site/js/05-pack.js, makes every insertion and every place of the packed document, and compares each field of each with the original.
// Without the second file the document is packed by Python (the standard library only: $PYTHON, else python3.14 on Windows, where python3 is a stub of the store, else python3),
// so that one command is enough.
import { readFileSync, mkdtempSync, rmSync } from "node:fs";
import { execFileSync } from "node:child_process";
import { tmpdir } from "node:os";
import { join, dirname } from "node:path";
import { fileURLToPath } from "node:url";

const root = join(dirname(fileURLToPath(import.meta.url)), "..");
const [originalPath, packedPath] = process.argv.slice(2);
if (!originalPath) { console.error("usage: node tools/check-pack.mjs results.json [packed.json]"); process.exit(2); }
const original = JSON.parse(readFileSync(originalPath, "utf8"));
let packedText;
if (packedPath) packedText = readFileSync(packedPath, "utf8");
else {
  const folder = mkdtempSync(join(tmpdir(), "pack-")), file = join(folder, "packed.json");
  try {
    execFileSync(process.env.PYTHON ?? (process.platform === "win32" ? "python3.14" : "python3"), ["-c", "import json,sys; from wallaby.pack import pack; json.dump(pack(json.load(open(sys.argv[1], encoding='utf-8'))), open(sys.argv[2], 'w'), separators=(',', ':'))", originalPath, file], { cwd: root, maxBuffer: 1 << 30 });
    packedText = readFileSync(file, "utf8");
  } finally {
    rmSync(folder, { recursive: true, force: true }); // the packed copy of a large run is tens of megabytes
  }
}
const inflate = new Function(`${readFileSync(join(root, "wallaby/site/js/05-pack.js"), "utf8")}\nreturn inflate;`)();
const started = performance.now(), document = inflate(JSON.parse(packedText)), took = Math.round(performance.now() - started);

// exons of a gene are kept as the stretches they cover
const merge = exons => { const out = []; for (const [a, b] of [...exons].sort((x, y) => x[0] - y[0] || x[1] - y[1])) { if (out.length && a <= out.at(-1)[1]) out.at(-1)[1] = Math.max(out.at(-1)[1], b); else out.push([a, b]); } return out; };
const same = (a, b) => {
  if (a === b) return true;
  if (typeof a === "number" && typeof b === "number") return a === b;
  if (a == null || b == null || typeof a !== "object" || typeof b !== "object") return false;
  if (Array.isArray(a) !== Array.isArray(b)) return false;
  if (Array.isArray(a)) return a.length === b.length && a.every((each, at) => same(each, b[at]));
  const keys = Object.keys(a);
  return keys.length === Object.keys(b).length && keys.every(key => same(a[key], b[key]));
};
const wrong = [];
const note = (what, id, key, want, got) => { if (wrong.length < 20) wrong.push(`${what} ${id} ${key}: want ${JSON.stringify(want)?.slice(0, 120)} got ${JSON.stringify(got)?.slice(0, 120)}`); wrong.total = (wrong.total ?? 0) + 1; };
for (const [name, rows, built] of [["transfer", original.transfers ?? [], document.transfers], ["locus", original.loci ?? [], document.loci]]) {
  if (rows.length !== built.length) note(name, "-", "count", rows.length, built.length);
  rows.forEach((row, at) => {
    const found = built[at];
    for (const [key, want] of Object.entries(row)) {
      const wanted = key === "gene_models" ? want.map(model => ({ ...model, exons: model.exons == null ? model.exons : merge(model.exons) })) : want;
      if (!same(wanted, found[key])) note(name, row.id ?? row.key, key, wanted, found[key]);
    }
    for (const key of ["shared_end", "breakpoint_genes", "joins", "breakpoint", "by_sample", "flags", "why", "chance", "detail", "breakpoints"]) if (!(key in row) && found[key] != null) note(name, row.id ?? row.key, key, undefined, found[key]);
  });
}
for (const key of ["hotspots", "donor_junctions"]) if (original[key] && !same(original[key], document[key])) note("table", key, "rows", original[key].length, document[key]?.length);
original.samples.forEach((sample, at) => { for (const [key, want] of Object.entries(sample)) if (key !== "insertions" && !same(want, document.samples[at][key])) note("sample", sample.name, key, want, document.samples[at][key]); });
console.log(JSON.stringify({ transfers: document.transfers.length, loci: document.loci.length, inflate_ms: took, mismatches: wrong.total ?? 0, first: wrong }, null, 1));
process.exit(wrong.total ? 1 : 0);
