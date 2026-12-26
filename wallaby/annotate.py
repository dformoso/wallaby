"""Gene names for loci, from a GTF or GFF3 file, in place of the old R/Bioconductor database.

A gene is a name with a stretch of a chromosome. A position is in an exon, in an intron (inside a gene but
in no exon) or between genes, where the nearest gene and its distance are given instead.
"""
import re
from collections import defaultdict
from urllib.parse import unquote

import numpy as np

NAME = re.compile(r'(?:gene_name|gene|Name)[ =]"?([^";]+)')
IDENTIFIER = re.compile(r'gene_id[ =]"?([^";]+)')
OWN_ID = re.compile(r'(?:^|;)ID=([^;]+)')
PARENT = re.compile(r'(?:^|;)Parent=([^;]+)')
COLUMNS = ["chrom", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]


class Genes:
    """Genes and exons of one annotation, held as arrays per chromosome for fast overlap tests."""

    def __init__(self, bodies, exons):
        self.bodies = {chrom: self._arrays(rows) for chrom, rows in bodies.items()}
        self.exons = {chrom: self._arrays(rows) for chrom, rows in exons.items()}
        self.exons_by_gene = {}
        for chrom, rows in exons.items():
            by_name = defaultdict(set)
            for row in rows:
                by_name[row[2]].add((int(row[0]), int(row[1])))
            self.exons_by_gene[chrom] = {name: [list(p) for p in sorted(pairs)] for name, pairs in by_name.items()}
        self._body_max = {chrom: int((arr[1] - arr[0]).max()) if len(arr[0]) else 0 for chrom, arr in self.bodies.items()}
        self._exon_max = {chrom: int((arr[1] - arr[0]).max()) if len(arr[0]) else 0 for chrom, arr in self.exons.items()}

    @staticmethod
    def _arrays(rows):
        rows.sort(key=lambda row: row[:3])
        return (np.array([row[0] for row in rows]), np.array([row[1] for row in rows]), [row[2] for row in rows],
                [row[3] if len(row) > 3 else "." for row in rows])

    @staticmethod
    def spellings(chrom):
        """Ways that chromosomes are named by different sources: 1, chr1, and M, MT, chrM."""
        short = chrom.removeprefix("chr")
        yield from (chrom, short, f"chr{short}")
        if short in ("M", "MT"):
            yield from ("M", "MT", "chrM", "chrMT")

    def table(self, tables, chrom):
        """The arrays of a chromosome under whichever spelling the annotation uses, or None."""
        return next((tables[each] for each in self.spellings(chrom) if each in tables), None)

    def has(self, chrom):
        """Whether the annotation knows this chromosome, however it spells it."""
        return self.table(self.bodies, chrom) is not None

    def overlapping(self, kind, chrom, start, end):
        """Names of the genes or exons that share a base with start..end."""
        table = self.bodies if kind == "gene" else self.exons
        max_map = self._body_max if kind == "gene" else self._exon_max
        key = next((each for each in self.spellings(chrom) if each in table), None)
        if key is None:
            return []
        starts, ends, names, _ = table[key]
        if not len(starts):
            return []
        lo = int(np.searchsorted(starts, start - max_map[key], side="left"))
        hi = int(np.searchsorted(starts, end, side="right"))
        if lo >= hi:
            return []
        return [names[lo + int(each)] for each in np.flatnonzero(ends[lo:hi] >= start)]

    def nearest(self, chrom, position):
        """(gene, distance) of the closest gene body, or None when the chromosome has no genes."""
        arrays = self.table(self.bodies, chrom)
        if arrays is None:
            return None
        starts, ends, names, _ = arrays
        distance = np.maximum(starts - position, 0) + np.maximum(position - ends, 0)
        closest = int(distance.argmin())
        return names[closest], int(distance[closest])

    def models(self, chrom, start, end, flank=100_000, limit=3):
        """Gene models for drawing a stretch: the genes that overlap it, or when it lies between genes the nearest one on each
        side within `flank` bases, each as {name, start, end, strand, exons: [[start, end], ...]}."""
        bodies = self.table(self.bodies, chrom)
        if bodies is None:
            return []
        starts, ends, names, strands = bodies
        found = list(np.flatnonzero((starts <= end) & (ends >= start)))
        if not found:
            before, after = np.flatnonzero(ends < start), np.flatnonzero(starts > end)
            nearest = ([int(before[ends[before].argmax()])] if len(before) else []) + ([int(after[starts[after].argmin()])] if len(after) else [])
            found = [each for each in nearest if min(abs(start - ends[each]), abs(starts[each] - end)) <= flank]
        exons_map = self.table(self.exons_by_gene, chrom)
        models = []
        for each in found[:limit]:
            gene_name = names[each]
            pieces = [list(p) for p in exons_map.get(gene_name, ())] if exons_map is not None else []
            models.append({"name": gene_name, "start": int(starts[each]), "end": int(ends[each]), "strand": strands[each],
                           "exons": pieces})
        return models

    def context(self, chrom, start, end):
        """Where a stretch lies: its genes, "exon", "intron" or "intergenic", and the nearest gene when between genes."""
        genes = list(dict.fromkeys(self.overlapping("gene", chrom, start, end)))
        if genes:
            in_exon = any(name in genes for name in self.overlapping("exon", chrom, start, end))
            return {"genes": genes, "where": "exon" if in_exon else "intron"}
        near = self.nearest(chrom, (start + end) // 2)
        found = {"genes": [], "where": "intergenic"}
        if near:
            found["nearest"], found["distance"] = near
        return found


def load_genes(path):
    """Genes from a GTF or GFF3 file, which may be gzipped."""
    import polars
    frame = polars.read_csv(path, separator="\t", has_header=False, comment_prefix="#", new_columns=COLUMNS,
                            quote_char=None, infer_schema=False).filter(polars.col("feature").is_in(["gene", "exon"]))
    frame = frame.with_columns(polars.col("start").cast(polars.Int64), polars.col("end").cast(polars.Int64))
    bodies, exons, from_exons = defaultdict(list), defaultdict(list), defaultdict(dict)
    for chrom, feature, start, end, strand, attributes in frame.select(
            "chrom", "feature", "start", "end", "strand", "attributes").iter_rows():
        found = NAME.search(attributes) or IDENTIFIER.search(attributes)
        if not found:
            continue
        name = found[1]
        if feature == "gene":
            bodies[chrom].append((start, end, name, strand))
        else:
            exons[chrom].append((start, end, name))
            low, high = from_exons[chrom].get(name, (start, end))
            from_exons[chrom][name] = (min(low, start), max(high, end))
    for chrom, found in from_exons.items():  # synthesize bodies for genes lacking explicit gene lines (incl. mixed GTF/GFF3)
        have = {name for _, _, name, _ in bodies[chrom]}
        for name, (low, high) in found.items():
            if name not in have:
                bodies[chrom].append((low, high, name, "."))
    return Genes(bodies, exons)


def read_gene_track(path):
    """The genes of a small annotation, for drawing the donor: [{name, start, end, strand, kind, parts?}].

    `kind` is "gene" or "LTR". A gene whose coding sequence is split has its pieces in `parts`, as [[start, end], ...].
    """
    import polars
    if not path or not path.exists() or not path.stat().st_size:
        return []
    frame = polars.read_csv(path, separator="\t", has_header=False, comment_prefix="#", new_columns=COLUMNS,
                            quote_char=None, infer_schema=False).filter(
        polars.col("feature").is_in(["gene", "CDS", "long_terminal_repeat"]))
    track, pieces = [], defaultdict(list)
    for sequence, feature, start, end, strand, attributes in frame.select(
            "chrom", "feature", "start", "end", "strand", "attributes").iter_rows():
        parent, identifier = PARENT.search(attributes), OWN_ID.search(attributes)
        if feature == "CDS":
            if parent:
                pieces[unquote(parent[1])].append([int(start), int(end)])
            continue
        found = NAME.search(attributes) or IDENTIFIER.search(attributes)
        if found:
            track.append({"name": unquote(found[1]), "contig": sequence, "start": int(start), "end": int(end), "strand": strand,
                          "kind": "LTR" if feature == "long_terminal_repeat" else "gene",
                          "_id": unquote(identifier[1]) if identifier else None})
    for gene in track:
        parts = sorted(pieces.get(gene.pop("_id"), []))
        if len(parts) > 1:
            gene["parts"] = parts
    return sorted(track, key=lambda gene: (gene["contig"], gene["start"]))


def annotate(loci, genes):
    """Adds "genes" (a comma separated string), "where" and, between genes, "nearest" and "distance" to each locus.

    Returns the chromosomes of loci that the annotation does not have at all, so that a mismatch between how the
    genome and the gene file name chromosomes is reported, not mistaken for loci between genes.
    """
    unknown = {locus["chr"] for locus in loci if not genes.has(locus["chr"])}
    for locus in loci:
        found = genes.context(locus["chr"], locus["start"], locus["stop"])
        locus["genes"] = ", ".join(found["genes"])
        locus["where"] = found["where"]
        if "nearest" in found:
            locus["nearest"], locus["distance"] = found["nearest"], found["distance"]
        for point in locus.get("breakpoints", []):
            there = genes.context(locus["chr"], point["recipient"], point["recipient"])
            point["genes"] = ", ".join(there["genes"])
            point["where"] = there["where"]
    return unknown
