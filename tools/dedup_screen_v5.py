"""Detects exact and near-identical (>=98% 25-mer containment) duplicate donors in screen_v5.

Outputs data/ref_genomes/screen_v5/donor_aliases.json mapping {alias_name: canonical_name}
without modifying donors.fa (so running container scan_key values stay stable).
Pass --apply-to-fasta only when intentionally rebuilding a fresh library from scratch.

Standard library only (runs identically on host python3.14 and inside Docker).
"""
import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DIR = ROOT / "data" / "ref_genomes" / "screen_v5"
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(RC_TABLE)[::-1]


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def canonical_kmers(seq, k=25):
    out = set()
    n = len(seq)
    if n < k:
        return out
    rseq = revcomp(seq)
    for i in range(n - k + 1):
        km = seq[i:i + k]
        if "N" in km:
            continue
        rkm = rseq[n - k - i:n - i]
        out.add(km if km < rkm else rkm)
    return out


def anchor_kmers(seq, k=25, anchor="ACGT"):
    out = set()
    n = len(seq)
    if n < k:
        return out
    for strand in (seq, revcomp(seq)):
        start = 0
        while True:
            idx = strand.find(anchor, start)
            if idx < 0 or idx + k > n:
                break
            km = strand[idx:idx + k]
            if "N" not in km:
                rkm = revcomp(km)
                out.add(km if km < rkm else rkm)
            start = idx + 1
    return out


def same_univec_accession(a, b):
    return a.startswith("gnl|uv|") and b.startswith("gnl|uv|") and a.split(":", 1)[0] == b.split(":", 1)[0]


def find_duplicate_pairs(donors, seqs, threshold=0.98, max_len_ratio=1.25, min_jaccard=0.80):
    kinds = {d["name"]: d.get("kind") or "" for d in donors}
    dup_pairs = {}  # (a, b) -> (reason, containment)

    def pair_allowed(a, b):
        if same_univec_accession(a, b):
            return False
        ka, kb = kinds.get(a, ""), kinds.get(b, "")
        if ka != kb and "negative_control" in (ka, kb):
            return False
        la, lb = len(seqs.get(a, "")), len(seqs.get(b, ""))
        return min(la, lb) > 0 and (max(la, lb) / min(la, lb)) <= max_len_ratio

    # 1. Exact forward/reverse-complement sequence duplicates
    by_md5 = defaultdict(list)
    for d in donors:
        n = d["name"]
        seq = seqs.get(n, "")
        if not seq:
            continue
        canon = min(seq, revcomp(seq))
        h = hashlib.md5(canon.encode("ascii")).hexdigest()
        by_md5[h].append(n)
    for grp in by_md5.values():
        if len(grp) < 2:
            continue
        grp.sort()
        for i in range(len(grp)):
            for j in range(i + 1, len(grp)):
                a, b = grp[i], grp[j]
                if pair_allowed(a, b):
                    dup_pairs[(a, b)] = ("exact", 1.0)

    # 2. Shift-invariant anchor 25-mer candidates across ALL donors
    inv = defaultdict(list)
    ksets = {}
    for d in donors:
        n = d["name"]
        seq = seqs.get(n, "")
        if len(seq) < 100:
            continue
        ks = anchor_kmers(seq, 25, "ACGT")
        if len(ks) < 3:
            ks = anchor_kmers(seq, 25, "ACG")
        if not ks:
            continue
        ksets[n] = ks
        for km in ks:
            inv[km].append(n)

    candidates = set()
    for n, ks in ksets.items():
        if len(ks) < 3:
            continue
        hits = Counter()
        for km in ks:
            lst = inv[km]
            if len(lst) > 50:
                continue
            for o in lst:
                if o != n:
                    hits[o] += 1
        for o, sh in hits.items():
            pair = (n, o) if n < o else (o, n)
            if pair in dup_pairs or not pair_allowed(pair[0], pair[1]):
                continue
            denom = min(len(ks), len(ksets[o]))
            if denom >= 3 and sh / denom >= 0.70:
                candidates.add(pair)

    # 3. Dense step-5 sweep from curated core viruses against all virus + negative_control contigs
    curated = [d for d in donors if d.get("kind") == "virus" and (d.get("info") or {}).get("Virus")]
    cur_inv = defaultdict(list)
    for d in curated:
        n = d["name"]
        seq = seqs.get(n, "")
        if len(seq) < 100:
            continue
        rseq = revcomp(seq)
        ln = len(seq)
        for i in range(0, ln - 24, 5):
            km = seq[i:i + 25]
            if "N" in km:
                continue
            rkm = rseq[ln - 25 - i:ln - i]
            cur_inv[km if km < rkm else rkm].append(n)

    for d in donors:
        if d.get("kind") not in ("virus", "negative_control"):
            continue
        n = d["name"]
        seq = seqs.get(n, "")
        ln = len(seq)
        if ln < 100:
            continue
        rseq = revcomp(seq)
        hits = Counter()
        for i in range(0, ln - 24, 25):
            km = seq[i:i + 25]
            if "N" in km:
                continue
            rkm = rseq[ln - 25 - i:ln - i]
            ckm = km if km < rkm else rkm
            for cn in cur_inv.get(ckm, ()):
                if cn != n:
                    hits[cn] += 1
        for cn, sh in hits.items():
            pair = (n, cn) if n < cn else (cn, n)
            if pair not in dup_pairs and sh >= 3 and pair_allowed(pair[0], pair[1]):
                candidates.add(pair)

    # Verify every candidate with exact canonical 25-mer containment
    full_k_cache = {}

    def get_full_k(name):
        if name not in full_k_cache:
            full_k_cache[name] = canonical_kmers(seqs.get(name, ""), 25)
        return full_k_cache[name]

    for a, b in sorted(candidates):
        if not pair_allowed(a, b):
            continue
        ka = get_full_k(a)
        kb = get_full_k(b)
        denom = min(len(ka), len(kb))
        if denom < 50:
            continue
        sh = len(ka & kb)
        cont = sh / denom
        union_n = len(ka) + len(kb) - sh
        jacc = sh / union_n if union_n > 0 else 0.0
        if cont >= threshold and jacc >= min_jaccard:
            dup_pairs[(a, b)] = ("k25", cont)

    return dup_pairs


def pick_canonical(cluster, by_d):
    max_len = max((by_d[n].get("length") or 0) for n in cluster)

    def rank(name):
        d = by_d[name]
        kind = d.get("kind") or ""
        info = d.get("info") or {}
        lbl = str(d.get("label") or name)
        length = int(d.get("length") or 0)
        if kind == "virus" and info.get("Virus"):
            p0 = 0
        elif kind == "bacterial_mge" and "_" not in name:
            p0 = 1
        elif kind != "negative_control":
            p0 = 2
        else:
            p0 = 3
        p1 = 1 if (max_len - length) > 50 else 0
        p2 = -length if p1 == 0 else 0
        p3 = 1 if lbl.startswith(("Recombinant", "MAG:", "Cloning vector")) else 0
        return (p0, p1, p2, p3, len(lbl), name)

    return min(cluster, key=rank)


def build_aliases(donors, dup_pairs, max_len_ratio=1.25):
    by_d = {d["name"]: d for d in donors}
    parent = {}
    members_map = {}

    def find(x):
        if x not in parent:
            parent[x] = x
            members_map[x] = [x]
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        comb = members_map[ra] + members_map[rb]
        kinds = {by_d[n].get("kind") or "" for n in comb if n in by_d}
        if len(kinds) > 1 and "negative_control" in kinds:
            return
        lens = [int(by_d[n].get("length") or 0) for n in comb if n in by_d]
        if lens and (min(lens) <= 0 or max(lens) / min(lens) > max_len_ratio):
            return
        parent[ra] = rb
        members_map[rb] = comb
        del members_map[ra]

    for a, b in sorted(dup_pairs):
        union(a, b)

    clusters = defaultdict(list)
    for node in list(parent):
        clusters[find(node)].append(node)

    aliases = {}
    summary_clusters = []
    for members in sorted(clusters.values(), key=lambda m: sorted(m)[0]):
        if len(members) < 2:
            continue
        winner = pick_canonical(members, by_d)
        losers = sorted(m for m in members if m != winner)
        for loser in losers:
            aliases[loser] = winner
        summary_clusters.append((winner, losers))
    return dict(sorted(aliases.items())), summary_clusters


def compute_alias_offsets(aliases, seqs, k=40, step=20):
    """Computes forward-strand coordinate offset `pos_canon - pos_alias` for aliased donors."""
    offsets = {}
    for alias, canon in sorted(aliases.items()):
        s_a = seqs.get(alias, "")
        s_c = seqs.get(canon, "")
        if len(s_a) < k or len(s_c) < k:
            continue
        counts = Counter()
        for i in range(0, len(s_a) - k + 1, step):
            chunk = s_a[i:i + k]
            if "N" in chunk:
                continue
            pos = s_c.find(chunk)
            if pos >= 0:
                counts[pos - i] += 1
        if not counts:
            continue
        total = sum(counts.values())
        off, hits = counts.most_common(1)[0]
        if total >= 5 and hits / total >= 0.70 and off != 0:
            offsets[alias] = int(off)
    return dict(sorted(offsets.items()))


def main():
    parser = argparse.ArgumentParser(description="Build donor_aliases.json for screen_v5 duplicate donors.")
    parser.add_argument("--lib-dir", type=Path, default=DEFAULT_DIR)
    parser.add_argument("--threshold", type=float, default=0.98)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--apply-to-fasta", action="store_true", help="Write deduplicated donors.dedup.{fa,json} (does not overwrite live donors.fa).")
    args = parser.parse_args()

    fa_path = args.lib_dir / "donors.fa"
    json_path = args.lib_dir / "donors.json"
    out_path = args.out or (args.lib_dir / "donor_aliases.json")
    offsets_path = out_path.with_name("donor_alias_offsets.json")

    donors = json.loads(json_path.read_text(encoding="utf-8"))
    by_d = {d["name"]: d for d in donors}
    seqs = read_fasta(fa_path)
    print(f"Loaded {len(donors):,} donors ({len(seqs):,} FASTA records) from {args.lib_dir}")

    dup_pairs = find_duplicate_pairs(donors, seqs, threshold=args.threshold)
    aliases, clusters = build_aliases(donors, dup_pairs)
    offsets = compute_alias_offsets(aliases, seqs)
    out_path.write_text(json.dumps(aliases, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    offsets_path.write_text(json.dumps(offsets, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print(f"Clusters: {len(clusters):,} | Redundant aliases: {len(aliases):,} | Offsets: {len(offsets):,} | Unique canonical donors: {len(donors) - len(aliases):,}")
    print(f"Wrote {out_path} and {offsets_path}")
    for winner, losers in clusters:
        wd = by_d[winner]
        if wd.get("kind") == "virus" or any(by_d[l].get("kind") == "virus" for l in losers) or "_" not in winner:
            print(f"  {winner} ({wd.get('label')}, {wd.get('kind')}, {wd.get('length')}bp)  <-  "
                  + ", ".join(f"{l} ({by_d[l].get('label')[:34]}, {by_d[l].get('length')}bp)" for l in losers))

    if args.apply_to_fasta:
        dedup_json = args.lib_dir / "donors.dedup.json"
        dedup_fa = args.lib_dir / "donors.dedup.fa"
        kept = [d for d in donors if d["name"] not in aliases]
        dedup_json.write_text(json.dumps(kept, indent=2) + "\n", encoding="utf-8")
        with open(dedup_fa, "w", encoding="utf-8") as fh:
            for d in kept:
                seq = seqs.get(d["name"], "")
                fh.write(f">{d['name']}\n{seq}\n")
        print(f"Wrote {len(kept):,} deduplicated donors to {dedup_fa} and {dedup_json}")


if __name__ == "__main__":
    main()
