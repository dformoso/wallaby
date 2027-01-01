"""Puts a run's findings into the one document that the results page and other programs read.

The document is results.json. It lists the transfers first, then the loci behind them sample by sample,
the quality of each sample's reads, and how the run used the machine.
"""
import csv
import json
import os
import re
import gzip
import time
from pathlib import Path
from dataclasses import asdict, dataclass, field, fields
from datetime import datetime

from .annotate import annotate
from .loci import Calling, best_join, best_lr_meth, dedup_sample_counts, merge_samples, pool_breakpoints
import math
from collections import Counter

from .ageing import canonical_kind, compute_ageing
from .pack import pack
from .rank import LABELS, TIER_SCHEMA, chromosome_order, clipped_counts, clipped_mol_counts, donor_junctions, gene_table, hotspots, legend, locus_max_dmatch, rank_transfers, resolved
from .significance import chain_reach, log10_chains

VERSION = 3
MAIN_CHROMOSOME = re.compile(r"(chr)?(\d{1,2}|X|Y|M|MT)")
RNA_NOTE = ("These reads come from RNA, so a join marks where a transcript passes from one genome into the other. "
            "The DNA insertion itself can lie some distance away, in an intron or beside the gene.")
SHOWN_LOCI = 300  # loci that keep their read pairs, so that the page stays small; Tier 1–2 insertions, and those that the checks lowered from there (`held`), keep theirs beyond it

SAMPLE_GROUPS = (
    ("control_cell_line", "Control (cell line)"),
    ("control_primary", "Control (primary)"),
    ("primary_blood", "Blood / saliva"),
    ("primary_solid", "Solid tissue"),
    ("primary_tumor", "Primary tumor"),
)
_SAMPLE_GROUP_KEYS = {key for key, _ in SAMPLE_GROUPS}
_SG_CELL_RE = re.compile(r"\b(?:hela|hek293|293t|293-f|293-h|bc-3|bcbl-1|pel|cell line)\b", re.I)
_SG_CTL_PRIM_RE = re.compile(r"\b(?:doid:526|hiv-?1|positive control|transduced with lv-)\b", re.I)
_SG_NORM_RE = re.compile(r"\b(?:normal|non-cancerous|non-tumor|adjacent|matched normal|healthy|unaffected|germline)\b", re.I)
_SG_TUMOR_RE = re.compile(
    r"\b(?:tumou?r\w*|cancer\w*|\w*carcinoma|\w*leuka?emia|\w*lymphoma|\w*glioma|glioblastoma|\w*sarcoma|\w*melanoma|"
    r"\w*myeloma|neoplasm|malignant|metasta\w*|aml|cll|mds|nsclc|\w*blastoma|\w*epithelioma|liposarocma|ulms|meningioma)\b",
    re.I,
)
_SG_HEME_RE = re.compile(
    r"\b(?:\w*leuka?emia|\w*lymphoma|\w*myeloma|aml|cll|mds|myeloid|lymphocytic|lymphoblastic|plasmacytoma)\b",
    re.I,
)
_SG_BLOOD_RE = re.compile(r"\b(?:blood|pbmc|leukocyte|buffy|plasma|saliva|buccal|marrow|lymphocyte|mononuclear|cord)\b", re.I)


def classify_sample_group(info):
    """Assigns one MECE sample group key from sample-level metadata (never study_title), or "" when metadata is absent."""
    if not info:
        return ""
    existing = info.get("sample_group")
    if existing in _SAMPLE_GROUP_KEYS:
        return existing
    if not any(info.get(k) not in (None, "") for k in ("cell_line", "tissue", "disease", "donor_age", "donor_age_years", "sample_title", "description")):
        return ""
    age = info.get("donor_age_years")
    has_age = isinstance(age, (int, float)) and not isinstance(age, bool)
    cl = str(info.get("cell_line") or "").strip()
    tis = str(info.get("tissue") or "").strip().lower()
    dis = str(info.get("disease") or "").strip().lower()
    stitle = str(info.get("sample_title") or "").strip().lower()
    desc = str(info.get("description") or "").strip().lower()
    if not has_age:
        if cl or _SG_CELL_RE.search(f"{tis} {stitle} {desc}"):
            return "control_cell_line"
        if _SG_CTL_PRIM_RE.search(f"{dis} {stitle} {desc}"):
            return "control_primary"
    if cl:
        return "control_cell_line"
    if _SG_BLOOD_RE.search(tis):
        if not _SG_NORM_RE.search(f"{tis} {stitle}") and _SG_HEME_RE.search(f"{tis} {dis} {stitle}"):
            return "primary_tumor"
        return "primary_blood"
    if not _SG_NORM_RE.search(f"{tis} {stitle}") and _SG_TUMOR_RE.search(f"{tis} {dis} {stitle}"):
        return "primary_tumor"
    return "primary_solid"


def timeline(jobs, now=None):
    """The scheduled jobs, with the ones still going given an end of now."""
    end_now = max([now or 0, *(job["end"] or job["start"] for job in jobs)])
    return [{**job, "end": round(job["end"] if job["end"] is not None else end_now, 2), "start": round(job["start"], 2),
             **({"live": True} if job["end"] is None else {"pct": 100})}
            for job in jobs]


def _clonal_sample_names(samples):
    """Returns sample names tagged as clonal from a `{name: meta}` dict or list of sample dicts."""
    if not samples:
        return set()
    if isinstance(samples, dict):
        items = samples.items()
    else:
        items = ((s.get("name"), s) for s in samples if isinstance(s, dict))
    return {
        name for name, meta in items
        if name and isinstance(meta, dict) and "clonal" in str(meta.get("modality") or "").lower()
    }


def keep_reads(loci, transfers, most=SHOWN_LOCI, samples=None):
    """Lets `most` loci keep the read pairs behind them (`detail`), for the page to draw, and empties the rest.

    The page of an insertion shows its reads first, so the loci of the insertions come before all others, in the order of their rank, and Tier 1–2,
    V4 Pass (`P1–P3`), Clonal Ambiguous, and `held` insertions keep theirs however many they are: the reader looks at their reads to inspect
    evidence directly. By score alone a run of many samples would spend them all on the pile-ups of its noisiest samples. Loci that make no
    insertion follow in the order given (strongest first). Persists per-locus `clipped_stats` and per-transfer `detail_dedup` before clearing
    `detail` so subsequent `rerank()` passes remain idempotent.
    """
    by_key = {each["key"]: each for each in loci}
    ordered = dict.fromkeys(key for each in sorted(transfers, key=lambda found: found["rank"]) for key in each["loci"] if key in by_key)
    clonal = _clonal_sample_names(samples)
    always = {
        key for each in transfers
        if (
            each.get("ev_grade") in ("P1", "P2")
            or each["tier"] <= 2
            or each.get("held")
            or (each.get("disposition") == "pass" and each.get("ev_grade") in ("P1", "P2", "P3"))
            or (each.get("disposition") == "ambiguous" and clonal and any(sn in clonal for sn in (each.get("samples") or ())))
        )
        for key in each["loci"]
    }
    ordered.update(dict.fromkeys(by_key))
    room = most - sum(bool(by_key[key]["detail"]) for key in always if key in by_key)
    to_clear = []
    for key in ordered:
        if key in always or not by_key[key]["detail"]:
            continue
        if room > 0:
            room -= 1
        else:
            to_clear.append(key)
    if not to_clear:
        return
    clear_set = set(to_clear)
    for tr in transfers:
        tr_keys = tr.get("loci") or ()
        if not any(k in clear_set for k in tr_keys):
            continue
        by_s = {}
        for k in tr_keys:
            loc = by_key.get(k)
            if loc and loc.get("sample"):
                by_s.setdefault(loc["sample"], []).append(loc)
        for sname, sl in by_s.items():
            if len(sl) < 2 or not any(loc["key"] in clear_set for loc in sl):
                continue
            with_det = [loc for loc in sl if loc.get("detail")]
            if len(with_det) < 2:
                continue
            counts = dedup_sample_counts(sl)
            dup = counts.get("dup") or (0, 0, 0, 0, 0)
            if any(dup):
                tr.setdefault("detail_dedup", {})[sname] = {
                    "loci": sorted(loc["key"] for loc in with_det),
                    "dup": list(dup),
                }
    for key in to_clear:
        loc = by_key[key]
        c_val, t_val = clipped_counts([loc])
        if t_val > 0:
            loc["clipped_stats"] = [c_val, t_val]
        km, nm, has_m = clipped_mol_counts([loc])
        if has_m and nm > 0:
            loc["clipped_stats_all"] = [km, nm]
        dm, has_dm = locus_max_dmatch([loc])
        if has_dm and dm > 0:
            loc["max_dmatch"] = dm
        rows_det = loc.get("detail") or ()
        if rows_det and "donor_spans" not in loc:
            by_dc = {}
            single_dc = next(iter(loc.get("viruses") or ()), None) if len(loc.get("viruses") or ()) <= 1 else None
            for row in rows_det:
                try:
                    far = row[3]
                except (IndexError, TypeError):
                    continue
                for st in far or ():
                    if isinstance(st, (list, tuple)) and len(st) in (5, 6):
                        dc = st[5] if len(st) == 6 else single_dc
                        if dc and isinstance(st[0], (int, float)) and isinstance(st[1], (int, float)):
                            by_dc.setdefault(dc, []).extend((int(st[0]), int(st[1])))
            if by_dc:
                loc["donor_spans"] = {dc: [min(cs), max(cs)] for dc, cs in by_dc.items()}
        loc["detail"] = []


def _build_screen(contigs, sample_depths, transfers, base_screen=None):
    if len(contigs) < 2:
        return None
    relevant = [each for each in transfers if (each.get("disposition") == "pass" and each.get("ev_grade") in ("P1", "P2")) or (not each.get("disposition") and each["tier"] <= 2)]
    insertions = Counter((each.get("virus"), name) for each in relevant for name in each["samples"])
    # Retain weak-only cells referenced by any transfer so sample-local donor_weak_only never loses data on rerank
    referenced = {(each.get("virus"), name) for each in transfers if each.get("virus") for name in (each.get("samples") or ())}
    cells, totals, seen_pairs = [], {}, set()
    if base_screen is not None:
        for cell in base_screen.get("cells") or []:
            key = (cell["donor"], cell["sample"])
            seen_pairs.add(key)
            found_here = insertions.get(key, 0)
            reads_here = cell.get("reads", 0)
            weak_here = cell.get("weak", 0)
            if reads_here or found_here or (weak_here and key in referenced):
                cells.append({**cell, "insertions": found_here})
                total = totals.setdefault(cell["donor"], {"donor": cell["donor"], "samples": 0, "reads": 0, "insertions": 0})
                total["samples"] += 1 if reads_here else 0
                total["reads"] += reads_here
                total["insertions"] += found_here
    else:
        for sample_name, depth, sequenced in sample_depths:
            seq = max(1, sequenced or 0)
            for contig in (depth or {}).get("contigs", []):
                cname = contig["name"]
                key = (cname, sample_name)
                seen_pairs.add(key)
                found_here = insertions.get(key, 0)
                strong = contig.get("strong", contig["reads"])
                weak = contig["reads"] - strong
                if strong or found_here or (weak and key in referenced):
                    cells.append({"donor": cname, "sample": sample_name, "reads": strong, "weak": weak,
                                  "per_million": round(strong / seq * 1e6, 2), "insertions": found_here})
                    total = totals.setdefault(cname, {"donor": cname, "samples": 0, "reads": 0, "insertions": 0})
                    total["samples"] += 1 if strong else 0
                    total["reads"] += strong
                    total["insertions"] += found_here
    allowed_samples = None if base_screen is not None else {sample_name for sample_name, _, _ in sample_depths}
    for (cname, sname), found_here in insertions.items():
        if allowed_samples is not None and sname not in allowed_samples:
            continue
        if (cname, sname) not in seen_pairs and found_here:
            cells.append({"donor": cname, "sample": sname, "reads": 0, "weak": 0,
                          "per_million": 0.0, "insertions": found_here})
            total = totals.setdefault(cname, {"donor": cname, "samples": 0, "reads": 0, "insertions": 0})
            total["insertions"] += found_here
    by_donor = sorted(totals.values(), key=lambda each: (-each["insertions"], -each["samples"], -each["reads"], each["donor"]))
    if base_screen is not None:
        return {**base_screen, "cells": cells, "by_donor": by_donor}
    return {"donors": [dict(each) for each in contigs], "cells": cells, "by_donor": by_donor}


def _union_genes(members):
    g_union = []
    for m in members:
        for g_name in str(m.get("genes") or "").split(","):
            g_name = g_name.strip()
            if g_name and g_name not in g_union:
                g_union.append(g_name)
    return ", ".join(g_union)


def screen_table(found, samples, transfers):
    """Every donor sequence against every sample, for a run that looks for many at once: how many reads of each sample matched each
    donor with a score of 30 or more, per million pairs (`weak` counts those that score 20 to 29, which a human genome has by the hundred thousand
    and which only say something at a junction), and how many insertions of it were found. None when the donor is a single sequence.

    Only cells with reads or an insertion are listed, so that a screen of thousands of sequences stays small. `by_donor` ranks the
    donors: most insertions first, then most samples with reads.
    """
    sample_depths = []
    for sample in samples:
        done = found.results.get(sample["name"])
        sample_depths.append((sample["name"], (done or {}).get("donor_depth"), (done or {}).get("quality", {}).get("sequenced", 0)))
    return _build_screen(found.contigs, sample_depths, transfers)


def cohort_summary(transfers, samples, tables):
    """Figures for the whole run, for the first page: what the relevant (tier 1 and 2) insertions add up to."""
    relevant = [each for each in transfers if each["tier"] <= 2]
    ids = {each["id"] for each in relevant}
    return {
        "samples": len(samples), "samples_done": sum(each.get("stage") == "done" for each in samples),
        "samples_with_insertions": len({name for each in relevant for name in each["samples"]}),
        "by_tier": {str(tier): sum(each["tier"] == tier for each in transfers) for tier in LABELS},
        "where": dict(Counter(each.get("where") or "unknown" for each in relevant)),
        "orientation": dict(Counter(each.get("orientation") or "unknown" for each in relevant)),
        "by_virus": {name: {"insertions": count, "samples": len({sample for each in relevant if each.get("virus") == name for sample in each["samples"]})}
                     for name, count in Counter(each.get("virus") or "" for each in relevant).most_common()},
        "recurrent_sites": sum(each["n_samples"] > 1 for each in relevant),
        "recurrent_genes": sum(1 for each in tables["genes"] if each["n_samples"] > 1 and ids & set(each["transfers"])),
        "in_gene": sum(bool(each["genes"]) for each in relevant),
    }


def describe(transfers, donor, recipient, samples, loci=(), annotated=True, labels=None):
    """The headline of the page and the sentence under it. The headline counts Tier 1–2 (Complete + Strong) insertions;
    lower-tier and blocked calls are summarized in the sentence so a long tail never inflates the headline figure."""
    if not transfers:
        if loci:
            return (f"No gene transfers from {donor} found",
                    f"{len(loci):,} places have reads from both genomes, but only where a read could belong to several "
                    f"places, so none counts as a transfer.")
        return f"No gene transfers from {donor} found", "No place in the genome has enough reads from both genomes."
    sure = [each for each in transfers if each["tier"] <= 2]
    lower = [each for each in transfers if each["tier"] in (3, 4)]
    blocked = [each for each in transfers if each["tier"] == 5]
    top = transfers[0]
    if sure:
        positive = {name for each in sure for name in each["samples"]}
        where = samples[0]["name"] if len(samples) == 1 else f"{len(positive)} of {len(samples)} samples"
        counts = Counter(each.get("virus") or "" for each in sure)
        named = (labels or {})
        if len(counts) > 1:  # several viruses: say how many of each
            each_of = ", ".join(f"{named.get(name, name) or 'unknown'} {count}" for name, count in counts.most_common())
            headline = f"{len(sure):,} putative gene transfers ({each_of}) into {recipient}, in {where}"
        else:
            only = named.get(next(iter(counts), ""), donor) if len(named) > 1 else donor
            headline = f"{len(sure):,} putative {only} gene transfer{'s' * (len(sure) > 1)} into {recipient}, in {where}"
        parts = []
        if lower:
            parts.append(f"{len(lower):,} moderate or low")
        if blocked:
            parts.append(f"{len(blocked):,} blocked")
        sentence = (f"{' and '.join(parts)} more. " if parts else "")
    else:
        headline = f"No Tier 1–2 {donor} gene transfers found"
        parts = []
        if lower:
            parts.append(f"{len(lower):,} moderate or low")
        if blocked:
            parts.append(f"{len(blocked):,} blocked")
        detail = f" ({', '.join(parts)})" if parts else ""
        sentence = f"{len(transfers):,} place{'s' * (len(transfers) > 1)} {'has' if len(transfers) == 1 else 'have'} lower-tier or blocked evidence{detail}. "
    if top.get("genes"):
        place = f"in {top['genes']} on {top['chr']}"
    else:
        place = f"outside any gene, on {top['chr']}" if annotated else f"on {top['chr']}"
    sentence += f"The top-ranked ({top['tier_label'].lower()}) is {place}. "
    sentence += ". ".join(f"{each[0].upper()}{each[1:]}" for each in top["why"][:3])
    sentence += "." if top["why"] else ""
    return headline, sentence


@dataclass
class Findings:
    """Everything the results document is made from."""
    dataset: str
    samples: list  # names, in order
    results: dict  # per finished sample: loci, quality, totals, donor_pairs
    donor_name: str
    donor_length: int
    donor_genes: list
    recipient_name: str
    chromosomes: list
    calling: Calling = field(default_factory=Calling)
    status: dict = field(default_factory=dict)
    failures: dict = field(default_factory=dict)
    genes: object = None  # the recipient's genes, to name loci with
    settings: dict = field(default_factory=dict)  # threads, memory_gb and aligner
    jobs: list = field(default_factory=list)  # scheduled jobs, for the timeline
    series: list = field(default_factory=list)  # machine readings over time
    usage: dict = field(default_factory=dict)  # their averages
    versions: dict = field(default_factory=dict)
    machine: dict = field(default_factory=dict)
    library: str = "dna"
    warnings: list = field(default_factory=list)  # things the reader must know, from the run itself
    circular: bool = False  # the donor's two ends are joined
    contigs: list = field(default_factory=list)  # the donor's sequences: [{name, label, length, circular}], one for each virus
    donor_library: list = field(default_factory=list)  # the same with what is known of each and its bases: [{..., info, sequence}]
    sample_meta: dict = field(default_factory=dict)  # {name: {study, description}} from the dataset manifest
    repeats: object = None  # optional Repeats index from UCSC RepeatMasker TE BED.gz
    cohort_target: int = 0  # optional multi-batch cohort target (e.g. 5000) shown on the site
    dataset_title: str = ""  # optional display name shown on the site instead of internal `dataset`
    cohort_plan: list = field(default_factory=list)  # optional master ordered sample plan for #/samples
    archive_dir: object = None  # optional archive directory with <sample>.wra.depth.gz for local VAF


_HGNC_CACHE = None


def _hgnc_index():
    """Lazily loads compact HGNC gene descriptions (empty dict when the optional file is absent)."""
    global _HGNC_CACHE
    if _HGNC_CACHE is None:
        path = Path(__file__).resolve().parent.parent / "data" / "annotation" / "hgnc_genes.json.gz"
        if path.exists():
            try:
                with gzip.open(path, "rt", encoding="utf-8") as fh:
                    _HGNC_CACHE = json.load(fh)
            except (OSError, ValueError):
                _HGNC_CACHE = {}
        else:
            _HGNC_CACHE = {}
    return _HGNC_CACHE


def gene_info_for(transfers, loci=()):
    """Returns {symbol: hgnc_entry} for all genes referenced by transfers and loci."""
    idx = _hgnc_index()
    if not idx:
        return {}
    names = set()
    for t in transfers or ():
        for field_name in ("genes", "breakpoint_genes"):
            raw = t.get(field_name) or ""
            for g in raw.split(", "):
                if g:
                    names.add(g)
        for m in t.get("gene_models") or ():
            if m.get("name"):
                names.add(m["name"])
    for loc in loci or ():
        for g in (loc.get("genes") or "").split(", "):
            if g:
                names.add(g)
        if loc.get("nearest"):
            names.add(loc["nearest"])
    out = {}
    for g in sorted(names):
        entry = idx.get(g) or idx.get(g.upper())
        if entry:
            out[g] = entry
    return out


def _apply_cohort_plan(samples, cohort_plan, failures=None):
    """Merges an ordered master cohort plan onto `samples`, tagging `order`/`wave` and adding queued rows."""
    if not cohort_plan:
        return samples
    if isinstance(cohort_plan, (str, os.PathLike)):
        try:
            cohort_plan = json.loads(Path(cohort_plan).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return samples
    if not isinstance(cohort_plan, list):
        return samples
    by_name = {each["name"]: dict(each) for each in samples if isinstance(each, dict) and each.get("name")}
    out = []
    seen = set()
    fail_keys = set(failures or ())
    for idx, item in enumerate(cohort_plan, 1):
        if not isinstance(item, dict):
            continue
        name = item.get("name") or item.get("sample") or ""
        if not name or name in seen:
            continue
        seen.add(name)
        order = item.get("order", idx)
        wave = item.get("wave", "")
        if name in by_name:
            row = by_name[name]
            row.setdefault("order", order)
            if wave and not row.get("wave"):
                row["wave"] = wave
            for k in ("study", "study_title", "description", "biosample", "donor_id", "donor_age", "donor_age_years", "age_unit",
                      "donor_sex", "tissue", "cell_line", "disease", "disease_arm", "ethnicity", "sample_title", "instrument",
                      "sample_group", "modality", "wga", "tissue_context", "infection", "accession", "batch"):
                if item.get(k) not in (None, "") and row.get(k) in (None, ""):
                    row[k] = item[k]
            out.append(row)
        else:
            row = {k: v for k, v in item.items() if v not in (None, "")}
            row["name"] = name
            row["order"] = order
            if wave:
                row["wave"] = wave
            row["stage"] = "failed" if name in fail_keys else "queued"
            out.append(row)
    next_order = len(out) + 1
    for each in samples:
        name = each.get("name")
        if name and name not in seen and each.get("stage") != "queued":
            row = by_name[name]
            row.setdefault("order", next_order)
            next_order += 1
            out.append(row)
    out.sort(key=lambda r: (r.get("order", 999999), r.get("name", "")))
    return out


_DONOR_ALIASES_CACHE = None
_DONOR_OFFSETS_CACHE = None
_DONOR_SUB_KINDS_CACHE = None
DEFAULT_DONOR_ALIASES_PATH = Path(__file__).resolve().parent.parent / "data" / "ref_genomes" / "screen_v5" / "donor_aliases.json"
DEFAULT_DONOR_OFFSETS_PATH = DEFAULT_DONOR_ALIASES_PATH.with_name("donor_alias_offsets.json")
DEFAULT_DONOR_MANIFEST_PATH = DEFAULT_DONOR_ALIASES_PATH.with_name("donors.json")


def _load_donor_sub_kinds(path=None):
    """Loads {contig_name: sub_kind} from `screen_v5/donors.json` (mtime-cached; returns {} if absent)."""
    global _DONOR_SUB_KINDS_CACHE
    target = Path(path) if path is not None else DEFAULT_DONOR_MANIFEST_PATH
    try:
        st = target.stat()
        sig = (str(target), st.st_mtime_ns, st.st_size)
    except OSError:
        return {}
    if path is None and _DONOR_SUB_KINDS_CACHE is not None and _DONOR_SUB_KINDS_CACHE[0] == sig:
        return _DONOR_SUB_KINDS_CACHE[1]
    try:
        raw = json.loads(target.read_text(encoding="utf-8"))
        out = {}
        for entry in raw if isinstance(raw, list) else ():
            if not isinstance(entry, dict) or not entry.get("name"):
                continue
            sub = (entry.get("info") or {}).get("sub_kind")
            if sub:
                out[str(entry["name"])] = str(sub)
    except (OSError, ValueError, TypeError):
        out = {}
    if path is None:
        _DONOR_SUB_KINDS_CACHE = (sig, out)
    return out


def _sync_contig_sub_kinds(contigs, library, sub_kinds):
    """Refreshes `info.sub_kind` on existing contigs/library entries from `donors.json` without mutating contig order."""
    if not sub_kinds:
        return
    for seq in (contigs, library):
        for entry in seq or ():
            if not isinstance(entry, dict):
                continue
            nm = entry.get("name")
            if nm in sub_kinds:
                info = entry.get("info")
                if not isinstance(info, dict):
                    info = {}
                    entry["info"] = info
                info["sub_kind"] = sub_kinds[nm]


def _adapter_contig_names(contigs, library=None, extra=None):
    """Returns the set of contig names tagged `info.sub_kind == 'sequencing_adapter'` (plus optional explicit overrides)."""
    found = {str(x) for x in (extra or ()) if x}
    for seq in (contigs, library):
        for entry in seq or ():
            if isinstance(entry, dict) and entry.get("name"):
                if (entry.get("info") or {}).get("sub_kind") == "sequencing_adapter":
                    found.add(str(entry["name"]))
    return found


def _adapter_depth_reads(records, adapter_names):
    """Sums `donor_depth` reads on `adapter_names` across sample dicts or per-sample result dicts."""
    if not adapter_names:
        return 0
    total = 0
    for rec in records or ():
        if not isinstance(rec, dict):
            continue
        for c in (rec.get("donor_depth") or {}).get("contigs") or ():
            if isinstance(c, dict) and c.get("name") in adapter_names:
                total += int(c.get("reads") or 0)
    return total


def _strip_adapter_locus(locus, adapter_names):
    """Strips `sequencing_adapter` hits from one locus; returns `(None, True)` for pure-adapter loci."""
    if not adapter_names or not isinstance(locus, dict):
        return locus, False
    orig_viruses = locus.get("viruses") if isinstance(locus.get("viruses"), dict) else {}
    orig_virus = locus.get("virus")
    bps = locus.get("breakpoints") or ()
    bp_single = locus.get("breakpoint") if isinstance(locus.get("breakpoint"), dict) else None
    detail = locus.get("detail") or ()
    touched = (
        any(k in adapter_names for k in orig_viruses)
        or (orig_virus in adapter_names)
        or any(isinstance(bp, dict) and bp.get("donor_chrom") in adapter_names for bp in bps)
        or (bp_single is not None and bp_single.get("donor_chrom") in adapter_names)
        or any(
            isinstance(row, (list, tuple)) and len(row) >= 5 and isinstance(row[3], list)
            and any(isinstance(p, (list, tuple)) and len(p) >= 6 and p[5] in adapter_names for p in row[3])
            for row in detail
        )
    )
    if not touched:
        return locus, False
    new_viruses = {k: v for k, v in orig_viruses.items() if k not in adapter_names and v > 0}
    if (orig_viruses and not new_viruses) or (not orig_viruses and orig_virus in adapter_names):
        return None, True
    out = dict(locus)
    if orig_viruses:
        out["viruses"] = dict(sorted(new_viruses.items(), key=lambda kv: (-kv[1], kv[0])))
    if orig_virus in adapter_names or (new_viruses and orig_virus not in new_viruses):
        out["virus"] = next(iter(out["viruses"])) if out.get("viruses") else None
    kept_bps = [bp for bp in bps if not (isinstance(bp, dict) and bp.get("donor_chrom") in adapter_names)]
    if "breakpoints" in out:
        out["breakpoints"] = kept_bps
    if bp_single is not None and bp_single.get("donor_chrom") in adapter_names:
        out["breakpoint"] = kept_bps[0] if kept_bps else None
    detail_coords = []
    if detail:
        new_detail = []
        for row in detail:
            if isinstance(row, (list, tuple)) and len(row) >= 5 and isinstance(row[3], list):
                dparts = [p for p in row[3] if not (isinstance(p, (list, tuple)) and len(p) >= 6 and p[5] in adapter_names)]
                if not dparts:
                    continue
                if len(dparts) != len(row[3]):
                    new_detail.append([row[0], row[1], row[2], dparts, *row[4:]])
                else:
                    new_detail.append(row)
                for p in dparts:
                    if isinstance(p, (list, tuple)) and len(p) >= 2 and isinstance(p[0], int) and isinstance(p[1], int):
                        detail_coords.extend((p[0], p[1]))
            else:
                new_detail.append(row)
        out["detail"] = new_detail
    bp_coords = [
        bp["donor"] for bp in kept_bps
        if isinstance(bp, dict) and isinstance(bp.get("donor"), int) and not isinstance(bp.get("donor"), bool)
    ]
    all_coords = [*bp_coords, *detail_coords]
    if all_coords:
        out["donor"] = [min(all_coords), max(all_coords)]
    elif orig_virus in adapter_names and isinstance(out.get("donor"), list):
        out["donor"] = [0, 0]
    return out, False


def _filter_adapter_loci_and_transfers(document, adapter_names, calling):
    """Drops pure `sequencing_adapter` loci/transfers and rescues mixed loci/transfers on their biological donors."""
    if not adapter_names:
        return 0, 0
    loci = document.get("loci") or []
    kept_loci = []
    dropped_locus_keys = set()
    dropped_by_sample = Counter()
    for loc in loci:
        cleaned, dropped = _strip_adapter_locus(loc, adapter_names)
        if dropped:
            if isinstance(loc, dict):
                if loc.get("key"):
                    dropped_locus_keys.add(loc["key"])
                if loc.get("sample"):
                    dropped_by_sample[loc["sample"]] += 1
        else:
            kept_loci.append(cleaned)
    document["loci"] = kept_loci
    by_loc = {loc["key"]: loc for loc in kept_loci if isinstance(loc, dict) and "key" in loc}

    rank_conf = {"high": 3, "medium": 2, "low": 1}
    transfers = document.get("transfers") or []
    kept_transfers = []
    dropped_transfers = 0
    for tr in transfers:
        orig_keys = tr.get("loci") or []
        kept_keys = [k for k in orig_keys if k not in dropped_locus_keys and k in by_loc] if orig_keys else []
        if orig_keys and not kept_keys:
            dropped_transfers += 1
            continue
        orig_viruses = tr.get("viruses") if isinstance(tr.get("viruses"), dict) else {}
        orig_virus = tr.get("virus")
        orig_joins = tr.get("joins") or ()
        orig_bp = tr.get("breakpoint") if isinstance(tr.get("breakpoint"), dict) else None
        shrunk = bool(orig_keys and len(kept_keys) < len(orig_keys))
        touched = (
            shrunk
            or any(k in adapter_names for k in orig_viruses)
            or (orig_virus in adapter_names)
            or any(isinstance(j, dict) and j.get("donor_chrom") in adapter_names for j in orig_joins)
            or (orig_bp is not None and orig_bp.get("donor_chrom") in adapter_names)
        )
        if not touched:
            kept_transfers.append(tr)
            continue
        members = [by_loc[k] for k in kept_keys] if kept_keys else []
        if members and any(m.get("viruses") for m in members):
            vir = Counter()
            for m in members:
                vir.update(m.get("viruses") or {})
            new_viruses = {k: v for k, v in vir.most_common() if k not in adapter_names and v > 0}
        else:
            new_viruses = dict(sorted(
                ((k, v) for k, v in orig_viruses.items() if k not in adapter_names and v > 0),
                key=lambda kv: (-kv[1], kv[0]),
            ))
        if not new_viruses and (orig_viruses or orig_virus in adapter_names):
            dropped_transfers += 1
            continue
        if orig_keys:
            tr["loci"] = kept_keys
        if new_viruses:
            tr["viruses"] = new_viruses
            if orig_virus in adapter_names or orig_virus not in new_viruses:
                tr["virus"] = next(iter(new_viruses))
        if members:
            pts = [bp for bp in pool_breakpoints(members, calling.tolerance) if bp.get("donor_chrom") not in adapter_names]
        else:
            pts = [j for j in orig_joins if isinstance(j, dict) and j.get("donor_chrom") not in adapter_names]
        if not pts and orig_joins:
            pts = [j for j in orig_joins if isinstance(j, dict) and j.get("donor_chrom") not in adapter_names]
        tr["breakpoint"] = best_join(pts, calling)
        tr["joins"] = pts[:4]
        tr["breakpoint_genes"] = (tr["breakpoint"].get("genes") or "") if tr["breakpoint"] else ""

        d_spans = [m["donor"] for m in members if isinstance(m.get("donor"), list) and len(m["donor"]) == 2 and m["donor"][1] > 0]
        if d_spans:
            d0, d1 = min(s[0] for s in d_spans), max(s[1] for s in d_spans)
        elif orig_virus in adapter_names:
            d0, d1 = 0, 0
        else:
            d0, d1 = (tr["donor"][0], tr["donor"][1]) if isinstance(tr.get("donor"), list) and len(tr["donor"]) == 2 else (0, 0)
        tr_v = tr.get("virus")
        same_pts = [
            bp["donor"] for bp in pts
            if isinstance(bp, dict) and isinstance(bp.get("donor"), int) and not isinstance(bp.get("donor"), bool)
            and (not tr_v or (bp.get("donor_chrom") or tr_v) == tr_v)
        ]
        if same_pts:
            if d0 <= 0 or tr_v != orig_virus:
                d0, d1 = min(same_pts), max(same_pts)
            else:
                d0, d1 = min(d0, *same_pts), max(d1, *same_pts)
        tr["donor"] = [d0, d1]

        if shrunk and members:
            by_s = {}
            for m in members:
                by_s.setdefault(m["sample"], []).append(m)
            saved_dedup = tr.get("detail_dedup")
            sc = [dedup_sample_counts(sl, saved_dedup=saved_dedup) for sl in by_s.values()]
            tr["samples"] = sorted(by_s)
            tr["n_samples"] = len(by_s)
            tr["start"] = min(m["start"] for m in members)
            tr["stop"] = max(m["stop"] for m in members)
            tr["reads"] = sum(c["reads"] for c in sc)
            tr["split"] = sum(c["split"] for c in sc)
            tr["discordant"] = sum(c["discordant"] for c in sc)
            tr["fragments"] = sum(c["fragments"] for c in sc)
            tr["score"] = sum(m.get("score", 0.0) for m in members)
            tr["confidence"] = max((m.get("confidence", "low") for m in members), key=rank_conf.get)
            if any(m.get("genes") for m in members):
                tr["genes"] = ", ".join(dict.fromkeys(g for m in members for g in (m.get("genes") or "").split(", ") if g))
            tr["where"] = next((m.get("where") for m in members if m.get("where")), tr.get("where", ""))
            if all("counted_pairs_exact" in m for m in members):
                tr["counted_pairs_exact"] = max(0, sum(m["counted_pairs_exact"] for m in members) - sum(c["dup_dc"] for c in sc))
            else:
                tr.pop("counted_pairs_exact", None)
        kept_transfers.append(tr)
    document["transfers"] = kept_transfers

    if dropped_by_sample:
        for sample in document.get("samples") or ():
            nm = sample.get("name")
            if nm in dropped_by_sample and isinstance(sample.get("loci"), int):
                sample["loci"] = max(0, sample["loci"] - dropped_by_sample[nm])
    return dropped_transfers, len(dropped_locus_keys)


_LR_TARGET_PREFIXES = ("V5|", "DFAM_EUK|", "V3|", "V4ADDON|", "VIRAL|")


def _lr_entries(val):
    """Long-read sidecar value -> list of entries (merged sidecars store `{key: [entries]}`, older ones `{key: entry}`)."""
    if isinstance(val, dict):
        return [val]
    if isinstance(val, list):
        return [e for e in val if isinstance(e, dict)]
    return []


def _lr_donor_name(name, aliases=None):
    raw = str(name or "")
    stripped = raw
    for pfx in _LR_TARGET_PREFIXES:
        if stripped.startswith(pfx):
            stripped = stripped[len(pfx):]
            break
    if aliases:
        return aliases.get(raw) or aliases.get(stripped) or stripped
    return stripped


def _lr_matches_transfer(entry, tr, sample_meta, aliases=None, allow_untagged=False):
    """True when long-read evidence `entry` may attach to transfer `tr`.

    The long-read sample must be one of the transfer's samples, or a paired sample of the same biological donor
    (both with a non-empty, equal study and an equal non-empty `ageing.biological_donor_id`). When the entry carries
    its MMseqs2 `target`, that donor must also be one of the transfer's donors. Untagged (legacy) entries attach only
    when `allow_untagged` is set.
    """
    lr = entry.get("lr_sample")
    if not lr:
        return bool(allow_untagged)
    samples = tr.get("samples") or ()
    if lr not in samples:
        from .ageing import biological_donor_id
        lm = sample_meta.get(lr) or {}
        l_study = str(lm.get("study") or "").strip()
        l_id = str(biological_donor_id({"name": lr, **lm}) or "").strip() if lm else ""
        if not (l_study and l_id):
            return False
        if not any(
            str((sample_meta.get(s) or {}).get("study") or "").strip() == l_study
            and str(biological_donor_id({"name": s, **(sample_meta.get(s) or {})}) or "").strip() == l_id
            for s in samples
        ):
            return False
    tgt = entry.get("target")
    if tgt:
        names = {_lr_donor_name(n, aliases) for n in (tr.get("virus"), *(tr.get("viruses") or {})) if n}
        if names and _lr_donor_name(tgt, aliases) not in names:
            return False
    return True


def _lr_index(sc):
    """`{chr: [(pos, [entries])]}` index of a long-read sidecar keyed by `chr:pos`."""
    by_chr = {}
    for k, val in sc.items():
        if ":" not in str(k):
            continue
        chrom, rest = str(k).split(":", 1)
        try:
            by_chr.setdefault(chrom, []).append((int(rest), _lr_entries(val)))
        except ValueError:
            continue
    return by_chr


def _find_lr_hit(sc, by_chr, tr, accept, tol=50):
    """Nearest accepted long-read entry for `tr`: exact id/`chr:start`/`chr:anchor` keys first, then within `tol` bp."""
    anchor = (tr.get("breakpoint") or {}).get("recipient")
    tid = tr.get("id")
    keys = (*([str(tid)] if tid is not None else []), f"{tr.get('chr')}:{tr.get('start')}",
            *([f"{tr.get('chr')}:{anchor}"] if anchor is not None else []))
    for k in keys:
        hit = next((e for e in _lr_entries(sc.get(k)) if accept(e)), None)
        if hit is not None:
            return hit
    if anchor is None:
        lo, hi = tr.get("start", 0) - tol, tr.get("stop", 0) + tol
        mid = (tr.get("start", 0) + tr.get("stop", 0)) // 2
    else:
        lo, hi, mid = anchor - tol, anchor + tol, anchor
    best = None
    for pos, entries in by_chr.get(tr.get("chr")) or ():
        if lo <= pos <= hi and (best is None or abs(pos - mid) < best[0]):
            e = next((e for e in entries if accept(e)), None)
            if e is not None:
                best = (abs(pos - mid), e)
    return best[1] if best else None


def _attach_lr_hit(tr, hit, by_locus):
    """Copies `meth`/`hic`/`long_reads` of a matched long-read entry onto `tr`, noting a paired donor's LR sample."""
    if "meth" in hit:
        meth = dict(hit["meth"] or {})
        lr = hit.get("lr_sample")
        if lr and lr not in (tr.get("samples") or ()):
            meth["lr_sample"] = lr
        tr["meth"] = meth
    if "hic" in hit and "hic" not in tr:
        tr["hic"] = hit["hic"]
    if hit.get("long_reads") and tr.get("loci"):
        tloc = by_locus.get(tr["loci"][0])
        if tloc is not None:
            tloc["long_reads"] = list(hit["long_reads"])[:10]


def _load_donor_aliases(path=None):
    """Loads {alias: canonical} donor deduplication map (cached; returns {} if absent)."""
    global _DONOR_ALIASES_CACHE
    if path is None and _DONOR_ALIASES_CACHE is not None:
        return _DONOR_ALIASES_CACHE
    target = Path(path) if path is not None else DEFAULT_DONOR_ALIASES_PATH
    try:
        raw = json.loads(target.read_text(encoding="utf-8"))
        out = {str(k): str(v) for k, v in raw.items() if k and v and k != v} if isinstance(raw, dict) else {}
    except (OSError, ValueError, TypeError):
        out = {}
    if path is None:
        _DONOR_ALIASES_CACHE = out
    return out


def _load_donor_alias_offsets(path=None):
    """Loads {alias: int_offset} donor coordinate shift map (cached; returns {} if absent)."""
    global _DONOR_OFFSETS_CACHE
    if path is None and _DONOR_OFFSETS_CACHE is not None:
        return _DONOR_OFFSETS_CACHE
    target = Path(path) if path is not None else DEFAULT_DONOR_OFFSETS_PATH
    try:
        raw = json.loads(target.read_text(encoding="utf-8"))
        out = {str(k): int(v) for k, v in raw.items() if k and isinstance(v, (int, float)) and not isinstance(v, bool)} if isinstance(raw, dict) else {}
    except (OSError, ValueError, TypeError):
        out = {}
    if path is None:
        _DONOR_OFFSETS_CACHE = out
    return out


def _merge_donor_depth(depth, aliases):
    """Remaps aliased contig names in a sample's `donor_depth`, summing reads/strong/mean."""
    if not aliases or not isinstance(depth, dict) or not depth.get("contigs"):
        return depth
    merged = {}
    order = []
    for entry in depth["contigs"]:
        if not isinstance(entry, dict) or not entry.get("name"):
            continue
        raw_name = entry["name"]
        canon = aliases.get(raw_name, raw_name)
        is_canon = raw_name == canon
        if canon not in merged:
            merged[canon] = {**entry, "name": canon}
            if isinstance(entry.get("mean"), list):
                merged[canon]["mean"] = list(entry["mean"])
            order.append(canon)
        else:
            cur = merged[canon]
            cur["reads"] = (cur.get("reads") or 0) + (entry.get("reads") or 0)
            cur["strong"] = (cur.get("strong") or 0) + (entry.get("strong") or 0)
            if is_canon:
                if entry.get("length"):
                    cur["length"] = entry["length"]
                if isinstance(entry.get("mean"), list):
                    if isinstance(cur.get("mean"), list) and len(cur["mean"]) == len(entry["mean"]):
                        cur["mean"] = [round(a + b, 3) for a, b in zip(entry["mean"], cur["mean"])]
                    else:
                        cur["mean"] = list(entry["mean"])
            elif isinstance(entry.get("mean"), list) and isinstance(cur.get("mean"), list) and len(cur["mean"]) == len(entry["mean"]):
                cur["mean"] = [round(a + b, 3) for a, b in zip(cur["mean"], entry["mean"])]
    return {**depth, "contigs": [merged[k] for k in order]}


_ALIAS_STRIP_PREFIXES = ("V5|", "VIRAL|", "DFAM_EUK|", "V3|", "V4ADDON|")


def _alias_resolve(name, aliases, offsets=None):
    """Resolves `name` (or its kingdom-prefixed suffix) through `aliases`, returning `(canon, offset, matched)`."""
    if not name or not aliases:
        return name, 0, False
    if name in aliases:
        return aliases[name], (offsets or {}).get(name, 0), True
    for pfx in _ALIAS_STRIP_PREFIXES:
        if name.startswith(pfx):
            raw = name[len(pfx):]
            if raw in aliases:
                return aliases[raw], (offsets or {}).get(raw, 0), True
    return name, 0, False


def _remap_votes(votes, aliases):
    if not isinstance(votes, dict) or not aliases:
        return votes
    out = Counter()
    for k, v in votes.items():
        canon, _, _ = _alias_resolve(k, aliases)
        out[canon] += v
    return dict(out.most_common())


def _remap_bp(bp, aliases, offsets):
    dc = bp.get("donor_chrom")
    canon, off, matched = _alias_resolve(dc, aliases, offsets)
    if not matched:
        return bp
    out = {**bp, "donor_chrom": canon}
    if off and isinstance(out.get("donor"), int) and not isinstance(out.get("donor"), bool):
        out["donor"] = out["donor"] + off
    return out


def _single_alias_offset(orig_viruses, orig_virus, aliases, offsets):
    names = [k for k, v in (orig_viruses or {}).items() if v]
    if not names and orig_virus:
        names = [orig_virus]
    if not names:
        return None
    resolved = [_alias_resolve(nm, aliases, offsets) for nm in names]
    if not any(m for _, _, m in resolved):
        return None
    offs = {off for _, off, _ in resolved}
    if len(offs) == 1:
        val = next(iter(offs))
        return val if val != 0 else None
    return None


def _canonicalize_locus(locus, aliases, offsets=None):
    if not aliases or not isinstance(locus, dict):
        return locus
    out = dict(locus)
    orig_viruses = out.get("viruses") if isinstance(out.get("viruses"), dict) else None
    orig_virus = out.get("virus")
    single_off = _single_alias_offset(orig_viruses, orig_virus, aliases, offsets)
    had_shifted_alias = bool(
        single_off
        or any(_alias_resolve(nm, aliases, offsets)[1] for nm in (orig_viruses or ()))
        or _alias_resolve(orig_virus, aliases, offsets)[1]
    )
    if orig_viruses:
        out["viruses"] = _remap_votes(orig_viruses, aliases)
    if orig_virus:
        out["virus"] = _alias_resolve(orig_virus, aliases)[0]
    if isinstance(out.get("donor_spans"), dict):
        new_ds = {}
        for nm, sp in out["donor_spans"].items():
            if not (isinstance(sp, (list, tuple)) and len(sp) == 2):
                continue
            canon, off, _ = _alias_resolve(nm, aliases, offsets)
            a, b = max(1, int(sp[0]) + off), max(1, int(sp[1]) + off)
            if canon in new_ds:
                new_ds[canon] = [min(new_ds[canon][0], a), max(new_ds[canon][1], b)]
            else:
                new_ds[canon] = [a, b]
        out["donor_spans"] = new_ds
    if out.get("breakpoints"):
        out["breakpoints"] = [_remap_bp(bp, aliases, offsets) for bp in out["breakpoints"]]
    if isinstance(out.get("breakpoint"), dict) and _alias_resolve(out["breakpoint"].get("donor_chrom"), aliases)[2]:
        out["breakpoint"] = _remap_bp(out["breakpoint"], aliases, offsets)
    detail_spans = []
    if out.get("detail"):
        new_detail = []
        for row in out["detail"]:
            if isinstance(row, (list, tuple)) and len(row) >= 5 and isinstance(row[3], list):
                changed = False
                dparts = []
                for part in row[3]:
                    if isinstance(part, (list, tuple)) and len(part) >= 6:
                        canon_p, off_p, matched_p = _alias_resolve(part[5], aliases, offsets)
                    else:
                        canon_p, off_p, matched_p = None, 0, False
                    if matched_p:
                        np_part = [part[0] + off_p, part[1] + off_p, part[2], part[3], part[4], canon_p]
                        dparts.append(np_part)
                        detail_spans.append((np_part[0], np_part[1]))
                        changed = True
                    elif isinstance(part, (list, tuple)) and len(part) == 5 and single_off:
                        np_part = [part[0] + single_off, part[1] + single_off, part[2], part[3], part[4]]
                        dparts.append(np_part)
                        detail_spans.append((np_part[0], np_part[1]))
                        changed = True
                    else:
                        dparts.append(part)
                        if isinstance(part, (list, tuple)) and len(part) >= 2 and isinstance(part[0], int) and isinstance(part[1], int):
                            detail_spans.append((part[0], part[1]))
                new_detail.append([row[0], row[1], row[2], dparts, *row[4:]] if changed else row)
            else:
                new_detail.append(row)
        out["detail"] = new_detail
    if isinstance(out.get("donor"), list) and len(out["donor"]) == 2 and had_shifted_alias:
        bp_coords = []
        for bp in out.get("breakpoints") or ():
            if isinstance(bp, dict) and isinstance(bp.get("donor"), int) and not isinstance(bp.get("donor"), bool):
                bp_coords.append(bp["donor"])
        if isinstance(out.get("breakpoint"), dict) and isinstance(out["breakpoint"].get("donor"), int) and not isinstance(out["breakpoint"].get("donor"), bool):
            bp_coords.append(out["breakpoint"]["donor"])
        if single_off:
            d0, d1 = out["donor"][0] + single_off, out["donor"][1] + single_off
        elif detail_spans:
            d0 = min(s[0] for s in detail_spans)
            d1 = max(s[1] for s in detail_spans)
        else:
            d0, d1 = out["donor"][0], out["donor"][1]
        if bp_coords:
            d0 = min(d0, *bp_coords)
            d1 = max(d1, *bp_coords)
        out["donor"] = [max(1, d0), max(1, d1)]
    return out


def _canonicalize_document_donors(document, aliases, offsets=None):
    """Deduplicates aliased donors across samples, loci, transfers, contigs, library, and screen."""
    if not aliases:
        return document
    donor = document.get("donor") or {}
    if isinstance(donor.get("contigs"), list):
        donor["contigs"] = [c for c in donor["contigs"] if c.get("name") not in aliases]
        donor["library_counts"] = dict(Counter(canonical_kind(c.get("kind"), c.get("info")) for c in donor["contigs"]))
        if donor.get("total_contigs") and len(donor["contigs"]) >= donor["total_contigs"] - len(aliases):
            donor.pop("total_contigs", None)
    if isinstance(donor.get("genes"), list):
        donor["genes"] = [
            {**g, "contig": aliases[g["contig"]]} if g.get("contig") in aliases else g
            for g in donor["genes"]
        ]
    if isinstance(document.get("library"), list):
        document["library"] = [e for e in document["library"] if e.get("name") not in aliases]
    if isinstance(document.get("screen"), dict) and isinstance(document["screen"].get("donors"), list):
        document["screen"]["donors"] = [d for d in document["screen"]["donors"] if d.get("name") not in aliases]
        if document["screen"].get("total_donors") is not None:
            document["screen"]["total_donors"] = len(donor.get("contigs") or document["screen"]["donors"])
    for sample in document.get("samples") or []:
        if sample.get("donor_depth"):
            sample["donor_depth"] = _merge_donor_depth(sample["donor_depth"], aliases)
    loci = document.get("loci") or []
    if loci:
        document["loci"] = [_canonicalize_locus(loc, aliases, offsets) for loc in loci]
    by_locus = {loc["key"]: loc for loc in document.get("loci") or [] if isinstance(loc, dict) and "key" in loc}
    for tr in document.get("transfers") or []:
        orig_tr_viruses = tr.get("viruses") if isinstance(tr.get("viruses"), dict) else None
        orig_tr_virus = tr.get("virus")
        tr_single_off = _single_alias_offset(orig_tr_viruses, orig_tr_virus, aliases, offsets)
        tr_had_alias = bool(
            tr_single_off
            or any(_alias_resolve(nm, aliases)[2] for nm in (orig_tr_viruses or ()))
            or _alias_resolve(orig_tr_virus, aliases)[2]
            or any(isinstance(j, dict) and _alias_resolve(j.get("donor_chrom"), aliases)[2] for j in (tr.get("joins") or ()))
            or (isinstance(tr.get("breakpoint"), dict) and _alias_resolve(tr["breakpoint"].get("donor_chrom"), aliases)[2])
        )
        if orig_tr_viruses:
            merged_v = _remap_votes(orig_tr_viruses, aliases)
            tr["viruses"] = merged_v
            winner = next(iter(merged_v), None)
            if winner:
                old_v = orig_tr_virus
                mapped_old = _alias_resolve(old_v, aliases)[0] if old_v else None
                tr["virus"] = winner if winner != mapped_old and merged_v.get(winner, 0) >= merged_v.get(mapped_old, 0) else (mapped_old or winner)
        elif orig_tr_virus:
            canon_tr, _, matched_tr = _alias_resolve(orig_tr_virus, aliases)
            if matched_tr:
                tr["virus"] = canon_tr
        if tr.get("joins"):
            tr["joins"] = [_remap_bp(j, aliases, offsets) for j in tr["joins"]]
        if isinstance(tr.get("breakpoint"), dict) and _alias_resolve(tr["breakpoint"].get("donor_chrom"), aliases)[2]:
            tr["breakpoint"] = _remap_bp(tr["breakpoint"], aliases, offsets)
        if tr_had_alias and isinstance(tr.get("donor"), list) and len(tr["donor"]) == 2:
            members = [by_locus[k] for k in (tr.get("loci") or ()) if k in by_locus and isinstance(by_locus[k].get("donor"), list) and len(by_locus[k]["donor"]) == 2]
            if members:
                d0 = min(m["donor"][0] for m in members)
                d1 = max(m["donor"][1] for m in members)
            elif tr_single_off:
                d0, d1 = tr["donor"][0] + tr_single_off, tr["donor"][1] + tr_single_off
            else:
                d0, d1 = tr["donor"][0], tr["donor"][1]
            same_bps = []
            tr_v = tr.get("virus")
            for bp in [*(tr.get("joins") or ()), *([tr["breakpoint"]] if isinstance(tr.get("breakpoint"), dict) else [])]:
                if isinstance(bp, dict) and isinstance(bp.get("donor"), int) and not isinstance(bp.get("donor"), bool):
                    if not tr_v or (bp.get("donor_chrom") or tr_v) == tr_v:
                        same_bps.append(bp["donor"])
            if same_bps:
                d0 = min(d0, *same_bps)
                d1 = max(d1, *same_bps)
            tr["donor"] = [max(1, d0), max(1, d1)]
    return document


def _compact_donor_catalog(contigs, library, transfers, screen, max_contigs=2000):
    """Computes `total_contigs`/`library_counts` and strips raw bases above `max_contigs` without dropping donor entries."""
    total_contigs = len(contigs or [])
    lib_counts = dict(Counter(canonical_kind(c.get("kind"), c.get("info")) for c in (contigs or [])))
    if total_contigs <= max_contigs:
        return contigs, library, screen, total_contigs, lib_counts
    comp_lib = [{**e, "sequence": ""} if e.get("sequence") else e for e in (library or [])]
    comp_screen = {**screen, "total_donors": total_contigs} if screen is not None else None
    return contigs, comp_lib, comp_screen, total_contigs, lib_counts


def assemble(found):
    """The results document for a Findings."""
    names = found.samples
    aliases = _load_donor_aliases()
    offsets = _load_donor_alias_offsets() if aliases else {}
    use_aliases = bool(aliases and len(found.contigs) > 1 and any(c.get("name") in aliases for c in found.contigs))
    contigs = [c for c in found.contigs if c.get("name") not in aliases] if use_aliases else found.contigs
    donor_library = [e for e in (found.donor_library or []) if e.get("name") not in aliases] if use_aliases else found.donor_library
    donor_genes = ([{**g, "contig": aliases[g["contig"]]} if g.get("contig") in aliases else g for g in (found.donor_genes or [])]
                   if use_aliases else found.donor_genes)
    results_map = found.results
    if use_aliases:
        results_map = {
            nm: {**done, "donor_depth": _merge_donor_depth(done.get("donor_depth"), aliases)} if done else done
            for nm, done in found.results.items()
        }
    loci = []
    for name in names:
        done = results_map.get(name)
        for locus in done["loci"] if done else []:
            loc = {**locus, "sample": name, "key": locus.get("key") or f"{name}:{locus['id']}"}
            loci.append(_canonicalize_locus(loc, aliases, offsets) if use_aliases else loc)
    adapter_names = _adapter_contig_names(contigs, donor_library)
    adapter_filtered = None
    if adapter_names:
        kept_loci = []
        loci_suppressed = 0
        for loc in loci:
            cleaned, dropped = _strip_adapter_locus(loc, adapter_names)
            if dropped:
                loci_suppressed += 1
            else:
                kept_loci.append(cleaned)
        loci = kept_loci
        adapter_filtered = {
            "contigs": len(adapter_names),
            "reads": _adapter_depth_reads(results_map.values(), adapter_names),
            "transfers_suppressed": 0,
            "loci_suppressed": loci_suppressed,
        }
    warnings = list(found.warnings)
    if found.genes:
        unknown = annotate(loci, found.genes)
        # unplaced and unlocalised scaffolds are not in an annotation such as GENCODE's, and that is no mismatch of names: warn when a whole chromosome is missing
        unknown = {each for each in unknown if re.fullmatch(r"(chr)?([0-9]{1,2}|X|Y|M|MT)", each)}
        if unknown:
            warnings.append(f"The gene file has no chromosome {', '.join(sorted(unknown))}, so the genes there are not named. "
                            "Check that the genome and the gene file name their chromosomes alike.")
    loci.sort(key=lambda each: (-each["score"], -each["reads"], each["sample"], each["chr"], each["start"]))
    genome = sum(length for _, length in found.chromosomes) or 3.1e9
    reach = chain_reach(found.calling.gap)
    noise = {"alone": {name: done["totals"].get("alone", 0) for name, done in results_map.items()}, "genome": genome, "reach": reach,
             "strong": {name: {each["name"]: each.get("strong", each["reads"]) for each in done["donor_depth"]["contigs"]}  # the reads that match each donor sequence well, in each sample
                        for name, done in results_map.items() if (done.get("donor_depth") or {}).get("contigs")}}
    for locus in loci:  # how unlikely it is that unrelated fragments would pile up like this in the sample
        locus["log10_e"] = round(log10_chains(locus["fragments"], noise["alone"].get(locus["sample"], 0), genome, reach), 1)
        locus["significant"] = locus["log10_e"] < math.log10(found.calling.alpha)
    transfers = merge_samples(loci, found.calling)
    by_key = {each["key"]: each for each in loci}
    for transfer in transfers:
        members = [by_key[key] for key in transfer["loci"]]
        transfer["genes"] = ", ".join(dict.fromkeys(gene for each in members for gene in each.get("genes", "").split(", ") if gene))
        transfer["where"] = members[0].get("where", "")
        point = transfer["breakpoint"]
        if point:
            transfer["breakpoint_genes"] = point.get("genes", "")
        transfer["gene_models"] = found.genes.models(transfer["chr"], transfer["start"], transfer["stop"]) if found.genes else []
        if "meth" not in transfer:
            best_meth = best_lr_meth(members)
            if best_meth:
                transfer["meth"] = best_meth
        if members and not members[0].get("long_reads"):
            lr_src = max(
                (m for m in members if m.get("long_reads")),
                key=lambda m: (
                    int((m.get("meth") or {}).get("junction_type") != "single_junction"),
                    len(m.get("long_reads") or ()),
                ),
                default=None,
            )
            if lr_src:
                members[0]["long_reads"] = list(lr_src["long_reads"])[:10]
    labels = {each["name"]: each["label"] for each in contigs}
    contig_genes = {}
    for g in donor_genes or []:
        contig_genes.setdefault(g.get("contig") or "", []).append(g)
    lib_info = {each["name"]: each.get("info") for each in (donor_library or [])}
    rank_contigs = [{**each, "genes": contig_genes.get(each["name"], []) if len(contigs) > 1 else (donor_genes or []),
                     "info": each.get("info") or lib_info.get(each["name"]) or {}} for each in contigs]
    sample_studies = {name: (found.sample_meta.get(name) or {}).get("study") or name for name in names}
    assemble_sample_meta = {
        name: {
            **(found.sample_meta.get(name) or {}),
            **({"stage": "done", "sequenced": results_map[name].get("sequenced", 0),
                "donor_depth": results_map[name].get("donor_depth"),
                "quality": (results_map[name].get("quality") or {}).get("quality", [])}
               if name in results_map else {}),
        }
        for name in names
    }
    lr_from_results = {}
    for lr_name, done in results_map.items():
        bt = done.get("longread_by_transfer")
        if isinstance(bt, dict):
            for k, val in bt.items():
                for e in _lr_entries(val):
                    lr_from_results.setdefault(k, []).append({"lr_sample": lr_name, **e})
    if lr_from_results:
        by_locus_asm = {each["key"]: each for each in loci}
        lr_by_chr_asm = _lr_index(lr_from_results)
        lr_aliases = _load_donor_aliases()
        for tr in transfers:
            if "meth" in tr:
                continue
            hit = _find_lr_hit(lr_from_results, lr_by_chr_asm, tr,
                               lambda e, tr=tr: _lr_matches_transfer(e, tr, assemble_sample_meta, lr_aliases))
            if hit:
                _attach_lr_hit(tr, hit, by_locus_asm)
    if getattr(found, "archive_dir", None):
        from .clonality import annotate_transfer_vaf
        annotate_transfer_vaf(transfers, found.archive_dir, loci=loci)
    rank_transfers(transfers, loci, found.calling, len(names), found.donor_name, noise, labels,
                   contigs=rank_contigs, sample_studies=sample_studies, repeats=found.repeats,
                   sample_meta=assemble_sample_meta, n_done=len(results_map) or len(names))
    keep_reads(loci, transfers, samples=assemble_sample_meta)
    tables = {"genes": gene_table(transfers), "hotspots": hotspots(transfers), "donor_junctions": donor_junctions(transfers)}
    insertions = {name: [each for each in transfers if name in each["samples"]] for name in names}
    own_tiers = {name: [row["tier"] for each in insertions[name] for row in each["by_sample"] if row["sample"] == name]
                 for name in names}
    samples = []
    for name in names:
        done = results_map.get(name)
        entry = {"name": name, **found.status.get(name, {"stage": "done" if done else "waiting"})}
        sample_info = found.sample_meta.get(name) or {}
        for meta_key in ("study", "description", "study_title", "biosample", "donor_age", "donor_age_years", "age_unit", "donor_sex", "tissue", "cell_line", "disease", "ethnicity", "sample_title", "instrument", "sample_group",
                         "modality", "wga", "tissue_context", "infection", "archive_q_mode"):
            if sample_info.get(meta_key):
                entry[meta_key] = sample_info[meta_key]
        if not entry.get("sample_group") and sample_info:
            grp = classify_sample_group(sample_info)
            if grp:
                entry["sample_group"] = grp
        if done:
            quality = done["quality"]
            sequenced = quality.get("sequenced", 0)
            entry.update(
                sequenced=sequenced, trimmed=quality.get("trimmed", 0), donor_pairs=done["donor_pairs"],
                viral_fraction=float(f'{done["donor_pairs"] / sequenced:.4g}') if sequenced else None,
                crossing=done["totals"]["crossing"], split=done["totals"]["split"],
                loci=sum(each["sample"] == name for each in loci), quality=quality.get("quality", []),
                insert_peak=quality.get("insert_peak"), duplication=quality.get("duplication"), gc=quality.get("gc"),
                q30=quality.get("q30"), adapter_trimmed=quality.get("adapter_trimmed"), profile=done.get("profile"),
                accession=done.get("accession", ""), input_gb=done.get("input_gb") or None,
                donor_depth=done.get("donor_depth"), alone=done["totals"].get("alone"), insertions=[each["id"] for each in insertions[name]],
                tiers={str(tier): own_tiers[name].count(tier) for tier in LABELS},
            )
            if done.get("longread_summary"):
                entry["longread_summary"] = done["longread_summary"]
        samples.append(entry)
    samples = _apply_cohort_plan(samples, getattr(found, "cohort_plan", None), found.failures)
    chromosomes = [(name, length) for name, length in found.chromosomes
                   if MAIN_CHROMOSOME.fullmatch(name) or any(each["chr"] == name for each in loci)]
    headline, sentence = describe(transfers, found.donor_name, found.recipient_name, samples, loci, found.genes is not None, labels)
    gene_info = gene_info_for(transfers, loci)
    raw_screen = screen_table(found if not use_aliases else _AliasesFoundProxy(found, contigs, results_map), samples, transfers)
    comp_contigs, comp_lib, comp_screen, total_contigs, lib_counts = _compact_donor_catalog(
        contigs, donor_library, transfers, raw_screen
    )
    donor_block = {"name": found.donor_name, "length": found.donor_length, "genes": donor_genes,
                   "circular": found.circular, "contigs": comp_contigs}
    if total_contigs > len(comp_contigs):
        donor_block["total_contigs"] = total_contigs
    if found.contigs:
        donor_block["library_counts"] = lib_counts
    doc = {
        "version": VERSION,
        "meta": {
            "title": f"{found.donor_name} into {found.recipient_name}", "headline": headline, "summary": sentence,
            "dataset": found.dataset, "library": found.library, "note": RNA_NOTE if found.library == "rna" else "",
            **({"dataset_title": found.dataset_title} if getattr(found, "dataset_title", "") else {}),
            "warnings": warnings, "calling": asdict(found.calling), "annotated": found.genes is not None,
            "tier_schema": TIER_SCHEMA,
            "tiers": legend(found.calling),
            "generated": datetime.now().astimezone().isoformat(timespec="seconds"),
            "finished": not any(
                each.get("stage") not in ("done", "failed")
                and not (
                    each.get("stage") == "queued"
                    and (str(each.get("modality") or "").lower() in ("hifi", "ont") or str(each.get("wave") or "").startswith("Wave LR"))
                )
                for each in samples
            ),
            "machine": found.machine, "versions": found.versions,
            **({"adapter_filtered": adapter_filtered} if adapter_filtered else {}),
            **({"cohort_target": found.cohort_target} if found.cohort_target > 0 else {}),
        },
        "donor": donor_block,
        "recipient": {"name": found.recipient_name,
                      "chromosomes": sorted(chromosomes, key=lambda each: chromosome_order(each[0]))},
        "samples": samples,
        "transfers": transfers,
        "loci": loci,
        **tables,
        **({"gene_info": gene_info} if gene_info else {}),
        "cohort": {**cohort_summary(transfers, samples, tables), **({"cohort_target": found.cohort_target} if found.cohort_target > 0 else {})},
        "screen": comp_screen,
        "library": comp_lib,
        "failures": found.failures,
        "run": {**found.settings, "jobs": timeline(found.jobs, now=found.series[-1]["t"] if found.series else None), "telemetry": found.series, "usage": found.usage},
    }
    doc["ageing"] = compute_ageing(doc)
    return doc


class _AliasesFoundProxy:
    def __init__(self, found, contigs, results_map):
        self._found = found
        self.contigs = contigs
        self.results = results_map

    def __getattr__(self, name):
        return getattr(self._found, name)


class _SavedRepeats:
    """Preserves existing `human_repeat` annotations on a document when `rerank()` is called without a RepeatMasker table."""

    def __init__(self, transfers):
        self.by_site = {}
        for each in transfers:
            hit = each.get("human_repeat")
            if not hit:
                continue
            point = each.get("breakpoint")
            r_start = point["recipient"] if resolved(point) else each["start"]
            r_stop = point["recipient"] if resolved(point) else each["stop"]
            self.by_site[(each["chr"], r_start, r_stop)] = hit

    def overlap(self, chrom, start, stop, flank=500):
        return self.by_site.get((chrom, start, stop))


def rerank(document, repeats=None, sample_reports=None, extra_loci=None, longread_sidecar=None, hic_sidecar=None, cohort_plan=None, longread_summaries=None, adapter_contigs=None, archive_dir=None):
    """Re-ranks an existing results.json document in place and updates all derived tables, summaries, and kept reads.

    Accepts optional additive sidecars:
      * `sample_reports`: sentinel background reports `{sample: {checked, k, species}}`
      * `extra_loci`: additional locus dicts (e.g. from `denovo-scan` or `rescan-archive`)
      * `longread_sidecar`: `{transfer_key_or_id: {"meth": ..., "long_reads": [...]}}`
      * `hic_sidecar`: `{transfer_key_or_id: {"cis_confirmed": bool, ...}}`
      * `cohort_plan`: optional ordered master sample plan to annotate `order`/`wave` and show queued rows
      * `longread_summaries`: optional `{sample: summary_dict}` from `longread.json`
    """
    meta = document.setdefault("meta", {})
    calling_fields = {each.name for each in fields(Calling)}
    calling = Calling(**{key: value for key, value in (meta.get("calling") or {}).items() if key in calling_fields})
    donor = document.get("donor") or {}
    recipient = document.get("recipient") or {}
    samples = document.get("samples") or []
    transfers = document.get("transfers") or []
    loci = document.get("loci") or []
    if extra_loci:
        seen_keys = {each.get("key") for each in loci}
        seen_lr = {
            (each.get("sample"), each.get("chr"), each.get("start"), each.get("stop"))
            for each in loci
            if each.get("source") == "longread"
        }
        new_loci = []
        for loc in extra_loci:
            if loc.get("key") in seen_keys:
                continue
            lr_sig = (
                (loc.get("sample"), loc.get("chr"), loc.get("start"), loc.get("stop"))
                if loc.get("source") == "longread"
                else None
            )
            if lr_sig is not None and lr_sig in seen_lr:
                continue
            loci.append(loc)
            seen_keys.add(loc.get("key"))
            if lr_sig is not None:
                seen_lr.add(lr_sig)
            new_loci.append(loc)
        if new_loci:
            from .loci import best_join, dedup_sample_counts, pool_breakpoints
            by_loc_all = {each.get("key"): each for each in loci}
            tr_by_chr = {}
            for tr in transfers:
                tr_by_chr.setdefault(tr.get("chr"), []).append(tr)
            rank_conf = {"low": 0, "medium": 1, "high": 2}
            standalone = []
            for loc in new_loci:
                hit_tr = next(
                    (tr for tr in tr_by_chr.get(loc.get("chr"), ())
                     if loc["start"] <= tr["stop"] + calling.merge_gap
                     and loc["stop"] >= tr["start"] - calling.merge_gap),
                    None,
                )
                if hit_tr is None:
                    standalone.append(loc)
                    continue
                hit_tr["start"] = min(hit_tr["start"], loc["start"])
                hit_tr["stop"] = max(hit_tr["stop"], loc["stop"])
                hit_tr["loci"].append(loc["key"])
                members = [by_loc_all[k] for k in hit_tr["loci"] if k in by_loc_all]
                by_s = {}
                for m in members:
                    by_s.setdefault(m["sample"], []).append(m)
                sc = [dedup_sample_counts(sl, saved_dedup=hit_tr.get("detail_dedup")) for sl in by_s.values()]
                joins = pool_breakpoints(members, calling.tolerance)
                vir = Counter()
                for m in members:
                    vir.update(m.get("viruses", {}))
                hit_tr["samples"] = sorted(by_s)
                hit_tr["n_samples"] = len(by_s)
                hit_tr["reads"] = sum(c["reads"] for c in sc)
                hit_tr["split"] = sum(c["split"] for c in sc)
                hit_tr["discordant"] = sum(c["discordant"] for c in sc)
                hit_tr["score"] = sum(m.get("score", 0.0) for m in members)
                hit_tr["confidence"] = max((m.get("confidence", "low") for m in members), key=rank_conf.get)
                hit_tr["donor"] = [min(m["donor"][0] for m in members), max(m["donor"][1] for m in members)]
                hit_tr["viruses"] = dict(vir.most_common())
                if not hit_tr.get("virus") and vir:
                    hit_tr["virus"] = vir.most_common(1)[0][0]
                hit_tr["breakpoint"] = best_join(joins, calling)
                hit_tr["joins"] = joins[:4]
                if any(m.get("genes") for m in members):
                    hit_tr["genes"] = _union_genes(members)
                if not hit_tr.get("where"):
                    hit_tr["where"] = next((m.get("where") for m in members if m.get("where")), "")
                hit_tr["breakpoint_genes"] = (hit_tr["breakpoint"].get("genes") or "") if hit_tr["breakpoint"] else ""
                if all("counted_pairs_exact" in m for m in members):
                    hit_tr["counted_pairs_exact"] = max(0, sum(m["counted_pairs_exact"] for m in members) - sum(c["dup_dc"] for c in sc))
                else:
                    hit_tr.pop("counted_pairs_exact", None)
                if members and all(m.get("source") == "longread" for m in members):
                    hit_tr["source"] = "longread"
                else:
                    hit_tr.pop("source", None)
            if standalone:
                added_transfers = merge_samples(standalone, calling)
                for tr in added_transfers:
                    members = [by_loc_all[k] for k in tr.get("loci", []) if k in by_loc_all]
                    tr.setdefault("genes", _union_genes(members))
                    tr.setdefault("where", next((m.get("where") for m in members if m.get("where")), ""))
                    if tr.get("breakpoint") and tr["breakpoint"].get("genes") is not None:
                        tr.setdefault("breakpoint_genes", tr["breakpoint"]["genes"])
                    tr.setdefault("gene_models", [])
                    tr.pop("id", None)
                transfers.extend(added_transfers)
            document["transfers"] = transfers
    def _index_sidecar(sc):
        by_chr = {}
        for k, val in sc.items():
            if ":" not in k:
                continue
            chrom, rest = k.split(":", 1)
            try:
                pos = int(rest)
            except ValueError:
                continue
            by_chr.setdefault(chrom, []).append((pos, val))
        return by_chr

    def _find_sidecar(sc, by_chr, tr, tol=50):
        tid = tr.get("id")
        keys = (*([str(tid)] if tid is not None else []), f"{tr.get('chr')}:{tr.get('start')}", f"{tr.get('chr')}:{(tr.get('breakpoint') or {}).get('recipient')}")
        hit = next((sc[k] for k in keys if k in sc), None)
        if hit is not None:
            return hit
        chrom = tr.get("chr")
        if not chrom:
            return None
        cand = by_chr.get(chrom)
        if not cand:
            return None
        anchor = (tr.get("breakpoint") or {}).get("recipient")
        if anchor is None:
            lo, hi = tr.get("start", 0) - tol, tr.get("stop", 0) + tol
            mid = (tr.get("start", 0) + tr.get("stop", 0)) // 2
        else:
            lo, hi = anchor - tol, anchor + tol
            mid = anchor
        best = None
        for pos, val in cand:
            if lo <= pos <= hi:
                dist = abs(pos - mid)
                if best is None or dist < best[0]:
                    best = (dist, val)
        return best[1] if best else None
    loc_by_key = {each.get("key"): each for each in loci}
    for tr in transfers:  # a transfer is long-read-only when every member locus came from long reads
        mem = [loc_by_key[k] for k in tr.get("loci") or () if k in loc_by_key]
        if mem and all(m.get("source") == "longread" for m in mem):
            tr["source"] = "longread"
        else:
            tr.pop("source", None)
    if longread_sidecar is not None:
        by_locus = {each["key"]: each for each in loci}
        lr_meta = {each["name"]: each for each in samples if isinstance(each, dict) and each.get("name")}
        lr_aliases = _load_donor_aliases()
        lr_by_chr = _lr_index(longread_sidecar)
        for tr in transfers:
            members = [by_locus[k] for k in tr.get("loci") or () if k in by_locus]
            hit = _find_lr_hit(longread_sidecar, lr_by_chr, tr,
                               lambda e, tr=tr: _lr_matches_transfer(e, tr, lr_meta, lr_aliases, allow_untagged=True))
            if hit:
                for m in members:
                    if m.get("source") != "longread":
                        m.pop("long_reads", None)
                _attach_lr_hit(tr, hit, by_locus)
                continue
            # No verified match: purge stale (possibly cross-sample) evidence, keeping only the transfer's own LR loci.
            own_meth = best_lr_meth([m for m in members if m.get("source") == "longread"])
            if own_meth:
                tr["meth"] = own_meth
            else:
                tr.pop("meth", None)
            for m in members:
                if m.get("source") != "longread":
                    m.pop("long_reads", None)
    if hic_sidecar:
        hic_by_chr = _index_sidecar(hic_sidecar)
        for tr in transfers:
            hit = _find_sidecar(hic_sidecar, hic_by_chr, tr)
            if hit:
                tr["hic"] = hit
    aliases = _load_donor_aliases()
    if aliases and len(donor.get("contigs") or []) > 1:
        _canonicalize_document_donors(document, aliases, _load_donor_alias_offsets())
        loci = document.get("loci") or []
    contigs = donor.get("contigs") or []
    if len(contigs) > 1:
        _sync_contig_sub_kinds(contigs, document.get("library"), _load_donor_sub_kinds())
    adapter_names = _adapter_contig_names(contigs, document.get("library"), extra=adapter_contigs)
    if adapter_names:
        dropped_tr, dropped_loc = _filter_adapter_loci_and_transfers(document, adapter_names, calling)
        loci = document.get("loci") or []
        transfers = document.get("transfers") or []
        prev_af = meta.get("adapter_filtered") if isinstance(meta.get("adapter_filtered"), dict) else {}
        meta["adapter_filtered"] = {
            "contigs": len(adapter_names),
            "reads": _adapter_depth_reads(samples, adapter_names),
            "transfers_suppressed": prev_af.get("transfers_suppressed", 0) + dropped_tr,
            "loci_suppressed": prev_af.get("loci_suppressed", 0) + dropped_loc,
        }
    labels = {each["name"]: each["label"] for each in contigs if "name" in each and "label" in each}
    contig_genes = {}
    for gene in donor.get("genes") or []:
        contig_genes.setdefault(gene.get("contig") or "", []).append(gene)
    lib_info = {each["name"]: each.get("info") for each in (document.get("library") or []) if isinstance(each, dict) and "name" in each}
    rank_contigs = [{**each,
                     "genes": contig_genes.get(each["name"], []) if len(contigs) > 1 else (donor.get("genes") or []),
                     "info": each.get("info") or lib_info.get(each["name"]) or {}}
                    for each in contigs]
    sample_studies = {each["name"]: each.get("study") or each["name"] for each in samples}
    sample_meta = {each["name"]: each for each in samples}

    alone = {each["name"]: each["alone"] for each in samples if each.get("alone") is not None}
    strong = {each["name"]: {c["name"]: c.get("strong", c["reads"]) for c in (each.get("donor_depth") or {}).get("contigs") or []}
              for each in samples if (each.get("donor_depth") or {}).get("contigs")}
    noise = None
    if alone or strong:
        genome = sum(length for _, length in (recipient.get("chromosomes") or [])) or 3.1e9
        noise = {"alone": alone, "genome": genome, "reach": chain_reach(calling.gap), "strong": strong}

    effective_repeats = repeats
    if effective_repeats is None and any(each.get("human_repeat") or each.get("outside_known_human_te") for each in transfers):
        effective_repeats = _SavedRepeats(transfers)

    eff_archive = archive_dir or (document.get("run") or {}).get("archive_dir")
    if eff_archive:
        from .clonality import annotate_transfer_vaf
        annotate_transfer_vaf(transfers, eff_archive, loci=loci)
    screen_cells = (document.get("screen") or {}).get("cells")
    n_done_samples = sum(1 for s in samples if isinstance(s, dict) and s.get("stage") == "done") or len(samples) or 1
    rank_transfers(transfers, loci, calling, len(samples), donor.get("name", "donor"), noise, labels or None,
                   contigs=rank_contigs or None, sample_studies=sample_studies, repeats=effective_repeats,
                   sample_reports=sample_reports, sample_meta=sample_meta,
                   screen_cells=screen_cells, n_done=n_done_samples)
    keep_reads(loci, transfers, samples=sample_meta)

    tables = {"genes": gene_table(transfers), "hotspots": hotspots(transfers), "donor_junctions": donor_junctions(transfers)}
    document["genes"] = tables["genes"]
    document["hotspots"] = tables["hotspots"]
    document["donor_junctions"] = tables["donor_junctions"]

    insertions = {each["name"]: [] for each in samples}
    for t in transfers:
        for sn in t["samples"]:
            bucket = insertions.get(sn)
            if bucket is not None:
                bucket.append(t)
    for sample in samples:
        name = sample["name"]
        if sample.get("stage") == "done" or "insertions" in sample or "tiers" in sample:
            mine = insertions[name]
            own_tiers = [row["tier"] for t in mine for row in t["by_sample"] if row["sample"] == name]
            sample["insertions"] = [t["id"] for t in mine]
            sample["tiers"] = {str(tier): own_tiers.count(tier) for tier in LABELS}

    if sample_reports:
        from .sentinel import expected_flora_for_sample
        ord_ = {"high": 2, "moderate": 1, "low": 0}
        for sample in samples:
            rep = sample_reports.get(sample.get("name"))
            if not rep:
                continue
            exp_set = expected_flora_for_sample(sample)
            expected, unexpected = [], []
            for sp, info in (rep.get("species") or {}).items():
                row = {"sp": sp, "reads": info.get("reads", 0), "frac": info.get("fraction", 0.0), "risk": info.get("risk", "low")}
                (expected if sp in exp_set else unexpected).append(row)
            mu = max((ord_.get(x["risk"], 0) for x in unexpected), default=0)
            me = max((ord_.get(x["risk"], 0) for x in expected), default=0)
            status = "kitome_high" if mu >= 2 else "kitome_mod" if mu == 1 else "flora" if me >= 1 else "clean"
            expected.sort(key=lambda x: (-ord_.get(x["risk"], 0), -x["reads"]))
            unexpected.sort(key=lambda x: (-ord_.get(x["risk"], 0), -x["reads"]))
            sample["sentinel"] = {"checked": rep.get("checked", 0), "status": status, "expected": expected[:4], "unexpected": unexpected[:4]}
    if sample_reports or extra_loci or longread_sidecar or hic_sidecar or longread_summaries:
        meta["enriched"] = True

    if cohort_plan:
        samples = _apply_cohort_plan(samples, cohort_plan, document.get("failures"))
        document["samples"] = samples
    if longread_summaries:
        for sample in samples:
            lr_sum = longread_summaries.get(sample.get("name"))
            if lr_sum:
                sample["longread_summary"] = lr_sum
                if sample.get("stage") == "queued":
                    sample["stage"] = "done"

    cohort_target = (document.get("cohort") or {}).get("cohort_target") or meta.get("cohort_target") or 0
    document["cohort"] = {**cohort_summary(transfers, samples, tables),
                          **({"cohort_target": cohort_target} if cohort_target > 0 else {})}

    if document.get("screen") is not None and len(contigs) >= 2:
        if any((each.get("donor_depth") or {}).get("contigs") for each in samples):
            sample_depths = [(each["name"], each.get("donor_depth"), each.get("sequenced", 0)) for each in samples]
            document["screen"] = _build_screen(contigs, sample_depths, transfers)
        else:
            document["screen"] = _build_screen(contigs, (), transfers, base_screen=document["screen"])

    if contigs and "library_counts" not in donor:
        donor["library_counts"] = dict(Counter(canonical_kind(c.get("kind"), c.get("info")) for c in contigs))
    headline, sentence = describe(transfers, donor.get("name", "donor"), recipient.get("name", "recipient"),
                                  samples, loci, meta.get("annotated", True), labels or None)
    meta["headline"] = headline
    meta["summary"] = sentence
    meta["tier_schema"] = TIER_SCHEMA
    meta["tiers"] = legend(calling)
    meta["generated"] = datetime.now().astimezone().isoformat(timespec="seconds")
    document["ageing"] = compute_ageing(document)
    return document


def replace_file(source, target, attempts=6):
    """Moves a finished file over an older one. On Windows the older one may be open in a reader for a moment, which
    refuses the move, so a refusal is tried again a few times before it is believed."""
    for attempt in range(attempts):
        try:
            os.replace(source, target)
            return
        except PermissionError:
            if attempt == attempts - 1:
                raise
            time.sleep(0.05 * (attempt + 1))


def write_json(path, document, *, indent=None):
    """A JSON file that appears whole or not at all."""
    path = os.fspath(path)
    tmp = f"{path}.{os.getpid()}.tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as file:
            if indent is None:
                json.dump(document, file, separators=(",", ":"))
            else:
                json.dump(document, file, indent=indent)
                file.write("\n")
        replace_file(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def write_table(path, header, rows):
    """A CSV file that appears whole or not at all."""
    path = os.fspath(path)
    tmp = f"{path}.{os.getpid()}.tmp"
    try:
        with open(tmp, "w", newline="", encoding="utf-8") as file:
            writer = csv.writer(file)
            writer.writerow(header)
            writer.writerows(rows)
        replace_file(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def write(results, folder):
    """Writes results.json, results.page.json (the same findings packed, for the page of a run in progress; none when the document cannot be packed), the ranked
    insertions and the samples as tables, and the table in the old pipeline's layout, replacing any earlier ones atomically."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "results.json")
    write_json(path, results)
    packed, page = pack(results), os.path.join(folder, "results.page.json")  # the same findings, a fifth of the size: what the page of a run in progress reads, so that it need not read the whole of results.json
    if "pack" in packed:
        write_json(page, packed)
    elif os.path.exists(page):  # a document that cannot be packed: the file of an earlier write would say the page what is no longer so, so the page is left to read results.json
        try:
            os.remove(page)
        except OSError:
            pass
    write_table(os.path.join(folder, "insertions.csv"),
                ["rank", "ev_grade", "ev_sub", "disposition", "disp_reasons", "origin_tag", "log10_e_cohort", "tier", "label", "chr", "start", "stop", "join_recipient", "join_donor", "orientation", "genes",
                 "where", "n_samples", "samples", "fragments", "split", "discordant", "flags", "why"],
                [[each["rank"], each.get("ev_grade", ""), each.get("ev_sub", ""), each.get("disposition", ""),
                  "|".join(each.get("disp_reasons") or ()), each.get("origin_tag", ""), each.get("log10_e_cohort", ""),
                  each["tier"], each["tier_label"], each["chr"], each["start"], each["stop"],
                  (each["breakpoint"] or {}).get("recipient", ""), (each["breakpoint"] or {}).get("donor", ""),
                  each["orientation"] or "", each["genes"], each["where"], each["n_samples"], "|".join(each["samples"]),
                  each["fragments"], each["split"], each["discordant"], "|".join(flag["code"] for flag in each["flags"]),
                  "; ".join(each["why"])] for each in results["transfers"]])
    write_table(os.path.join(folder, "samples.csv"),
                ["sample", "accession", "stage", "input_gb", "sequenced_pairs", "viral_pairs", "viral_fraction", "insertions",
                 "tier1_complete", "tier2_strong", "tier3_moderate", "tier4_low", "tier5_blocked"],
                [[each["name"], each.get("accession", ""), each.get("stage", ""), each.get("input_gb") or "",
                  each.get("sequenced", ""), each.get("donor_pairs", ""), each.get("viral_fraction", ""),
                  len(each.get("insertions", [])), *(each.get("tiers", {}).get(str(tier), "") for tier in (1, 2, 3, 4, 5))]
                 for each in results["samples"]])
    rows = []
    for each in results["loci"]:
        point = each["breakpoints"][0] if each["breakpoints"] else None
        rows.append([each["sample"], each["id"], each["chr"], each["start"], each["stop"], len(each["types"]),
                     "|".join(each["types"]), each["reads"], each.get("genes", ""), each["split"], each["discordant"],
                     f"{each['chr']}:{point['recipient']}" if point else "", each["confidence"]])
    write_table(os.path.join(folder, "putative_insertion_table.csv"),
                ["srr", "id", "chr", "start", "stop", "num_crossings", "unique_crossings", "num_reads", "gene_name",
                 "split_fragments", "discordant_fragments", "breakpoint", "confidence"], rows)
    return path
