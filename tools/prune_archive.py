"""Safe selective pruning helper for Profile B `.wra.cram` archives under the 4 TB `D:` ceiling.

`D:` holds `3,844 GB` usable decimal (~3,580 GiB, after the 150 GB floor): ~596 saliva/mucosal runs
(6.45 GB) or ~2,562-4,271 clean-blood runs (0.9-1.5 GB), never 5,000.

Retention invariants:
  * NEVER prune mucosal, tumor, virus-positive, ROI-hit, or unscreened high-unmapped runs.
  * Prune ONLY hit-free clean-blood `.wra.cram` archives AND ONLY after both `sentinel` and
    `denovo-scan` completion sidecars exist.
  * Profile B retention: `--apply` deletes only `.wra.cram` and `.wra.cram.crai`; it always retains
    `.wra.json` sidecars and `.wra.depth.gz` coverage tracks.
  * Defaults to `--dry-run`; requires explicit `--apply` to delete anything.
"""
import argparse
import json
import re
import sys
from pathlib import Path

USABLE_DECIMAL_GB = 3844.0
DEFAULT_FLOOR_GB = 150.0
HIGH_UNMAPPED_FRAC = 0.05
_NEGATED_RE = re.compile(r"\b(?:non[- ]?(?:cancer\w*|tumou?r\w*|ibd|mucosal)|tumou?r[- ]?free|cancer[- ]?free|(?:hiv|hpv|hbv|ebv|kshv|htlv)[- ]?(?:neg(?:ative)?|uninfected))\b", re.I)
_MUCOSAL_RE = re.compile(r"\b(?:saliva|buccal|oral|colon|gastric|mucosal|ibd|cf|cystic fibrosis|lung|chlamydia|salmonella|mycobacterium|rickettsia|pylori)\b", re.I)
_TUMOR_RE = re.compile(r"\b(?:tumou?r\w*|cancer\w*|carcinoma|leuka?emia|lymphoma|glioma|sarcoma|melanoma)\b", re.I)
_VIRUS_RE = re.compile(r"\b(?:hpv|hbv|ebv|kshv|htlv|hiv)(?:[- ]?(?:pos(?:itive)?|\d+[a-z]?))?\b", re.I)


def is_prunable(cram_path, sample_meta=None, has_roi_hit=False, sentinel_done=False, denovo_done=False):
    """Returns `(can_prune: bool, reason: str)` for one `.wra.cram` archive."""
    meta = sample_meta or {}
    grp = str(meta.get("sample_group") or "")
    blob = _NEGATED_RE.sub(" ", " ".join(str(meta.get(k) or "") for k in ("tissue", "tissue_context", "disease", "sample_title", "description")))
    if _MUCOSAL_RE.search(blob):
        return False, "protected_mucosal_or_infection"
    if grp in ("primary_tumor", "primary_solid") or _TUMOR_RE.search(blob):
        return False, "protected_tumor_or_solid"
    if meta.get("virus_positive") or _VIRUS_RE.search(blob):
        return False, "protected_virus_positive"
    if has_roi_hit:
        return False, "protected_roi_hit"

    sidecar = Path(str(cram_path).removesuffix(".wra.cram") + ".wra.json")
    if sidecar.exists():
        try:
            sc = json.loads(sidecar.read_text(encoding="utf-8"))
            if not isinstance(sc, dict):
                return False, "protected_unreadable_sidecar"
            flt = sc.get("filter") if isinstance(sc.get("filter"), dict) else sc
            total = max(1, int(flt.get("total_pairs", 0) or 0))
            unmapped = int((flt.get("reasons") or {}).get("unmapped", 0) or 0)
            if unmapped / total >= HIGH_UNMAPPED_FRAC and not (sentinel_done and denovo_done):
                return False, "protected_unscreened_high_unmapped"
        except (OSError, ValueError):
            return False, "protected_unreadable_sidecar"

    if not (sentinel_done and denovo_done):
        return False, "waiting_for_sentinel_and_denovo_sidecars"
    if grp != "primary_blood":
        return False, "protected_non_blood_group"
    return True, "prunable_hit_free_blood_post_screen"


def scan_archive(archive_dir, metadata=None, roi_samples=(), sentinel_dir=None, denovo_dir=None):
    adir = Path(archive_dir)
    meta_map = metadata or {}
    roi_set = set(roi_samples)
    plan = []
    for cram in sorted(adir.glob("*.wra.cram")):
        sample = cram.name[:-len(".wra.cram")]
        s_done = bool(sentinel_dir and ((Path(sentinel_dir) / sample / "sentinel.json").exists() or (Path(sentinel_dir) / f"{sample}.sentinel.json").exists()))
        d_done = bool(denovo_dir and ((Path(denovo_dir) / sample / "denovo.json").exists() or (Path(denovo_dir) / f"{sample}.denovo.json").exists()))
        can, reason = is_prunable(cram, meta_map.get(sample), sample in roi_set, s_done, d_done)
        plan.append({
            "sample": sample,
            "path": str(cram),
            "bytes": cram.stat().st_size,
            "prunable": can,
            "reason": reason,
        })
    return plan


def main(argv=None):
    parser = argparse.ArgumentParser(prog="prune_archive")
    parser.add_argument("archive_dir")
    parser.add_argument("--metadata", default="")
    parser.add_argument("--roi-samples", default="", help="JSON list of sample names with ROI hits")
    parser.add_argument("--sentinel-dir", default="")
    parser.add_argument("--denovo-dir", default="")
    parser.add_argument("--apply", action="store_true", help="actually delete eligible files (default is dry-run)")
    args = parser.parse_args(argv)

    meta = json.loads(Path(args.metadata).read_text(encoding="utf-8")) if args.metadata else {}
    roi = json.loads(Path(args.roi_samples).read_text(encoding="utf-8")) if args.roi_samples else []
    plan = scan_archive(args.archive_dir, meta, roi, args.sentinel_dir or None, args.denovo_dir or None)
    prunable = [p for p in plan if p["prunable"]]
    reclaim_gb = sum(p["bytes"] for p in prunable) / 1e9
    if args.apply:
        for item in prunable:
            # Profile B: remove only .wra.cram/.crai; keep .wra.json sidecars and .wra.depth.gz tracks.
            p = Path(item["path"])
            p.unlink(missing_ok=True)
            Path(str(p) + ".crai").unlink(missing_ok=True)
    print(json.dumps({
        "applied": bool(args.apply),
        "total_archives": len(plan),
        "prunable": len(prunable),
        "reclaim_gb": round(reclaim_gb, 2),
        "items": plan,
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
