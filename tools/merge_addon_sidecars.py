"""Merges per-sample addon sidecars into rerank-ready JSON files for `wallaby rerank`.

Scans:
  * `<out-root>/addons/*/sentinel.json` -> `<out-root>/addons/merged_sentinel.json`
  * `<out-root>/addons/*/denovo.json` (+ optional `mmseqs.tsv`) -> writes `denovo.classified.json`
    and promotes ONLY non-human foreign MMseqs2 hits (`top_hit` not starting with `HUMAN_SELF|`)
  * `<out-root>/addons/*/rescan_v4.json` -> all loci added into `merged_extra_loci.json`
  * `<longread-root>/*/longread.json` -> `<out-root>/addons/merged_longread.json` (`by_transfer`)
"""
import argparse
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from wallaby import denovo  # noqa: E402


def _write_json_atomic(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def _read_json_safe(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        print(f"merge_addon_sidecars: skipping unreadable/corrupt {path}: {exc}", file=sys.stderr)
        return None


def _refresh_site_quality(sites):
    """Re-evaluates low-complexity and per-flank N-fraction gates so cached denovo.json files pick up upgrades."""
    for site in sites:
        merged = site.get("merged_contig") or ""
        left = site.get("left_contig") or ""
        right = site.get("right_contig") or ""
        flank_parts = [merged] if merged else [c for c in (left, right) if c]
        non_n_ok = bool(flank_parts) and all(denovo._non_n_frac(c) >= 0.80 for c in flank_parts)
        probe = merged or (f"{left}N{right}" if left and right else left or right)
        low_comp = denovo._is_low_complexity(probe) if probe else True
        site["low_complexity"] = low_comp
        if low_comp or not non_n_ok:
            site["consensus_ok"] = False
            site["supported_contig"] = False


def merge_sidecars(out_root: Path, longread_root: Path | None = None):
    addons_dir = out_root / "addons"
    addons_dir.mkdir(parents=True, exist_ok=True)

    merged_sentinel = {}
    extra_loci = []
    denovo_total_sites = 0
    denovo_foreign_loci = 0
    rescan_v4_loci = 0

    for sdir in sorted(p for p in addons_dir.iterdir() if p.is_dir()):
        sample = sdir.name
        sent_fp = sdir / "sentinel.json"
        if sent_fp.exists():
            data = _read_json_safe(sent_fp)
            if isinstance(data, dict):
                merged_sentinel.update(data)

        dn_fp = sdir / "denovo.json"
        if dn_fp.exists():
            dn = _read_json_safe(dn_fp)
            if isinstance(dn, dict):
                sites = dn.get("sites") or []
                denovo_total_sites += len(sites)
                _refresh_site_quality(sites)
                tsv_fp = sdir / "mmseqs.tsv"
                if tsv_fp.exists() and tsv_fp.stat().st_size > 0:
                    hits = denovo.parse_mmseqs_tsv(tsv_fp)
                    denovo.attach_external_hits(sites, hits)
                dn_class = {**dn, "sites": sites, "loci": denovo.sites_to_loci(sample, sites)}
                _write_json_atomic(sdir / "denovo.classified.json", dn_class)
                for loc in dn_class["loci"]:
                    asm = loc.get("assembly") or {}
                    if not asm.get("consensus_ok"):
                        continue
                    cls_status = (asm.get("classification") or {}).get("status")
                    if cls_status != "known_match":
                        continue
                    viruses = loc.get("viruses") or {}
                    foreign = {k: v for k, v in viruses.items() if k and k != "assembled_unknown" and not str(k).startswith("HUMAN_SELF|")}
                    if foreign:
                        loc["viruses"] = foreign
                        extra_loci.append(loc)
                        denovo_foreign_loci += 1

        rs_fp = sdir / "rescan_v4.json"
        if rs_fp.exists():
            rs = _read_json_safe(rs_fp)
            if isinstance(rs, dict):
                for loc in rs.get("loci") or []:
                    extra_loci.append(loc)
                    rescan_v4_loci += 1

    merged_longread = {}
    longread_summaries = {}
    longread_calls = 0
    standalone_lr_loci = 0
    live_stages = {}
    live_res_fp = out_root / "out" / "results.json"
    if live_res_fp.exists():
        live_doc = _read_json_safe(live_res_fp)
        if isinstance(live_doc, dict):
            live_stages = {
                s["name"]: s.get("stage")
                for s in (live_doc.get("samples") or [])
                if isinstance(s, dict) and s.get("name")
            }
    lr_sources = []
    # Collect native unified-queue longread.json under <out-root>/addons/<sample>/ AND legacy <longread-root>/<sample>/
    seen_lr_samples = set()
    for sdir in sorted(p for p in addons_dir.iterdir() if p.is_dir()):
        lr_fp = sdir / "longread.json"
        if lr_fp.exists():
            lr_sources.append((sdir.name, lr_fp))
            seen_lr_samples.add(sdir.name)
    if longread_root and longread_root.exists():
        for ldir in sorted(p for p in longread_root.iterdir() if p.is_dir() and not p.name.startswith("_")):
            lr_fp = ldir / "longread.json"
            if lr_fp.exists() and ldir.name not in seen_lr_samples:
                lr_sources.append((ldir.name, lr_fp))
                seen_lr_samples.add(ldir.name)
    for sample_name, lr_fp in lr_sources:
        if sample_name in live_stages and live_stages[sample_name] not in ("done", "queued", None):
            continue
        lr = _read_json_safe(lr_fp)
        if not isinstance(lr, dict):
            continue
        calls = lr.get("calls") or []
        longread_calls += len(calls)
        by_t = lr.get("by_transfer") or {}
        if isinstance(by_t, dict):
            lr_name = lr.get("sample") or sample_name
            # Older longread.json files filled by_transfer before MMseqs2 classification: when the calls were
            # classified, keep only foreign (non-HUMAN_SELF|) hits and remember each one's target donor.
            classified = any(isinstance(c, dict) and "classification" in c for c in calls)
            tgt_by_key = {}
            for c in calls:
                if isinstance(c, dict) and isinstance(c.get("classification"), dict) and c.get("chr") is not None:
                    tgt_by_key[f"{c['chr']}:{c.get('pos')}"] = str(c["classification"].get("target") or "")
            for key, val in by_t.items():
                entries = val if isinstance(val, list) else [val]
                for e in entries:
                    if not isinstance(e, dict):
                        continue
                    tgt = e.get("target") or tgt_by_key.get(key) or ""
                    if classified and (not tgt or tgt.startswith("HUMAN_SELF|")):
                        continue
                    merged_longread.setdefault(key, []).append(
                        {**e, "lr_sample": e.get("lr_sample") or lr_name, **({"target": tgt} if tgt else {})}
                    )
        for loc in lr.get("standalone_loci") or []:
            extra_loci.append(loc)
            standalone_lr_loci += 1
        if isinstance(lr.get("summary"), dict):
            longread_summaries[lr.get("sample") or sample_name] = lr["summary"]

    _write_json_atomic(addons_dir / "merged_sentinel.json", merged_sentinel)
    _write_json_atomic(addons_dir / "merged_extra_loci.json", {"loci": extra_loci})
    _write_json_atomic(addons_dir / "merged_longread.json", {"by_transfer": merged_longread, "sample_summaries": longread_summaries})

    return {
        "samples_sentinel": len(merged_sentinel),
        "denovo_total_sites": denovo_total_sites,
        "denovo_foreign_loci": denovo_foreign_loci,
        "rescan_v4_loci": rescan_v4_loci,
        "longread_calls": longread_calls,
        "standalone_lr_loci": standalone_lr_loci,
        "longread_transfer_keys": len(merged_longread),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="merge_addon_sidecars")
    parser.add_argument("--out-root", default="outputs/lgt_ageing")
    parser.add_argument("--longread-root", default="outputs/lgt_longread")
    args = parser.parse_args(argv)
    summary = merge_sidecars(ROOT / args.out_root, ROOT / args.longread_root)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
