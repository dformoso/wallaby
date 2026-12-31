"""Re-call completed long-read samples from archived `.roi.bam` files against rebuilt `wallaby_nt_v2`.

Preserves exact whole-genome `summary` fields (`n_q20_reads`, `total_q20_bp`, `n_eff_lr`,
`span_geometry_factor`, `mean_q20_read_len`, `human_te_somatic_k`, `germline_mei_hits`, etc.)
while replacing `standalone_loci`, `by_transfer`, `regions`, `loci`, `totals`, `donor_pairs`,
and normalizing `profile["longread"]` to a list inside both `/work/samples/<ds>/<sample>/result/`
and `outputs/<ds>/addons/<sample>/longread.json`.
"""
import argparse
import json
import os
import sys
from pathlib import Path

from wallaby import longread


def _atomic_write_json(path, payload, indent=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    text = json.dumps(payload, indent=indent) + "\n"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def recall_sample(sample, platform, dataset, archive_dir, work_dir, addons_dir, mmseqs_db, threads=8):
    roi_bam = Path(archive_dir) / "longread_roi" / f"{sample}.roi.bam"
    res_dir = Path(work_dir) / "samples" / dataset / sample / "result"
    done_p = res_dir / "done.json"
    res_lr_p = res_dir / "longread.json"
    addon_lr_p = Path(addons_dir) / sample / "longread.json"

    if not done_p.exists():
        raise FileNotFoundError(f"Missing cache file: {done_p}")
    done_doc = json.loads(done_p.read_text(encoding="utf-8"))
    result = done_doc.get("result") or {}
    old_summary = dict(result.get("longread_summary") or {})
    if not old_summary and addon_lr_p.exists():
        old_summary = dict((json.loads(addon_lr_p.read_text(encoding="utf-8"))).get("summary") or {})

    if roi_bam.exists():
        out = longread.call_insertions_from_bam(
            roi_bam,
            platform=platform,
            sample=sample,
            mmseqs_db=str(mmseqs_db),
            threads=threads,
        )
        loci = list(out.get("standalone_loci") or ())
        by_transfer = dict(out.get("by_transfer") or {})
        regions = list(out.get("regions") or ())
        calls = list(out.get("calls") or ())
    else:
        print(f"  {sample}: no ROI BAM at {roi_bam}; clearing standalone_loci/by_transfer", file=sys.stderr, flush=True)
        loci = []
        by_transfer = {}
        regions = []
        calls = []

    n_loci = len(loci)
    old_prof = (result.get("profile") or {}).get("longread")
    if isinstance(old_prof, dict):
        elapsed = old_prof.get("seconds", 0.0)
        n_calls_orig = old_prof.get("n_calls", len(calls))
        prof_list = [{"name": f"minimap2 ({platform})", "seconds": elapsed, "n_calls": n_calls_orig}]
    elif isinstance(old_prof, list):
        prof_list = old_prof
    else:
        prof_list = [{"name": f"minimap2 ({platform})", "seconds": 0.0, "n_calls": len(calls)}]

    # Keep whole-genome sequencing totals & human TE stats; reset neg_ctrl_k since standalone_loci are refreshed.
    new_summary = dict(old_summary)
    new_summary["platform"] = platform
    new_summary["neg_ctrl_k"] = 0

    result["loci"] = loci
    result["totals"] = {
        "pairs": n_loci,
        "crossing": n_loci,
        "split": n_loci,
        "passing": n_loci,
        "alone": 0,
    }
    result["donor_pairs"] = sum(int(loc.get("fragments") or 0) for loc in loci)
    result["profile"] = {"longread": prof_list}
    result["longread_summary"] = new_summary
    result["longread_by_transfer"] = by_transfer
    result["longread_calls"] = calls
    done_doc["result"] = result

    sidecar = {
        "sample": sample,
        "calls": calls,
        "by_transfer": by_transfer,
        "regions": regions,
        "standalone_loci": loci,
        "summary": new_summary,
    }
    _atomic_write_json(done_p, done_doc)
    _atomic_write_json(res_lr_p, sidecar, indent=2)
    _atomic_write_json(addon_lr_p, sidecar, indent=2)
    return {
        "sample": sample,
        "platform": platform,
        "roi_exists": roi_bam.exists(),
        "roi_calls": len(calls),
        "standalone_loci": n_loci,
        "by_transfer": len(by_transfer),
        "survivors": [
            {"chr": loc["chr"], "start": loc["start"], "viruses": loc["viruses"], "n_sp": loc["fragments"]}
            for loc in loci
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(prog="recall_lr_roi")
    ap.add_argument("--dataset", default="lgt_ageing")
    ap.add_argument("--archive-dir", default="/archive")
    ap.add_argument("--work-dir", default="/work")
    ap.add_argument("--addons-dir", default="/wallaby/outputs/lgt_ageing/addons")
    ap.add_argument("--mmseqs-db", default="/wallaby/data/mmseqs2_db/wallaby_nt_v2")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("samples", nargs="+", help="Pairs of SAMPLE:PLATFORM (e.g. SRR24181843:ont)")
    args = ap.parse_args(argv)
    results = []
    for spec in args.samples:
        sample, platform = spec.split(":", 1)
        info = recall_sample(
            sample.strip(), platform.strip().lower(),
            dataset=args.dataset, archive_dir=args.archive_dir,
            work_dir=args.work_dir, addons_dir=args.addons_dir,
            mmseqs_db=args.mmseqs_db, threads=args.threads,
        )
        print(json.dumps(info), flush=True)
        results.append(info)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
