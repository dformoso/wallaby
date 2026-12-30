"""Track repeated failed samples in status.json and swap exhausted non-protected bulk runs from a reserve queue.

    python3.14 tools/replace_failed_lgt.py --dataset lgt_ageing --reserve-dir datasets/queue_lgt_phase2
"""
import argparse
import json
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

PROTECTED_MODALITIES = frozenset({"clonal", "hifi", "ont"})
PROTECTED_MARKERS = (
    "[baseline]",
    "baseline",
    "positive control",
    "control_cell_line",
    "control_primary",
    "hela",
    "hiv-1",
    "piggybac",
    "wave 0",
    "prjna170908",
    "prjeb40560",
    "prjna262673",
    "prjna311441",
    "prjna512437",
    "prjna548870",
    "prjna649989",
)
RUN_BLOCK_RE = re.compile(r"(?ms)^\[\[runs\]\].*?(?=^\[\[runs\]\]|\Z)")
RUN_HEADER_RE = re.compile(r"(?m)^\[\[runs\]\]")
ACCESSION_RE = re.compile(r'(?m)^accession\s*=\s*"([^"]+)"')
MODALITY_RE = re.compile(r'(?m)^modality\s*=\s*"([^"]+)"')
RESERVE_EXCLUDED_STUDIES = frozenset({"PRJNA1058953"})
_RESERVE_NORMAL_STRIP_RE = re.compile(
    r"\b(?:non[- ]?cancer(?:ous)?|non[- ]?tumou?r|paracancer(?:ous)?|tumor[- ]?free|cancer[- ]?free|"
    r"adjacent\s+normal|matched\s+normal|benign)\b",
    re.I,
)
_RESERVE_TUMOR_RE = re.compile(
    r"\b(?:tumou?r\w*|cancer\w*|\w*carcinoma|\w*leuka?emia|\w*lymphoma|\w*melanoma|\w*myeloma|"
    r"\w*glioma|glioblastoma|\w*sarcoma|neoplasm|malignant|metasta\w*|hcc(?:_|\b)|pdac|crc|aml|cll|mds|nsclc)\b",
    re.I,
)
_RESERVE_NONBULK_RE = re.compile(
    r"\b(?:lcl|lymphoblast\w*|cell\s+line|ffpe|formalin|paraffin|dna\s+mix|seqc2|wga|mda|pta|malbac|"
    r"single[- ]?(?:cell|neuron)|culture[ds]?|passaged|mesenchymal\s+(?:stromal|stem\s+cell\w*)|msc|fibroblast\w*|"
    r"ipsc|organoid|colon(?:y|ies)|pbsc|apheresis|chemo(?:therapy)?|post[-_ ]?chemo)\b",
    re.I,
)
_RESERVE_STUDY_EXCLUDE_RE = re.compile(
    r"\b(?:wga|mda|pta|malbac|single[- ]?(?:cell|neuron)|cultured|cell\s+line|"
    r"progeria|cockayne|werner|hutchinson|premature\s+aging|ipsc)\b",
    re.I,
)


def atomic_write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(text, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def parse_toml_runs(text):
    """Split a dataset TOML into (header_text, [run_block_texts]) preserving comments and formatting."""
    match = RUN_HEADER_RE.search(text)
    if not match:
        return text, []
    header = text[:match.start()]
    blocks = [block.rstrip() + "\n" for block in RUN_BLOCK_RE.findall(text[match.start():])]
    return header, blocks


def format_toml_runs(header, blocks):
    """Reassemble a dataset TOML from (header_text, [run_block_texts])."""
    if not blocks:
        return (header.rstrip() + "\n") if header.strip() else ""
    prefix = (header.rstrip() + "\n\n") if header.strip() else header
    return prefix + "\n".join(block.rstrip() + "\n" for block in blocks)


def block_accession(block):
    match = ACCESSION_RE.search(block)
    return match.group(1) if match else ""


def block_modality(block):
    match = MODALITY_RE.search(block)
    return match.group(1).strip().lower() if match else ""


def is_protected_block(block):
    if block_modality(block) in PROTECTED_MODALITIES:
        return True
    lower = block.lower()
    return any(marker in lower for marker in PROTECTED_MARKERS)


def load_json(path, default):
    path = Path(path)
    if not path.exists():
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def process_failed(dataset, repo_root, reserve_dir=None, max_fails=2, dry_run=False):
    repo_root = Path(repo_root)
    master_path = repo_root / "datasets" / f"{dataset}.toml"
    status_path = repo_root / "outputs" / dataset / "out" / "status.json"
    queue_state = repo_root / "outputs" / "queue"
    counts_path = queue_state / f"{dataset}_failed_counts.json"
    replaced_path = queue_state / f"{dataset}_replaced.json"

    status_doc = load_json(status_path, {})
    samples = status_doc.get("samples", {}) if isinstance(status_doc, dict) else {}
    if not isinstance(samples, dict):
        samples = {}

    status_time = status_doc.get("time") if isinstance(status_doc, dict) else None
    raw_counts = load_json(counts_path, {})
    if not isinstance(raw_counts, dict):
        raw_counts = {}
    prev_status_time = raw_counts.get("_status_time")
    failed_counts = {str(k): int(v) for k, v in raw_counts.items() if not str(k).startswith("_")}
    stale_status = (status_time is not None and prev_status_time is not None and status_time == prev_status_time)

    replaced_log = load_json(replaced_path, [])
    if not isinstance(replaced_log, list):
        replaced_log = []

    failed_names = []
    for name, info in samples.items():
        if not isinstance(info, dict):
            continue
        stage = info.get("stage")
        if stage == "done":
            failed_counts.pop(name, None)
        elif stage == "failed":
            if not stale_status:
                failed_counts[name] = failed_counts.get(name, 0) + 1
            else:
                failed_counts.setdefault(name, 1)
            failed_names.append(name)

    master_text = master_path.read_text(encoding="utf-8") if master_path.exists() else ""
    master_header, master_blocks = parse_toml_runs(master_text)
    block_by_acc = {}
    for idx, block in enumerate(master_blocks):
        acc = block_accession(block)
        if acc:
            block_by_acc[acc] = (idx, block)

    used_accessions = set(block_by_acc)
    for name, info in samples.items():
        if isinstance(info, dict) and info.get("stage") in ("done", "failed"):
            used_accessions.add(name)
    for rec in replaced_log:
        if isinstance(rec, dict):
            if rec.get("old_accession"):
                used_accessions.add(rec["old_accession"])
            if rec.get("new_accession"):
                used_accessions.add(rec["new_accession"])
    # Exclude every accession already queued in datasets/queue_lgt/*.toml (prevents duplicate swaps)
    queue_dir = repo_root / "datasets" / "queue_lgt"
    if queue_dir.is_dir():
        for qfp in sorted(queue_dir.glob("*.toml")):
            _, qblocks = parse_toml_runs(qfp.read_text(encoding="utf-8"))
            for qb in qblocks:
                qacc = block_accession(qb)
                if qacc:
                    used_accessions.add(qacc)

    meta_path = repo_root / "datasets" / "sample_metadata.json"
    sample_meta = load_json(meta_path, None) if meta_path.exists() else None
    if not isinstance(sample_meta, dict):
        sample_meta = None

    def _has_age(m):
        if m.get("donor_age_years") is not None:
            return True
        raw = str(m.get("donor_age") or "").strip()
        return bool(re.search(r"\d", raw))

    def _reserve_meta_ok(acc):
        if sample_meta is None:
            return True
        m = sample_meta.get(acc)
        if not isinstance(m, dict):
            return False
        if not _has_age(m):
            return False
        if str(m.get("study") or "").strip() in RESERVE_EXCLUDED_STUDIES:
            return False
        if str(m.get("cell_line") or "").strip():
            return False
        mod = str(m.get("modality") or "").strip().lower()
        if mod not in ("", "bulk"):
            return False
        if m.get("wga") or m.get("is_tumor"):
            return False
        if str(m.get("disease_arm") or "").strip().lower() == "post_chemo":
            return False
        sg = str(m.get("sample_group") or "").strip().lower()
        if sg.startswith("control") or sg == "primary_tumor":
            return False
        sample_fields = " ".join(
            str(m.get(k) or "") for k in ("tissue", "disease", "sample_title", "cell_type", "treatment")
        )
        desc = str(m.get("description") or "")
        if _RESERVE_NONBULK_RE.search(f"{sample_fields} {desc}"):
            return False
        cleaned_sample = _RESERVE_NORMAL_STRIP_RE.sub(" ", sample_fields)
        if _RESERVE_TUMOR_RE.search(cleaned_sample):
            return False
        if re.search(r"\bprimary\s+tumou?r\b", desc, re.I):
            return False
        if _RESERVE_STUDY_EXCLUDE_RE.search(f"{m.get('study_title') or ''} {desc}"):
            return False
        return True

    reserve_files = []
    if reserve_dir is not None:
        rpath = Path(reserve_dir)
        if not rpath.is_absolute():
            rpath = repo_root / rpath
        if rpath.exists() and rpath.is_dir():
            for fp in sorted(rpath.glob("*.toml")):
                if "evicted" in fp.name.lower():
                    continue
                rh, rb = parse_toml_runs(fp.read_text(encoding="utf-8"))
                reserve_files.append({"path": fp, "header": rh, "blocks": rb, "dirty": False})

    def pop_reserve_bulk():
        for entry in reserve_files:
            for r_idx, r_block in enumerate(entry["blocks"]):
                acc = block_accession(r_block)
                if not acc or acc in used_accessions:
                    continue
                if block_modality(r_block) not in ("", "bulk"):
                    continue
                if not _reserve_meta_ok(acc):
                    continue
                entry["blocks"].pop(r_idx)
                entry["dirty"] = True
                return acc, r_block, entry["path"].name
        return None, None, None

    protected_retry = []
    pending_retry = []
    replaced = []
    unreplaced = []
    remove_accs = set()
    append_blocks = []
    now_iso = datetime.now(timezone.utc).isoformat(timespec="seconds")

    for name in sorted(failed_names):
        entry = block_by_acc.get(name)
        count = failed_counts.get(name, 1)
        if entry is None:
            if count < max_fails:
                pending_retry.append(name)
            else:
                unreplaced.append(name)
            continue
        _, block = entry
        if is_protected_block(block):
            protected_retry.append(name)
            continue
        if count < max_fails:
            pending_retry.append(name)
            continue
        new_acc, new_block, reserve_name = pop_reserve_bulk()
        if new_acc is None:
            unreplaced.append(name)
            continue
        remove_accs.add(name)
        append_blocks.append(new_block)
        used_accessions.add(name)
        used_accessions.add(new_acc)
        failed_counts.pop(name, None)
        reason = str(samples.get(name, {}).get("message", ""))[:240]
        rec = {
            "old_accession": name,
            "new_accession": new_acc,
            "reserve_file": reserve_name,
            "fail_count": count,
            "reason": reason,
            "timestamp": now_iso,
        }
        replaced_log.append(rec)
        replaced.append(rec)

    if not dry_run:
        if remove_accs or append_blocks:
            kept_blocks = [b for b in master_blocks if block_accession(b) not in remove_accs]
            kept_blocks.extend(append_blocks)
            atomic_write(master_path, format_toml_runs(master_header, kept_blocks))
            for entry in reserve_files:
                if entry["dirty"]:
                    atomic_write(entry["path"], format_toml_runs(entry["header"], entry["blocks"]))
            atomic_write(replaced_path, json.dumps(replaced_log, indent=2) + "\n")
            plan_path = repo_root / "datasets" / f"{dataset}_plan.json"
            if plan_path.exists() and replaced:
                plan_rows = load_json(plan_path, None)
                if isinstance(plan_rows, list):
                    swap_map = {rec["old_accession"]: rec["new_accession"] for rec in replaced}
                    changed_plan = False
                    for i, prow in enumerate(plan_rows):
                        if not isinstance(prow, dict):
                            continue
                        pname = prow.get("name") or prow.get("accession")
                        if pname in swap_map:
                            new_acc = swap_map[pname]
                            meta_row = dict((sample_meta or {}).get(new_acc) or {})
                            updated = {
                                **meta_row,
                                "order": prow.get("order", i + 1),
                                "wave": prow.get("wave", ""),
                                "name": new_acc,
                                "accession": new_acc,
                                "modality": meta_row.get("modality") or "bulk",
                            }
                            plan_rows[i] = {k: v for k, v in updated.items() if v not in (None, "")}
                            changed_plan = True
                    if changed_plan:
                        atomic_write(plan_path, json.dumps(plan_rows, indent=2) + "\n")
        out_counts = dict(failed_counts)
        if status_time is not None:
            out_counts["_status_time"] = status_time
        atomic_write(counts_path, json.dumps(out_counts, indent=2, sort_keys=True) + "\n")

    summary = {
        "dataset": dataset,
        "failed": sorted(failed_names),
        "protected_retry": protected_retry,
        "pending_retry": pending_retry,
        "replaced": replaced,
        "unreplaced": unreplaced,
        "stale_status": stale_status,
        "needs_retry": bool(protected_retry or pending_retry or replaced),
    }
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--reserve-dir", default=None)
    parser.add_argument("--max-fails", type=int, default=2)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--repo-root", default=str(Path(__file__).resolve().parent.parent))
    args = parser.parse_args(argv)
    summary = process_failed(
        dataset=args.dataset,
        repo_root=args.repo_root,
        reserve_dir=args.reserve_dir,
        max_fails=max(1, args.max_fails),
        dry_run=args.dry_run,
    )
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
