"""Conclusive statistical evaluation for whether lateral gene transfer accelerates human ageing.

Standard library only (runs identically inside Docker and on host python3.14).
Computes the canonical `results["ageing"]` block (`schema_version: 2`, backward-compatible with v1):
  * Dual-question verdict:
      - Question A (Accumulation): `qa_status` (`gathering_power | rising | flat_bounded`)
      - Question B (Ageing impact): `qb_status` (`gathering_power | ruled_out_driver | ruled_out_minor | plausible_test_selection`)
      - Legacy `status` (`gathering_power | supported | ruled_out_driver | ruled_out_minor`) preserved
  * Strict numerator-denominator lock: `foreign_k` and `N_eff,70` / `N_eff,60+` count ONLY the
    exact same `n_eff > 0` aged primary samples (Tier 1-2 non-viral biological calls, excluding
    `control_*`, `lab_tool_risk`, `numt_paralog`, and exact-base joins shared across >=2 unrelated
    biological donors/studies). Bulk WGS goes strictly to `bulk_lane`.
  * True biological donor clustering (e.g., `PRJNA1206464` 160 HSC colonies -> 6 real donors;
    `PRJNA948890` 6 liver runs -> 3 real donors; never pseudoreplicating colony BioSamples).
  * Question A1: Within-stratum `(study, tissue, modality, prep, sequencer, arm)` Exact Stratified
    Poisson Linear-Trend Score Test on `(k_foreign - k_negctrl)` with exact donor-level permutation
    within strata (`k=0` strata naturally contribute 0 score & 0 variance; zero IVW divide-by-zero),
    paired with exposure-weighted additive slope `beta / 10 yr`.
  * Question A3: Exact single-cell Poisson 95% upper bound (Garwood / background-adjusted Zech)
    reported BOTH for Full-lifespan (`n_eff_70`, `ub95_70*`) AND Elderly-only (`age >= 60`:
    `n_eff_60plus`, `ub95_60plus*`, zero linearity assumption across age), cleanly split across
    Clonal (dividing, all mechanisms) vs HiFi (incl. non-dividing/senescent, canonical TSD+ends
    <=5 kb) vs ONT (`0.0` single-mol credit until duplex BAMs / calibrated simplex calling exist).
  * Question A4: Stratified Young (<35) vs Old (>=65) exact conditional binomial rate ratio
    (`mh_rr`, `mh_p`) when `k >= 3`.
  * Question B1/B2/B3: Parametric cell-loss sensitivity (`x1.18` at 15% / `x2.0` at 50%) against
    cell-autonomous (`0.10/cell`) and paracrine/SASP (`0.01/cell`) bars; real GENCODE v50 base-pair
    fractions + gnomAD v4.1 constrained gene set (`LOEUF <= 0.35` or `pLI >= 0.90`, 3,140 HGNC
    symbols) with within-exon essential-vs-nonessential OR & young-vs-old shift (excluding 26 CH
    cancer drivers); dedicated `bulk_lane` for aged bulk WGS runs.
  * Visual payload fields: `funnel` (`[total, tier12, nonviral_bio, sc_aged, de_novo_k]`) and
    `study_coverage` (planned + done study age-span summary using true biological donor counts).
"""
import itertools
import math
import random
import re
from collections import Counter, defaultdict

from .clonality import _log_comb, binomial_two_sided_p
from .loeuf_genes import (
    GENCODE_V50_BP,
    GENCODE_V50_FRACS,
    LOEUF_CONSTRAINED_COUNT,
    WITHIN_EXON_ESSENTIAL_FRAC,
    is_constrained_gene,
)

SCHEMA_VERSION = 2
THRESH_DRIVER = 0.10
THRESH_MINOR = 0.01
P_LETHAL_DEFAULT = 0.15
MIN_LOCUS_HITS = 30
HIFI_SPAN_FALLBACK_NEFF = 6.6  # ~10.2 raw diploid cells * ~0.65 spanning geometry (1-5 kb inserts on 12-15 kb HiFi)

CANONICAL_KINDS = ("foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "virus", "human_te_control", "negative_control")
NONVIRAL_FOREIGN_KINDS = ("foreign_euk_te", "bacterial_mge", "euk_microbe_diet")
MECH_ROWS = ("canonical_te", "break_capture", "chimera_artifact", "human_paralog", "unresolved")

CH_DRIVER_GENES = frozenset({
    "DNMT3A", "TET2", "ASXL1", "PPM1D", "TP53", "JAK2", "SF3B1", "SRSF2",
    "U2AF1", "IDH1", "IDH2", "GNB1", "CBL", "NRAS", "KRAS", "BCOR", "BCORL1",
    "STAG2", "RUNX1", "EZH2", "CEBPA", "PHF6", "RAD21", "SMC1A", "SMC3", "STAT3",
})

BENCHMARKS = [
    {"key": "snv_70", "label": "Somatic SNVs / cell (age 70)", "value": 2000.0},
    {"key": "indel_70", "label": "Somatic indels / cell (age 70)", "value": 200.0},
    {"key": "sv_70", "label": "Somatic SVs / cell (age 70)", "value": 1.5},
    {"key": "human_l1_70", "label": "Endogenous LINE-1 / cell (age 70)", "value": 0.2},
    {"key": "thresh_driver", "label": "Cell-autonomous ageing-driver bar (10% of cells)", "value": THRESH_DRIVER},
    {"key": "thresh_minor", "label": "Paracrine / SASP co-factor bar (1% of cells)", "value": THRESH_MINOR},
]

SURVIVORSHIP_CAVEAT = (
    "Splits dividing clonal colonies (all integration mechanisms, dividing cells only) from primary-tissue "
    "PacBio HiFi long reads (captures non-dividing & senescent cells for canonical TSD+ends inserts <=5 kb; "
    "ONT receives 0 single-molecule credit until duplex BAMs exist). Parametric cell-loss multipliers "
    "(x1.18 at 15% / x2.0 at 50%) bound pre-sampling cell death; DNA sequencing alone cannot rule out ~100% instant lysis."
)

CAUSAL_BOUNDARY = (
    "Tests quantitative sufficiency against cell-autonomous (0.10/cell) and paracrine/SASP (0.01/cell) ageing bars "
    "with x1.18 (15%) / x2.0 (50%) cell-loss sensitivity; cross-sectional DNA alone cannot rule out ~100% instant cell lysis."
)

MODALITY_SCOPES = {
    "clonal": "Dividing cells · all integration mechanisms",
    "hifi": "Incl. non-dividing & senescent cells · canonical TSD+ends <=5 kb",
    "ont": "0 single-molecule credit until duplex BAMs / calibrated simplex",
    "bulk": "Expanded clones (>=15% VAF) in Bulk Clonal-Sweep lane · 0 single-cell credit",
}

_MT_DONOR_RE = re.compile(r"(?:_mt\b|\bmitochondri)", re.IGNORECASE)
NUMT_GENE_RE = re.compile(r"^MT(?:ND[1-6]L?|CO[1-3]|ATP[68]|CYB|RNR[12]|T[A-Z]\d?)P\d+$", re.IGNORECASE)
_KPGP_RE = re.compile(r"\b(KPGP-\d+)\b", re.IGNORECASE)
_HHO_RE = re.compile(r"\b(?:PHH|HHO)\s*,\s*([^,]+)", re.IGNORECASE)
_PATIENT_RE = re.compile(r"\b(Patient\s*\d+)\b", re.IGNORECASE)
_ID_PREFIX_RE = re.compile(r"^(ID\d+|7669)-", re.IGNORECASE)
_PD_DONOR_RE = re.compile(r"\bPD\s+donor\s*-?\s*(\d+)\b", re.IGNORECASE)
_CTRL_DONOR_RE = re.compile(r"\b(CTRL-\d+)\b", re.IGNORECASE)


DONOR_PREFIXES = ("V5|", "VIRAL|", "DFAM_EUK|", "V3|", "V4ADDON|")
_ADDON_PREFIXES = DONOR_PREFIXES


def strip_donor_prefix(name):
    """Strips a leading MMseqs2/add-on kingdom prefix (e.g. `V5|`, `VIRAL|`, `DFAM_EUK|`)."""
    s = str(name or "")
    for pfx in DONOR_PREFIXES:
        if s.startswith(pfx):
            return s[len(pfx):]
    return s


def _lookup_contig(by_contig, name):
    """Looks up a donor contig by exact or addon-prefixed name, with prefix fallbacks when unfound."""
    if not name:
        return {}
    hit = by_contig.get(name)
    raw = name
    if hit is None:
        raw = strip_donor_prefix(name)
        if raw != name:
            hit = by_contig.get(raw)
    if hit is not None and (hit.get("kind") or (hit.get("info") or {}).get("sub_kind")):
        return hit
    fb_kind = ""
    if raw.startswith("gnl|uv|") or name.startswith("SENTINEL_vector|"):
        fb_kind = "vector"
    elif name.startswith("SENTINEL_"):
        fb_kind = "control"
    elif name.startswith("VIRAL|"):
        fb_kind = "virus"
    elif name.startswith("DFAM_EUK|"):
        fb_kind = "foreign_euk_te"
    if fb_kind:
        return {**(hit or {"name": name}), "kind": fb_kind}
    return hit or {}


def canonical_kind(kind, info=None):
    k = str(kind or "donor").strip()
    if k in CANONICAL_KINDS:
        return k
    if k in ("bacterial_te", "shared_te", "transposon"):
        return "bacterial_mge"
    if k in ("vector", "control"):
        return "negative_control"
    if (info or {}).get("sub_kind") in ("extremophile_archaea", "synthetic_decoy", "lab_vector"):
        return "negative_control"
    return "bacterial_mge"


def poisson_cdf(k, mu):
    if mu <= 0.0:
        return 1.0 if k >= 0 else 0.0
    if k < 0:
        return 0.0
    if k > 200:
        z = (k + 0.5 - mu) / math.sqrt(mu)
        return 0.5 * math.erfc(-z / math.sqrt(2.0))
    total = 0.0
    log_mu = math.log(mu)
    for i in range(int(k) + 1):
        total += math.exp(i * log_mu - mu - math.lgamma(i + 1))
    return min(1.0, total)


def garwood_poisson_ub(k, alpha=0.05):
    """Exact one-sided (1 - alpha) Garwood Poisson upper bound on mu given observed count k."""
    k = max(0, int(k))
    if k == 0:
        return -math.log(alpha)
    lo = float(k)
    hi = max(float(k) + 10.0, float(k) * 2.5 + 15.0)
    while poisson_cdf(k, hi) > alpha:
        hi *= 1.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if poisson_cdf(k, mid) > alpha:
            lo = mid
        else:
            hi = mid
    return hi


def background_poisson_ub(k, b, alpha=0.05):
    """Conservative upper bound on signal s >= 0 when k ~ Poisson(s + b) with known background b >= 0."""
    k = max(0, int(k))
    b = max(0.0, float(b))
    if b <= 1e-12:
        return garwood_poisson_ub(k, alpha)
    # Solve P(X <= k | mu = s + b) / P(X <= k | mu = b) = alpha (conservative Zech/Helene flat-prior UB)
    denom = max(1e-300, poisson_cdf(k, b))
    lo = 0.0
    hi = max(garwood_poisson_ub(k, alpha), 10.0)
    while poisson_cdf(k, b + hi) / denom > alpha:
        hi *= 1.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if poisson_cdf(k, b + mid) / denom > alpha:
            lo = mid
        else:
            hi = mid
    return hi


def fisher_exact_two_sided_p(a, b, c, d):
    """Exact two-sided Fisher's exact test p-value for a 2x2 table [[a, b], [c, d]]."""
    a, b, c, d = int(a), int(b), int(c), int(d)
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    n = r1 + r2
    if n <= 0 or r1 <= 0 or r2 <= 0 or c1 <= 0 or c2 <= 0:
        return 1.0
    lo = max(0, r1 - c2)
    hi = min(r1, c1)
    denom = _log_comb(n, c1)

    def _pmf(x):
        return math.exp(_log_comb(r1, x) + _log_comb(r2, c1 - x) - denom)

    p_obs = _pmf(a)
    return min(1.0, sum(_pmf(x) for x in range(lo, hi + 1) if _pmf(x) <= p_obs + 1e-12))


def _sample_age(s):
    a = s.get("donor_age_years")
    if isinstance(a, (int, float)) and not isinstance(a, bool) and 0 <= a <= 120:
        return float(a)
    return None


def _sample_mod(s):
    m = str(s.get("modality") or "bulk").strip().lower()
    if m in ("clonal", "organoid", "colony"):
        return "clonal"
    if m in ("hifi", "pacbio"):
        return "hifi"
    if m in ("ont", "nanopore"):
        return "ont"
    return "bulk"


def _is_done_sample(s):
    if s.get("stage") is not None:
        return s.get("stage") == "done"
    return bool(s.get("sequenced") is not None or s.get("longread_summary"))


def _is_control_sample(s):
    sg = str(s.get("sample_group") or "").strip().lower()
    return sg.startswith("control_")


def _disease_arm_of(s):
    """Normalized disease arm (`'normal'` or disease label), handling normal-donor studies cleanly."""
    dis = str(s.get("disease") or "").strip()
    dis_l = dis.lower()
    arm = str(s.get("disease_arm") or "").strip()
    arm_l = arm.lower()
    stitle = str(s.get("study_title") or "").strip().lower()
    if dis_l and dis_l not in ("normal", "healthy", "none", "not applicable", "control", "unaffected"):
        return dis_l
    if arm_l in ("", "normal", "healthy"):
        return "normal"
    if not dis_l and ("normal donor" in stitle or str(s.get("study") or "") == "PRJNA1206464"):
        return "normal"
    return arm_l


def _is_normal_arm(s):
    """True when sample belongs to the primary healthy/normal ageing arm (excludes post_chemo/disease arms)."""
    return _disease_arm_of(s) == "normal"


def biological_donor_id(s):
    """Returns true biological donor ID for clustering, avoiding colony/replicate BioSample pseudoreplication.

    Examples:
      * Explicit `donor_id` -> `<study>:<donor_id>`
      * `PRJNA948890` (`PHH,PY39a,...` / `HHO,PY39a,...`) -> 3 biological donors (`PY39a, PY53, PY61`).
      * `PRJNA284338` (`The Blood sample of KPGP-00001`) -> `PRJNA284338:KPGP-00001`.
      * `PRJNA1069647` (`Patient1..10`) -> `PRJNA1069647:Patient1`.
      * Clonal multi-colony studies without explicit `donor_id` (e.g. `PRJNA1206464`, 160 HSC colonies
        with unique BioSample per colony) -> conservatively clustered by `<study>:<age>_<sex>` (or
        `<study>:cultured_<sex>` for unaged cultured lines) so colonies cannot pseudoreplicate as donors.
      * Otherwise falls back to `biosample`, then `name`.
    """
    study = str(s.get("study") or "").strip()
    explicit = str(s.get("donor_id") or "").strip()
    if explicit:
        return f"{study}:{explicit}" if study else explicit
    title = str(s.get("sample_title") or "").strip()
    if title:
        m = _HHO_RE.search(title)
        if m:
            tok = m.group(1).strip()
            if tok:
                return f"{study}:{tok}" if study else tok
        m = _KPGP_RE.search(title)
        if m:
            tok = m.group(1).upper()
            return f"{study}:{tok}" if study else tok
        m = _PATIENT_RE.search(title)
        if m:
            tok = re.sub(r"\s+", "", m.group(1))
            return f"{study}:{tok}" if study else tok
        m = _ID_PREFIX_RE.match(title)
        if m:
            tok = m.group(1).upper()
            return f"{study}:{tok}" if study else tok
        m = _CTRL_DONOR_RE.search(title)
        if m:
            tok = m.group(1).upper()
            return f"{study}:{tok}" if study else tok
    pd_hay = f"{title} {s.get('tissue') or ''}".strip()
    if pd_hay:
        m = _PD_DONOR_RE.search(pd_hay)
        if m:
            tok = f"PD_donor_{m.group(1)}"
            return f"{study}:{tok}" if study else tok
    if study and (_sample_mod(s) == "clonal" or study == "PRJNA1206464"):
        age = _sample_age(s)
        sex = str(s.get("donor_sex") or "").strip().lower() or "u"
        if age is not None:
            return f"{study}:{int(round(age))}_{sex}"
        hay = f"{s.get('tissue') or ''} {s.get('study_title') or ''}".lower()
        if s.get("cultured_cells") or any(w in hay for w in ("cultured", "hcasmc", "n-ethyl-n-nitrosourea")):
            return f"{study}:cultured_{sex}"
    bio = str(s.get("biosample") or "").strip()
    if bio:
        return bio
    name = str(s.get("name") or "").strip()
    return f"{study}:{name}" if (study and name) else name


def _sample_neff(sample):
    """Conservative diploid cell-genomes inspected by one processed sample.

    ONT stays strictly 0.0 unless an explicit positive `longread_summary.n_eff_lr` is supplied
    (duplex BAMs or calibrated simplex calling). Bulk WGS always gets 0.0 single-cell credit.
    """
    if not _is_done_sample(sample):
        return 0.0
    if _is_control_sample(sample):
        return 0.0
    mod = _sample_mod(sample)
    lr = sample.get("longread_summary") or {}
    if isinstance(lr.get("n_eff_lr"), (int, float)) and not isinstance(lr.get("n_eff_lr"), bool) and lr["n_eff_lr"] >= 0:
        return float(lr["n_eff_lr"])
    recall = lr.get("germline_mei_recall")
    if not isinstance(recall, (int, float)) or isinstance(recall, bool) or not (0.1 <= recall <= 1.0):
        recall = None
    if mod == "clonal":
        if sample.get("wga"):
            return 0.0
        if recall is not None:
            return round(recall, 4)
        pairs = sample.get("sequenced") or 0
        depth = (pairs * 300.0) / 3.1e9 if pairs else 25.0
        return 0.85 if depth >= 25.0 else 0.78 if depth >= 15.0 else 0.55
    if mod == "hifi":
        return HIFI_SPAN_FALLBACK_NEFF if recall is None else round(HIFI_SPAN_FALLBACK_NEFF * (recall / 0.90), 3)
    if mod == "ont":
        # Honest 0.0 single-molecule credit until duplex BAMs / calibrated simplex calling exist
        return 0.0
    return 0.0


def is_numt_paralog(tr, contig=None):
    """Returns True if transfer is flagged `numt_paralog` or is an mtDNA donor hitting a human MT*P* NUMT."""
    if tr.get("numt_paralog"):
        return True
    for flag in tr.get("flags") or ():
        if isinstance(flag, dict) and flag.get("code") == "numt_paralog":
            return True
    hay = f"{tr.get('virus') or ''} {(contig or {}).get('label') or ''}"
    if not _MT_DONOR_RE.search(hay):
        return False
    genes = [g.strip() for g in str(tr.get("genes") or "").split(",") if g.strip()]
    return any(NUMT_GENE_RE.match(g) for g in genes)


def _is_lab_tool(tr, contig=None):
    if tr.get("lab_tool_risk"):
        return True
    if (tr.get("te_fingerprint") or {}).get("lab_tool_risk"):
        return True
    info = (contig or {}).get("info") or {}
    return str(info.get("lab_tool_risk") or "").lower() == "true"


def _is_cross_donor_shared(tr, sample_by_name):
    """Returns True when an exact-locus transfer is shared across >=2 unrelated biological donors or studies."""
    samps = tr.get("samples") or []
    if len(samps) < 2:
        return False
    donors = set()
    studies = set()
    for sn in samps:
        s = sample_by_name.get(sn)
        if s:
            donors.add(biological_donor_id(s))
            if s.get("study"):
                studies.add(str(s["study"]))
        else:
            donors.add(str(sn))
    return len(donors) >= 2 or len(studies) >= 2


def _is_nonvector_neg_ctrl(tr, contig=None):
    """Returns True for archaea / synthetic-decoy negative controls (excluding lab vectors)."""
    c = contig or {}
    ck = canonical_kind(c.get("kind"), c.get("info"))
    if ck != "negative_control":
        return False
    if tr.get("is_vector"):
        return False
    if c.get("kind") == "vector":
        return False
    if (c.get("info") or {}).get("sub_kind") in ("lab_vector", "sequencing_adapter"):
        return False
    return True


def _raw_tier_of(tr):
    """Label-blind pre-control-gate tier, compatible with both 5-tier (`raw_tier`) and 4-tier (`held`/`tier`) docs."""
    for fld in ("raw_tier", "pre_gate_tier", "held"):
        val = tr.get(fld)
        if isinstance(val, int) and not isinstance(val, bool) and val >= 1:
            return val
    t = tr.get("tier")
    return int(t) if isinstance(t, int) and not isinstance(t, bool) else 5


def _has_nonlabel_hard_artifact(tr, contig=None):
    """Hard non-label artifacts that would block a call even if its donor were biological (for label-blind neg-ctrl check)."""
    if tr.get("masked_patch") or tr.get("clipped_mates") or tr.get("long_homology_cap"):
        return True
    if tr.get("contig_unverified") or tr.get("chimera_dup") or tr.get("index_hop_veto"):
        return True
    if tr.get("compartment") == "mitochondrial" or is_numt_paralog(tr, contig):
        return True
    if tr.get("kitome_demoted"):
        return True
    if tr.get("significant") is False:
        return True
    return False


def _is_pass_p12(tr):
    """Top high-confidence calls (V4: Pass P1-2 + coh_sig not False; legacy: Tier 1-2)."""
    if tr.get("disposition"):
        return tr.get("disposition") == "pass" and tr.get("ev_grade") in ("P1", "P2") and tr.get("coh_sig") is not False
    return (tr.get("tier") or 5) <= 2


def _is_tier12_nonviral_bio(tr, contig=None):
    """Top high-confidence biological calls (V4: Pass P1-2 + coh_sig; legacy: Tier 1-2), non-viral foreign, excl. artifacts/lab tools/NUMTs."""
    if not _is_pass_p12(tr):
        return False
    if tr.get("mechanism_class") in ("chimera_artifact", "human_paralog"):
        return False
    if tr.get("is_vector") or tr.get("is_control"):
        return False
    if _is_lab_tool(tr, contig) or is_numt_paralog(tr, contig):
        return False
    c = contig or {}
    ck = canonical_kind(c.get("kind"), c.get("info"))
    return ck in NONVIRAL_FOREIGN_KINDS


def _spearman_rho(xs, ys):
    """Stdlib Spearman rank correlation (returns None if <5 pairs or constant)."""
    n = len(xs)
    if n < 5 or len(ys) != n:
        return None
    def _ranks(vals):
        order = sorted(range(n), key=vals.__getitem__)
        out = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and vals[order[j + 1]] == vals[order[i]]:
                j += 1
            r = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                out[order[k]] = r
            i = j + 1
        return out
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    dx = math.sqrt(sum((rx[i] - mx) ** 2 for i in range(n)))
    dy = math.sqrt(sum((ry[i] - my) ** 2 for i in range(n)))
    if dx == 0.0 or dy == 0.0:
        return None
    return round(num / (dx * dy), 3)


def _batch_age_confounds(samples):
    """Checks |Spearman(age, QC)| > 0.4 on aged done non-control samples (warning flag for exploratory summaries)."""
    aged = [s for s in samples if _is_done_sample(s) and not _is_control_sample(s) and _sample_age(s) is not None]
    out = {}
    for metric in ("q30", "alone", "insert_peak", "duplication"):
        pairs = [(_sample_age(s), s.get(metric)) for s in aged if isinstance(s.get(metric), (int, float)) and not isinstance(s.get(metric), bool)]
        if len(pairs) >= 5:
            rho = _spearman_rho([p[0] for p in pairs], [float(p[1]) for p in pairs])
            if rho is not None and abs(rho) > 0.4:
                out[metric] = rho
    return out


def stratified_poisson_score_test(strata_donors, seed=42, max_exact_perms=2500, n_mc_perms=2000):
    """Exact Stratified Poisson Linear-Trend Score Test on net counts `(k_foreign - k_negctrl)`.

    `strata_donors`: list of strata, each a list of `(donor_id, age, exposure, k_foreign, k_negctrl)`.
    For stratum s:
      * Exposure-weighted mean age: `a_bar_s = sum(E * age) / sum(E)`
      * Score: `T_s = sum_d (k_f - k_neg) * (age_d - a_bar_s)`
      * Exposure-weighted age SS: `S_xx_s = sum_d E_d * (age_d - a_bar_s)^2`
      * Exposure-weighted additive slope / 10 yr: `beta_10y = (sum_s T_s / sum_s S_xx_s) * 10`
      * k=0 strata naturally contribute `T_s = 0` and analytical variance `V_s = 0` with ZERO divide-by-zero!
      * Exact donor-level age permutation within each stratum (`H1: T > 0`); exact full enumeration
        when `prod(D_s!) <= max_exact_perms`, else deterministic Monte Carlo (`n_mc_perms`).
    """
    prepared = []
    tot_t = 0.0
    tot_sxx = 0.0
    any_nonzero = False
    for donors in strata_donors:
        valid = [(d, float(a), float(e), float(kf), float(kn)) for d, a, e, kf, kn in donors if e > 0.0]
        if len(valid) < 2:
            continue
        sum_e = sum(x[2] for x in valid)
        if sum_e <= 0.0:
            continue
        a_bar = sum(x[2] * x[1] for x in valid) / sum_e
        s_xx = sum(x[2] * ((x[1] - a_bar) ** 2) for x in valid)
        if s_xx <= 1e-12:
            continue
        ys = [x[3] - x[4] for x in valid]
        sum_y = sum(ys)
        lam_y = sum_y / sum_e
        # Exact identity: sum_d y_d * (age_d - a_bar) == sum_d (y_d - lam_y * E_d) * age_d
        resids = [y - lam_y * x[2] for y, x in zip(ys, valid)]
        t_s = sum(r * x[1] for r, x in zip(resids, valid))
        sum_k_abs = sum(x[3] + x[4] for x in valid)
        if sum_k_abs > 0.0:
            any_nonzero = True
        tot_t += t_s
        tot_sxx += s_xx
        prepared.append({
            "ages": [x[1] for x in valid],
            "exps": [x[2] for x in valid],
            "ys": ys,
            "resids": resids,
            "t_s": t_s,
            "s_xx": s_xx,
        })

    if not prepared or tot_sxx <= 1e-12:
        return {"score_stat": None, "score_p": None, "slope_per_10y": None, "ci95": None, "exact": False}

    slope_10y = round((tot_t / tot_sxx) * 10.0, 6)
    score_stat = round(tot_t, 5)
    has_resid = any(abs(r) > 1e-12 for st in prepared for r in st["resids"])
    if not any_nonzero or not has_resid:
        return {"score_stat": 0.0, "score_p": 1.0, "slope_per_10y": 0.0, "ci95": [0.0, 0.0], "exact": True}

    # Determine whether full exact permutation enumeration across strata is feasible
    total_perms = 1
    exact_feasible = True
    for st in prepared:
        d = len(st["ages"])
        if d > 8:
            exact_feasible = False
            break
        total_perms *= math.factorial(d)
        if total_perms > max_exact_perms:
            exact_feasible = False
            break

    if exact_feasible and total_perms >= 2:
        # Compute per-stratum permutation score arrays and convolve/sum
        perm_lists = []
        for st in prepared:
            resids = st["resids"]
            ages = st["ages"]
            perm_lists.append([sum(r * pa for r, pa in zip(resids, perm)) for perm in itertools.permutations(ages)])
        ge = 0
        for combo in itertools.product(*perm_lists):
            if sum(combo) >= tot_t - 1e-12:
                ge += 1
        p_val = round(ge / total_perms, 5)
        is_exact = True
    else:
        rng = random.Random(seed)
        ge = 0
        for _ in range(n_mc_perms):
            t_perm = 0.0
            for st in prepared:
                pa = list(st["ages"])
                rng.shuffle(pa)
                t_perm += sum(r * a for r, a in zip(st["resids"], pa))
            if t_perm >= tot_t - 1e-12:
                ge += 1
        p_val = round((ge + 1) / (n_mc_perms + 1), 5)
        is_exact = False

    # Stratified donor-clustered bootstrap 95% CI for pooled exposure-weighted slope / 10 yr
    ci = None
    if sum(len(st["ages"]) for st in prepared) >= 3:
        rng_b = random.Random(seed + 7919)
        boots = []
        for _ in range(400):
            bt = 0.0
            bsxx = 0.0
            for st in prepared:
                d = len(st["ages"])
                idxs = [rng_b.randrange(d) for _ in range(d)]
                be = [st["exps"][i] for i in idxs]
                ba = [st["ages"][i] for i in idxs]
                by = [st["ys"][i] for i in idxs]
                s_be = sum(be)
                if s_be <= 0.0:
                    continue
                b_abar = sum(e * a for e, a in zip(be, ba)) / s_be
                b_sxx = sum(e * ((a - b_abar) ** 2) for e, a in zip(be, ba))
                if b_sxx <= 1e-12:
                    continue
                b_lam = sum(by) / s_be
                bt += sum((y - b_lam * e) * a for y, e, a in zip(by, be, ba))
                bsxx += b_sxx
            if bsxx > 1e-12:
                boots.append((bt / bsxx) * 10.0)
        if boots:
            boots.sort()
            lo_i = int(0.025 * len(boots))
            hi_i = min(len(boots) - 1, int(0.975 * len(boots)))
            ci = [round(boots[lo_i], 6), round(boots[hi_i], 6)]

    return {
        "score_stat": score_stat,
        "score_p": p_val,
        "slope_per_10y": slope_10y,
        "ci95": ci,
        "exact": is_exact,
    }


def stratified_young_old_test(strata_yo, min_total_k=3):
    """Secondary A4: Stratified Young (<35) vs Old (>=65) exact conditional binomial + Mantel-Haenszel RR.

    `strata_yo`: list of `(k_young, e_young, k_old, e_old)` for strata having BOTH `e_young > 0` and `e_old > 0`.
    Returns `(mh_rr, mh_p)` (both `None` when total `k < min_total_k`).
    """
    valid = [(int(ky), float(ey), int(ko), float(eo)) for ky, ey, ko, eo in strata_yo if ey > 0.0 and eo > 0.0]
    tot_k = sum(ky + ko for ky, _, ko, _ in valid)
    if not valid or tot_k < min_total_k:
        return None, None

    # Mantel-Haenszel person-time rate ratio
    num = sum((ko * ey) / (eo + ey) for _, ey, ko, eo in valid)
    den = sum((ky * eo) / (eo + ey) for ky, ey, _, eo in valid)
    if den > 0.0:
        mh_rr = round(num / den, 4)
    else:
        # Haldane-Anscombe continuity-corrected finite RR when young hits == 0 (never emit Inf)
        num_cc = sum(((ko + 0.5) * ey) / (eo + ey) for _, ey, ko, eo in valid)
        den_cc = sum(((ky + 0.5) * eo) / (eo + ey) for ky, ey, _, eo in valid)
        mh_rr = round(num_cc / den_cc, 4) if den_cc > 0.0 else None

    # Exact discrete convolution of Binomial(k_s, p_s) across strata (one-sided H1: Old > Young)
    dist = [1.0]
    obs_old = 0
    for ky, ey, ko, eo in valid:
        ks = ky + ko
        obs_old += ko
        if ks <= 0:
            continue
        ps = eo / (eo + ey)
        lp = math.log(max(1e-300, ps))
        lq = math.log(max(1e-300, 1.0 - ps))
        binom_s = [math.exp(_log_comb(ks, i) + i * lp + (ks - i) * lq) for i in range(ks + 1)]
        nxt = [0.0] * (len(dist) + ks)
        for i, pi in enumerate(dist):
            if pi <= 0.0:
                continue
            for j, pj in enumerate(binom_s):
                nxt[i + j] += pi * pj
        dist = nxt

    mh_p = round(min(1.0, sum(dist[obs_old:])), 5)
    return mh_rr, mh_p


def _stratum_donor_rows(group, foreign_tr_by_s, neg_by_s, human_te_by_s, n_eff_map):
    """Aggregates sample-level hits & exposures in one stratum to true biological donor rows.

    De-duplicates any somatic transfer shared across multiple colonies of the SAME biological donor
    so one intra-donor clonal lineage mutation is counted once for that donor.
    """
    by_donor = defaultdict(list)
    for s in group:
        a = _sample_age(s)
        ne = n_eff_map.get(s["name"], 0.0)
        if a is None or ne <= 0.0:
            continue
        by_donor[biological_donor_id(s)].append((s["name"], a, ne))

    f_rows, h_rows, n_rows = [], [], []
    for dk in sorted(by_donor):
        items = by_donor[dk]
        tot_e = sum(ne for _, _, ne in items)
        if tot_e <= 0.0:
            continue
        mean_a = sum(a * ne for _, a, ne in items) / tot_e
        # Count unique de novo foreign transfer IDs per donor
        f_ids = set()
        for sn, _, _ in items:
            f_ids.update(foreign_tr_by_s.get(sn, ()))
        kf = len(f_ids)
        kn = sum(neg_by_s.get(sn, 0) for sn, _, _ in items)
        kh = sum(human_te_by_s.get(sn, 0) for sn, _, _ in items)
        f_rows.append((dk, mean_a, tot_e, kf, kn))
        h_rows.append((dk, mean_a, tot_e, kh, 0))
        n_rows.append((dk, mean_a, tot_e, kn, 0))
    return f_rows, h_rows, n_rows


def _stratum_summary_stats(donor_rows, seed=42):
    """Young/old rate summary + exact donor-permuted Poisson linear-trend score test for one stratum."""
    if not donor_rows:
        return {"young_rate": 0.0, "old_rate": 0.0, "slope_per_10y": None, "ci95": None, "p": 1.0, "score_stat": None, "hits_y": 0, "hits_o": 0}
    ages_sorted = sorted(r[1] for r in donor_rows)
    med = ages_sorted[len(ages_sorted) // 2]
    ys_lo = [r for r in donor_rows if r[1] < med]
    ys_hi = [r for r in donor_rows if r[1] >= med]
    hits_y = int(sum(r[3] for r in ys_lo))
    hits_o = int(sum(r[3] for r in ys_hi))
    exp_y = sum(r[2] for r in ys_lo)
    exp_o = sum(r[2] for r in ys_hi)
    rate_y = (hits_y / exp_y) if exp_y > 0 else 0.0
    rate_o = (hits_o / exp_o) if exp_o > 0 else 0.0
    st = stratified_poisson_score_test([donor_rows], seed=seed)
    return {
        "young_rate": round(rate_y, 6),
        "old_rate": round(rate_o, 6),
        "slope_per_10y": st["slope_per_10y"] if st["slope_per_10y"] is not None else 0.0,
        "ci95": st["ci95"],
        "p": st["score_p"] if st["score_p"] is not None else 1.0,
        "score_stat": st["score_stat"],
        "hits_y": hits_y,
        "hits_o": hits_o,
    }


def _locus_compartment(tr):
    genes = [g.strip().upper() for g in str(tr.get("genes") or "").split(",") if g.strip()]
    if any(g in CH_DRIVER_GENES for g in genes):
        return "ch_driver"
    w = str(tr.get("where") or "").lower()
    if w == "exon":
        if tr.get("essential_gene") or is_constrained_gene(genes):
            return "essential_coding_ccre"
        return "nonessential_exon"
    if w == "intron":
        return "harmless_intron"
    return "harmless_intergenic"


def _poisson_ub_for(k, neg_k, n_eff):
    """Returns `(ub, ub_lethal_15, ub_lethal_50, bound_method)` for exposure `n_eff`."""
    if n_eff <= 0.0:
        return None, None, None, "garwood_exact"
    if neg_k > 0:
        method = "zech_helene_bg"
        raw = background_poisson_ub(k, float(neg_k)) / n_eff
    else:
        method = "garwood_exact"
        raw = garwood_poisson_ub(k) / n_eff
    return (
        round(raw, 5),
        round(raw / (1.0 - P_LETHAL_DEFAULT), 5),
        round(raw / 0.50, 5),
        method,
    )


def _compute_slice_kpis(
    samples,
    transfers,
    by_contig,
    all_sample_by_name,
    target_n_eff_70=600.0,
    *,
    include_non_normal=False,
):
    done = [s for s in samples if _is_done_sample(s)]
    n_eff_map = {}
    n_eff_cells = 0.0
    cell_years = 0.0
    cell_years_clonal = 0.0
    cell_years_lr = 0.0
    cell_years_hifi = 0.0
    cell_years_ont = 0.0
    n_eff_60plus = 0.0

    aged_done_all = []
    sc_aged_done = []
    sc_aged_60plus = []
    clonal_aged_names = set()
    lr_aged_names = set()

    for s in done:
        ne = _sample_neff(s)
        n_eff_map[s["name"]] = ne
        if not include_non_normal and not _is_normal_arm(s):
            continue
        if not _is_control_sample(s):
            n_eff_cells += ne
        age = _sample_age(s)
        if age is not None and not _is_control_sample(s):
            aged_done_all.append(s)
            if ne > 0.0:
                sc_aged_done.append(s)
                cy = ne * age
                cell_years += cy
                mod = _sample_mod(s)
                if mod == "clonal":
                    cell_years_clonal += cy
                    clonal_aged_names.add(s["name"])
                elif mod == "hifi":
                    cell_years_lr += cy
                    cell_years_hifi += cy
                    lr_aged_names.add(s["name"])
                elif mod == "ont":
                    cell_years_lr += cy
                    cell_years_ont += cy
                    lr_aged_names.add(s["name"])
                if age >= 60.0:
                    sc_aged_60plus.append(s)
                    n_eff_60plus += ne

    n_eff_70 = cell_years / 70.0
    n_eff_70_clonal = cell_years_clonal / 70.0
    n_eff_70_direct_lr = cell_years_lr / 70.0
    n_eff_70_hifi = cell_years_hifi / 70.0
    n_eff_70_ont = cell_years_ont / 70.0

    # Strict numerator-denominator lock: ONLY `n_eff > 0` non-control aged samples
    sc_aged_names = {s["name"] for s in sc_aged_done}
    sc_60plus_names = {s["name"] for s in sc_aged_60plus}
    nonctrl_done_names = {s["name"] for s in done if not _is_control_sample(s)}

    foreign_k = 0
    foreign_k_60plus = 0
    foreign_k_clonal = 0
    foreign_k_lr = 0
    neg_ctrl_k = 0
    neg_ctrl_k_60plus = 0
    neg_ctrl_k_clonal = 0
    neg_ctrl_k_lr = 0
    neg_ctrl_raw_k = 0

    foreign_tr_by_s = defaultdict(set)
    neg_by_s = Counter()
    human_te_by_s = Counter()

    for s in done:
        if _is_control_sample(s):
            continue
        sn = s["name"]
        lr = s.get("longread_summary") or {}
        if lr.get("human_te_somatic_k"):
            human_te_by_s[sn] += int(lr["human_te_somatic_k"])
        if lr.get("neg_ctrl_k"):
            nk = int(lr["neg_ctrl_k"])
            neg_ctrl_raw_k += nk
            if sn in sc_aged_names:
                neg_by_s[sn] += nk
                neg_ctrl_k += nk
                if sn in sc_60plus_names:
                    neg_ctrl_k_60plus += nk
                if sn in clonal_aged_names:
                    neg_ctrl_k_clonal += nk
                if sn in lr_aged_names:
                    neg_ctrl_k_lr += nk

    for idx_tr, tr in enumerate(transfers):
        tr_uid = tr.get("id") if tr.get("id") is not None else f"_idx_{idx_tr}"
        cname = tr.get("virus") or ""
        c = _lookup_contig(by_contig, cname)
        ck = canonical_kind(c.get("kind"), c.get("info"))
        tr_samples = tr.get("samples") or []

        # Label-blind negative-control alarm (non-vector archaea/decoys passing raw_tier <= 2)
        if _is_nonvector_neg_ctrl(tr, c) and not _has_nonlabel_hard_artifact(tr, c) and _raw_tier_of(tr) <= 2 and tr.get("coh_sig") is not False:
            nc_nonctrl = [sn for sn in tr_samples if sn in nonctrl_done_names]
            if nc_nonctrl:
                neg_ctrl_raw_k += 1
            nc_sc = [sn for sn in tr_samples if sn in sc_aged_names]
            if nc_sc:
                neg_ctrl_k += 1
                for sn in nc_sc:
                    neg_by_s[sn] += 1
                if any(sn in sc_60plus_names for sn in nc_sc):
                    neg_ctrl_k_60plus += 1
                if any(sn in clonal_aged_names for sn in nc_sc):
                    neg_ctrl_k_clonal += 1
                if any(sn in lr_aged_names for sn in nc_sc):
                    neg_ctrl_k_lr += 1
            continue

        # Endogenous human TE positive-rate reference (Pass P1-2 + coh_sig in sc_aged_names)
        if ck == "human_te_control" and _is_pass_p12(tr) and tr.get("mechanism_class") not in ("chimera_artifact", "human_paralog"):
            for sn in tr_samples:
                if sn in sc_aged_names:
                    human_te_by_s[sn] += 1
            continue

        # Primary de novo somatic foreign biological calls (strict numerator-denominator lock)
        if not _is_tier12_nonviral_bio(tr, c):
            continue
        if _is_cross_donor_shared(tr, all_sample_by_name):
            continue
        sc_hits = [sn for sn in tr_samples if sn in sc_aged_names]
        if not sc_hits:
            continue
        foreign_k += 1
        for sn in sc_hits:
            foreign_tr_by_s[sn].add(tr_uid)
        if any(sn in sc_60plus_names for sn in sc_hits):
            foreign_k_60plus += 1
        if any(sn in clonal_aged_names for sn in sc_hits):
            foreign_k_clonal += 1
        if any(sn in lr_aged_names for sn in sc_hits):
            foreign_k_lr += 1

    ub95_70, ub95_lethal, ub95_lethal50, bound_method = _poisson_ub_for(foreign_k, neg_ctrl_k, n_eff_70)
    ub95_60, ub95_60_adj, ub95_60_50, _ = _poisson_ub_for(foreign_k_60plus, neg_ctrl_k_60plus, n_eff_60plus)
    _, ub_clonal_adj, _, _ = _poisson_ub_for(foreign_k_clonal, neg_ctrl_k_clonal, n_eff_70_clonal)
    _, ub_lr_adj, _, _ = _poisson_ub_for(foreign_k_lr, neg_ctrl_k_lr, n_eff_70_direct_lr)

    rate_est = round(foreign_k / n_eff_70, 5) if n_eff_70 > 0 else 0.0
    neg_rate = round(neg_ctrl_k / n_eff_70, 5) if n_eff_70 > 0 else 0.0

    kpis = {
        "n_eff_cells": round(n_eff_cells, 2),
        "n_eff_70": round(n_eff_70, 2),
        "n_eff_70_target": float(target_n_eff_70),
        "n_eff_70_clonal": round(n_eff_70_clonal, 2),
        "n_eff_70_direct_lr": round(n_eff_70_direct_lr, 2),
        "n_eff_70_hifi": round(n_eff_70_hifi, 2),
        "n_eff_70_ont": round(n_eff_70_ont, 2),
        "n_eff_60plus": round(n_eff_60plus, 2),
        "cell_years": round(cell_years, 1),
        "n_samples_aged": len(sc_aged_done),
        "n_samples_aged_total": len(aged_done_all),
        "n_studies_paired": 0,
        "foreign_k": foreign_k,
        "foreign_k_60plus": foreign_k_60plus,
        "neg_ctrl_k": neg_ctrl_k,
        "neg_ctrl_k_60plus": neg_ctrl_k_60plus,
        "neg_ctrl_raw_k": neg_ctrl_raw_k,
        "foreign_rate_70": rate_est,
        "neg_ctrl_rate_70": neg_rate,
        "rate_ratio_vs_ctrl": round(rate_est / neg_rate, 2) if neg_rate > 0 else None,
        "slope_per_10y": None,
        "slope_ci95": None,
        "slope_p": None,
        "score_stat": None,
        "score_p": None,
        "mh_rr": None,
        "mh_p": None,
        "endog_te_slope_10y": None,
        "ub95_70": ub95_70,
        "ub95_70_lethal_adj": ub95_lethal,
        "ub95_70_lethal_50": ub95_lethal50,
        "ub95_60plus": ub95_60,
        "ub95_60plus_lethal_adj": ub95_60_adj,
        "ub95_60plus_lethal_50": ub95_60_50,
        "ub95_70_clonal_adj": ub_clonal_adj,
        "ub95_70_direct_lr_adj": ub_lr_adj,
        "bound_method": bound_method,
    }
    return kpis, n_eff_map, foreign_tr_by_s, neg_by_s, human_te_by_s


def _build_strata_and_trends(samples, n_eff_map, foreign_tr_by_s, neg_by_s, human_te_by_s):
    """Builds strictly within-(study, tissue, modality, prep, sequencer, disease_arm) normal-arm single-cell strata & trends."""
    done_sc_aged = [
        s for s in samples
        if _is_done_sample(s) and not _is_control_sample(s) and _is_normal_arm(s)
        and _sample_age(s) is not None and n_eff_map.get(s["name"], 0.0) > 0.0
    ]
    strata_groups = defaultdict(list)
    for s in done_sc_aged:
        key = (
            str(s.get("study") or "unknown"),
            str(s.get("tissue") or s.get("tissue_context") or "unspecified"),
            _sample_mod(s),
            "wga" if s.get("wga") else "std",
            str(s.get("sequencer") or s.get("instrument") or "default"),
            _disease_arm_of(s),
        )
        strata_groups[key].append(s)

    paired_strata = []
    upper_bound_only = []
    pooled_f_donors = []
    pooled_h_donors = []
    strata_yo = []

    for (study, tissue, mod, prep, seqr, arm), group in sorted(strata_groups.items()):
        ages = sorted(_sample_age(s) for s in group)
        f_rows, h_rows, n_rows = _stratum_donor_rows(group, foreign_tr_by_s, neg_by_s, human_te_by_s, n_eff_map)
        n_don = len(f_rows)
        n_eff_70_g = round(sum(n_eff_map.get(s["name"], 0.0) * _sample_age(s) for s in group) / 70.0, 2)
        span = ages[-1] - ages[0]

        # Collect Young (<35) vs Old (>=65) donor-level exposure & hits for secondary A4
        ky = sum(r[3] for r in f_rows if r[1] < 35.0)
        ey = sum(r[2] for r in f_rows if r[1] < 35.0)
        ko = sum(r[3] for r in f_rows if r[1] >= 65.0)
        eo = sum(r[2] for r in f_rows if r[1] >= 65.0)
        if ey > 0.0 and eo > 0.0:
            strata_yo.append((ky, ey, ko, eo))

        # Within-stratum trend gate: >=10 aged samples, >=25 yr span, >=3 per tertile, >=5 biological donors
        lo_cut = ages[len(ages) // 3]
        hi_cut = ages[(2 * len(ages)) // 3]
        n_lo = sum(1 for a in ages if a <= lo_cut)
        n_hi = sum(1 for a in ages if a >= hi_cut)
        passes_pair = len(group) >= 10 and span >= 25.0 and n_lo >= 3 and n_hi >= 3 and n_don >= 5

        if passes_pair:
            f_st = _stratum_summary_stats(f_rows, seed=101)
            h_st = _stratum_summary_stats(h_rows, seed=202)
            n_st = _stratum_summary_stats(n_rows, seed=303)
            pooled_f_donors.append(f_rows)
            pooled_h_donors.append(h_rows)
            confounds = []
            if prep == "wga":
                confounds.append("wga")
            if arm != "normal":
                confounds.append("disease_arm")
            if any(w in tissue.lower() for w in ("hcasmc", "cultured")):
                confounds.append("cultured_cells")
            if n_don < 6:
                confounds.append("low_donor_n")
            if study == "PRJNA1206464" and "6000" in seqr:
                confounds.append("sequencer_by_donor")
            med = ages[len(ages) // 2]
            paired_strata.append({
                "study": study,
                "study_label": f"{study} · {tissue} ({mod})",
                "tissue": tissue,
                "context": str(group[0].get("tissue_context") or "other"),
                "modality": mod,
                "sequencer": seqr,
                "disease_arm": arm,
                "n_samples": len(group),
                "n_donors": n_don,
                "n_young": sum(1 for a in ages if a < med),
                "n_old": sum(1 for a in ages if a >= med),
                "age_young_med": round(ages[len(ages) // 4], 1),
                "age_old_med": round(ages[(3 * len(ages)) // 4], 1),
                "n_eff_70": n_eff_70_g,
                "foreign": f_st,
                "endog_te": h_st,
                "neg_ctrl": n_st,
                "confounds": confounds,
            })
        else:
            upper_bound_only.append({
                "study": study,
                "study_label": f"{study} · {tissue} ({mod})",
                "tissue": tissue,
                "modality": mod,
                "sequencer": seqr,
                "disease_arm": arm,
                "n_samples": len(group),
                "n_donors": n_don,
                "med_age": round(ages[len(ages) // 2], 1),
                "n_eff_70": n_eff_70_g,
                "foreign_k": int(sum(r[3] for r in f_rows)),
                "neg_ctrl_k": int(sum(r[4] for r in f_rows)),
            })

    pooled_f = stratified_poisson_score_test(pooled_f_donors, seed=42) if pooled_f_donors else None
    pooled_h = stratified_poisson_score_test(pooled_h_donors, seed=43) if pooled_h_donors else None
    mh_rr, mh_p = stratified_young_old_test(strata_yo, min_total_k=3)
    return paired_strata, upper_bound_only, pooled_f, pooled_h, mh_rr, mh_p


def _verdict_from(kpis, cal, paired_count):
    ub_adj = kpis["ub95_70_lethal_adj"]
    slope = kpis["slope_per_10y"]
    score_p = kpis["score_p"] if kpis["score_p"] is not None else kpis["slope_p"]

    is_rising = bool(
        slope is not None and slope > 0
        and score_p is not None and score_p < 0.01
        and paired_count >= 2 and kpis["foreign_k"] >= 4
    )
    is_bounded_minor = bool(
        cal["passed"] and (score_p is None or score_p >= 0.05)
        and ub_adj is not None and ub_adj <= THRESH_MINOR
    )
    is_bounded_driver = bool(
        cal["passed"] and (score_p is None or score_p >= 0.05)
        and ub_adj is not None and ub_adj <= THRESH_DRIVER
    )

    if is_rising:
        status = "supported"
        headline = "Supported — foreign insertions rise with age above negative controls"
        summary = (
            f"Same-study net rate rises by +{slope:.4f} insertions/cell per 10 years "
            f"(stratified score p={score_p:.4g}) across {paired_count} independent cohorts."
        )
        qa_status = "rising"
        qa_headline = f"Rising with age (+{slope:.4f}/cell per 10 yr, p={score_p:.4g})"
        qb_status = "plausible_test_selection"
        qb_headline = "Ageing accumulation detected — evaluate essential-exon selection (B2) to separate harm from passengers"
    elif is_bounded_minor:
        status = "ruled_out_minor"
        headline = f"Ruled out — fewer than {THRESH_MINOR:.2f} foreign insertions per cell by age 70"
        summary = (
            f"Across {kpis['n_eff_70']:.0f} age-70 diploid cell-genomes, the 15% cell-loss-adjusted 95% ceiling "
            f"is {ub_adj:.4f}/cell (<1% of cells hit, well below both cell-autonomous and paracrine/SASP bars)."
        )
        qa_status = "flat_bounded"
        qa_headline = f"No age rise detected — <= {ub_adj:.4f} foreign insertions/cell by age 70"
        qb_status = "ruled_out_minor"
        qb_headline = f"Ruled out as both a cell-autonomous driver (<0.10/cell) and paracrine/SASP co-factor (<{THRESH_MINOR:.2f}/cell)"
    elif is_bounded_driver:
        status = "ruled_out_driver"
        headline = f"Major ageing driver ruled out (< {THRESH_DRIVER:.2f} insertions/cell by age 70)"
        summary = (
            f"Across {kpis['n_eff_70']:.0f} age-70 diploid cell-genomes, the 15% cell-loss-adjusted 95% ceiling "
            f"is {ub_adj:.4f}/cell (below the 0.10 cell-autonomous bar). Gathering power for the 0.01 paracrine/SASP bar."
        )
        qa_status = "flat_bounded"
        qa_headline = f"No age rise detected — <= {ub_adj:.4f} foreign insertions/cell by age 70"
        qb_status = "ruled_out_driver"
        qb_headline = f"Cell-autonomous ageing driver ruled out (<{THRESH_DRIVER:.2f}/cell); gathering power for 0.01 paracrine/SASP bar"
    else:
        status = "gathering_power"
        headline = "Still gathering power"
        if not cal["passed"] and ub_adj is not None and ub_adj <= THRESH_DRIVER:
            summary = "Upper limit is below 0.10/cell, waiting on positive-control calibration (Wave 0 viral baselines and scoped MEI recall)."
        else:
            summary = (
                f"Inspected {kpis['n_eff_70']:.1f} of {kpis['n_eff_70_target']:.0f} target age-70 cell-genomes so far"
                + (
                    f" (current 95% ceiling: <= {ub_adj:.3f}/cell from {kpis['foreign_k']} single-cell de novo calls)."
                    if ub_adj is not None
                    else " (bulk WGS runs in the Clonal-Sweep lane; clonal colonies and PacBio HiFi supply single-cell power)."
                )
            )
        qa_status = "gathering_power"
        qa_headline = (
            f"Gathering single-cell power ({kpis['n_eff_70']:.1f} / {kpis['n_eff_70_target']:.0f} age-70 cells)"
            if kpis["n_eff_70"] > 0
            else "Waiting for aged clonal colonies or PacBio HiFi single-cell runs"
        )
        qb_status = "gathering_power"
        qb_headline = "Still gathering single-cell power to test biological ageing sufficiency"

    return {
        "status": status,
        "headline": headline,
        "summary": summary,
        "qa_status": qa_status,
        "qa_headline": qa_headline,
        "qb_status": qb_status,
        "qb_headline": qb_headline,
        "causal_boundary": CAUSAL_BOUNDARY,
    }


def _build_study_coverage(samples, n_eff_map):
    """Per-(study, modality) planned+done coverage summary using true biological donor clustering."""
    groups = defaultdict(list)
    for s in samples:
        if _is_control_sample(s):
            continue
        study = str(s.get("study") or "").strip()
        if not study:
            continue
        groups[(study, _sample_mod(s))].append(s)

    rows = []
    for (study, mod), items in sorted(groups.items()):
        # Skip single-sample unaged miscellaneous controls/outliers if no age & tiny plan
        all_ages = sorted(_sample_age(s) for s in items if _sample_age(s) is not None)
        if not all_ages and len(items) < 3:
            continue
        done_items = [s for s in items if _is_done_sample(s)]
        done_ages = sorted(round(_sample_age(s), 1) for s in done_items if _sample_age(s) is not None)
        n_donors = len({biological_donor_id(s) for s in items})
        n_donors_done = len({biological_donor_id(s) for s in done_items})
        tissues = Counter(str(s.get("tissue") or "").strip() for s in items if str(s.get("tissue") or "").strip())
        tissue = tissues.most_common(1)[0][0] if tissues else str(items[0].get("tissue_context") or "unspecified")
        age_min = round(all_ages[0], 1) if all_ages else None
        age_max = round(all_ages[-1], 1) if all_ages else None
        ne70 = round(
            sum(n_eff_map.get(s["name"], 0.0) * _sample_age(s) for s in done_items if _sample_age(s) is not None) / 70.0,
            2,
        )

        # Assign honest analysis role
        if mod == "bulk":
            role = "bulk_clonal_lane" if all_ages else "unaged_bulk"
        elif all(not _is_normal_arm(s) for s in items):
            role = "sensitivity_only"
        elif mod == "ont" and not any(n_eff_map.get(s["name"], 0.0) > 0.0 for s in done_items):
            role = "ont_uncalibrated"
        elif not all_ages:
            role = "unaged_single_cell"
        elif len(all_ages) >= 10 and (age_max - age_min) >= 25.0 and n_donors >= 5:
            role = "trend_eligible"
        else:
            role = "ceiling_only"

        confounds = []
        insts = {str(s.get("sequencer") or s.get("instrument") or "").strip() for s in items if str(s.get("sequencer") or s.get("instrument") or "").strip()}
        if role == "trend_eligible" and n_donors <= 6:
            confounds.append("low_donor_n")
        if mod != "bulk" and len(insts) >= 2:
            confounds.append("sequencer_by_donor")
        if any(s.get("wga") for s in items):
            confounds.append("wga")
        if any(_disease_arm_of(s) != "normal" for s in items):
            confounds.append("disease_arm")
        if any(
            s.get("cultured_cells")
            or any(w in f"{s.get('tissue') or ''} {s.get('study_title') or ''}".lower() for w in ("hcasmc", "cultured", "n-ethyl-n-nitrosourea"))
            for s in items
        ):
            confounds.append("cultured_cells")
        if role == "ont_uncalibrated":
            confounds.append("ont_no_duplex")

        rows.append({
            "study": study,
            "label": f"{study} · {tissue} ({mod})",
            "tissue": tissue,
            "modality": mod,
            "role": role,
            "n_done": len(done_items),
            "n_plan": len(items),
            "n_donors": n_donors,
            "n_donors_done": n_donors_done,
            "age_min": age_min,
            "age_max": age_max,
            "done_ages": done_ages,
            "n_eff_70": ne70,
            "confounds": confounds,
        })

    role_order = {"trend_eligible": 0, "ceiling_only": 1, "sensitivity_only": 2, "ont_uncalibrated": 3, "bulk_clonal_lane": 4, "unaged_single_cell": 5, "unaged_bulk": 6}
    rows.sort(key=lambda r: (role_order.get(r["role"], 9), -r["n_plan"], r["study"]))
    return rows


def _build_bulk_lane(samples, transfers, by_contig, all_sample_by_name):
    """Method B3: Dedicated Bulk Clonal-Sweep Lane for aged bulk WGS runs (strictly separated from single-cell ceilings)."""
    bulk_aged_done = [
        s for s in samples
        if _is_done_sample(s) and not _is_control_sample(s)
        and _sample_mod(s) == "bulk" and _sample_age(s) is not None
    ]
    bulk_names = {s["name"] for s in bulk_aged_done}
    bulk_studies = {str(s.get("study") or "") for s in bulk_aged_done if s.get("study")}

    hits = []
    for tr in transfers:
        c = _lookup_contig(by_contig, tr.get("virus") or "")
        if not _is_tier12_nonviral_bio(tr, c):
            continue
        if _is_cross_donor_shared(tr, all_sample_by_name):
            continue
        b_samps = [sn for sn in (tr.get("samples") or []) if sn in bulk_names]
        if not b_samps:
            continue
        vaf = tr.get("vaf")
        if not isinstance(vaf, (int, float)) or isinstance(vaf, bool) or not math.isfinite(vaf):
            vaf = None
        bp = tr.get("breakpoint") or {}
        hits.append({
            "id": tr.get("id"),
            "tier": tr.get("tier"),
            "virus": tr.get("virus") or "",
            "label": c.get("label") or tr.get("virus") or "",
            "chr": tr.get("chr") or "",
            "pos": bp.get("recipient") if bp.get("recipient") is not None else tr.get("start"),
            "genes": tr.get("genes") or "",
            "where": tr.get("where") or "",
            "samples": b_samps,
            "ages": [round(_sample_age(all_sample_by_name[sn]), 1) for sn in b_samps if sn in all_sample_by_name and _sample_age(all_sample_by_name[sn]) is not None],
            "vaf": round(float(vaf), 4) if vaf is not None else None,
        })

    return {
        "n_samples_aged": len(bulk_aged_done),
        "n_studies": len(bulk_studies),
        "foreign_k_tier12": len(hits),
        "vaf_available": any(h["vaf"] is not None for h in hits),
        "hits": hits,
    }


def _compute_locus_selection(transfers, by_contig, all_sample_by_name, n_eff_map, age_by_s, med_cohort_age):
    """Method B2: Exact GENCODE v50 + gnomAD v4.1 LOEUF purifying-selection test (hard-gated at k >= 30)."""
    bin_defs = (
        ("essential_coding_ccre", "Constrained exons (LOEUF <= 0.35 / pLI >= 0.90)", GENCODE_V50_FRACS["essential_coding_ccre"]),
        ("nonessential_exon", "Other GENCODE exons", GENCODE_V50_FRACS["nonessential_exon"]),
        ("harmless_intron", "Introns", GENCODE_V50_FRACS["harmless_intron"]),
        ("harmless_intergenic", "Intergenic", GENCODE_V50_FRACS["harmless_intergenic"]),
    )
    sc_primary_names = {
        sn for sn, s in all_sample_by_name.items()
        if _is_done_sample(s) and not _is_control_sample(s) and _is_normal_arm(s) and n_eff_map.get(sn, 0.0) > 0.0
    }

    f_bins = Counter()
    h_bins = Counter()
    ch_excluded = 0
    y_ess = y_tot = o_ess = o_tot = 0

    for tr in transfers:
        c = _lookup_contig(by_contig, tr.get("virus") or "")
        ck = canonical_kind(c.get("kind"), c.get("info"))
        if ck == "human_te_control":
            if (not _is_pass_p12(tr) or tr.get("mechanism_class") in ("chimera_artifact", "human_paralog")
                    or tr.get("is_vector") or tr.get("is_control") or _is_lab_tool(tr, c) or is_numt_paralog(tr, c)):
                continue
        elif not _is_tier12_nonviral_bio(tr, c):
            continue
        if ck != "human_te_control" and _is_cross_donor_shared(tr, all_sample_by_name):
            continue
        t_samps = [sn for sn in (tr.get("samples") or []) if sn in sc_primary_names]
        if not t_samps:
            continue
        comp = _locus_compartment(tr)
        if comp == "ch_driver":
            if ck != "human_te_control":
                ch_excluded += 1
            continue
        if ck == "human_te_control":
            h_bins[comp] += 1
        else:
            f_bins[comp] += 1
            s_ages = [age_by_s[sn] for sn in t_samps if age_by_s.get(sn) is not None]
            if s_ages:
                mean_a = sum(s_ages) / len(s_ages)
                if mean_a < med_cohort_age:
                    y_tot += 1
                    if comp == "essential_coding_ccre":
                        y_ess += 1
                else:
                    o_tot += 1
                    if comp == "essential_coding_ccre":
                        o_ess += 1

    n_sel_hits = sum(f_bins.values())
    n_h_hits = sum(h_bins.values())
    powered = n_sel_hits >= MIN_LOCUS_HITS
    bins_out = []
    for bkey, blabel, frac in bin_defs:
        obs = f_bins[bkey]
        exp = round(n_sel_hits * frac, 2)
        rr = round(obs / exp, 3) if exp > 0 and powered else None
        h_rr = round(h_bins[bkey] / (n_h_hits * frac), 3) if n_h_hits >= 10 and frac > 0 else None
        p_bin = round(binomial_two_sided_p(obs, n_sel_hits, frac, exact=True), 5) if powered else None
        bins_out.append({
            "key": bkey,
            "label": blabel,
            "genome_frac": frac,
            "genome_bp": GENCODE_V50_BP[bkey],
            "obs": obs,
            "exp": exp,
            "rr_foreign": rr,
            "ci95_foreign": None,
            "rr_endog_te": h_rr,
            "ci95_endog_te": None,
            "p_adj": p_bin,
        })

    ess_obs = f_bins["essential_coding_ccre"]
    noness_obs = f_bins["nonessential_exon"]
    harm_obs = f_bins["harmless_intron"] + f_bins["harmless_intergenic"]
    exp_ess_frac = GENCODE_V50_FRACS["essential_coding_ccre"]
    exp_harm_frac = GENCODE_V50_FRACS["harmless_intron"] + GENCODE_V50_FRACS["harmless_intergenic"]

    or_ess = None
    or_ci95 = None
    p_value = None
    if powered and harm_obs > 0 and exp_ess_frac > 0:
        raw_or = (ess_obs / harm_obs) / (exp_ess_frac / exp_harm_frac)
        or_ess = round(raw_or, 3)
        p_cond = exp_ess_frac / (exp_ess_frac + exp_harm_frac)
        p_value = round(binomial_two_sided_p(ess_obs, ess_obs + harm_obs, p_cond, exact=True), 5)
        if ess_obs > 0 and raw_or > 0:
            se = math.sqrt((1.0 / ess_obs) + (1.0 / harm_obs))
            log_or = math.log(raw_or)
            or_ci95 = [round(math.exp(log_or - 1.96 * se), 3), round(math.exp(log_or + 1.96 * se), 3)]

    # Within-coding essential vs non-essential exon test (partially matches open-chromatin accessibility)
    tot_exon_obs = ess_obs + noness_obs
    within_exon_or = None
    within_exon_p = None
    if powered and tot_exon_obs >= 5:
        if noness_obs > 0:
            within_exon_or = round(
                (ess_obs / noness_obs) / (WITHIN_EXON_ESSENTIAL_FRAC / (1.0 - WITHIN_EXON_ESSENTIAL_FRAC)),
                3,
            )
        within_exon_p = round(binomial_two_sided_p(ess_obs, tot_exon_obs, WITHIN_EXON_ESSENTIAL_FRAC, exact=True), 5)

    # Young vs Old essential-exon shift (depletion intensifying with age)
    shift_or = None
    shift_p = None
    if powered and y_tot >= 5 and o_tot >= 5:
        y_non = y_tot - y_ess
        o_non = o_tot - o_ess
        shift_p = round(fisher_exact_two_sided_p(o_ess, o_non, y_ess, y_non), 5)
        if y_ess > 0 and o_non > 0:
            shift_or = round((o_ess * y_non) / (y_ess * o_non), 3)
        elif o_ess == 0 and y_ess > 0:
            shift_or = 0.0

    return {
        "powered": powered,
        "min_hits_required": MIN_LOCUS_HITS,
        "n_hits": n_sel_hits,
        "adjustment": (
            "Exact GENCODE v50 ungapped hg38 base-pair null with within-exon constrained-vs-other "
            "comparison and young-vs-old shift; excludes 26 blood-clone cancer genes. "
            "No ATAC-seq or mappability covariate model is applied."
        ),
        "essential_set": (
            f"gnomAD v4.1 constrained genes (LOEUF <= 0.35 or pLI >= 0.90; {LOEUF_CONSTRAINED_COUNT:,} HGNC symbols) "
            "intersected with GENCODE v50 exons"
        ),
        "ch_drivers_excluded": {"count": ch_excluded, "or": None, "ci95": None, "p": None},
        "or_essential_vs_harmless": or_ess,
        "or_ci95": or_ci95,
        "p_value": p_value,
        "within_exon": {
            "essential_obs": ess_obs,
            "nonessential_obs": noness_obs,
            "total_exon_obs": tot_exon_obs,
            "expected_essential_frac": WITHIN_EXON_ESSENTIAL_FRAC,
            "or_essential_vs_nonessential": within_exon_or,
            "p_value": within_exon_p,
        },
        "young_vs_old_shift": {
            "age_split_years": round(med_cohort_age, 1),
            "young_essential": y_ess,
            "young_total": y_tot,
            "old_essential": o_ess,
            "old_total": o_tot,
            "or_old_vs_young": shift_or,
            "p_value": shift_p,
        },
        "bins": bins_out,
    }


def _build_disease_arm_sensitivity(samples, transfers, by_contig, all_sample_by_name, target_n_eff_70=600.0):
    """Summarizes quarantined non-normal / chemotherapy arms separately from primary healthy-ageing KPIs."""
    non_normal = [s for s in samples if not _is_control_sample(s) and not _is_normal_arm(s)]
    groups = defaultdict(list)
    for s in non_normal:
        groups[(_disease_arm_of(s), str(s.get("study") or "unknown"), _sample_mod(s))].append(s)

    arms_out = []
    for (arm, study, mod), items in sorted(groups.items()):
        done_items = [s for s in items if _is_done_sample(s)]
        gk, _, _, _, _ = _compute_slice_kpis(
            items, transfers, by_contig, all_sample_by_name,
            target_n_eff_70=target_n_eff_70, include_non_normal=True,
        )
        arms_out.append({
            "disease_arm": arm,
            "study": study,
            "modality": mod,
            "n_samples_done": len(done_items),
            "n_samples_plan": len(items),
            "n_donors": len({biological_donor_id(s) for s in items}),
            "n_eff_70": gk["n_eff_70"],
            "foreign_k": gk["foreign_k"],
            "neg_ctrl_k": gk["neg_ctrl_k"],
            "ub95_70": gk["ub95_70"],
            "ub95_70_lethal_adj": gk["ub95_70_lethal_adj"],
        })

    all_kpis, _, _, _, _ = _compute_slice_kpis(
        samples, transfers, by_contig, all_sample_by_name,
        target_n_eff_70=target_n_eff_70, include_non_normal=True,
    )
    return {
        "quarantined_samples_plan": len(non_normal),
        "quarantined_samples_done": sum(1 for s in non_normal if _is_done_sample(s)),
        "non_normal_arms": arms_out,
        "all_arms_kpis": {
            "n_eff_70": all_kpis["n_eff_70"],
            "n_eff_70_clonal": all_kpis["n_eff_70_clonal"],
            "n_eff_70_direct_lr": all_kpis["n_eff_70_direct_lr"],
            "n_samples_aged": all_kpis["n_samples_aged"],
            "foreign_k": all_kpis["foreign_k"],
            "neg_ctrl_k": all_kpis["neg_ctrl_k"],
            "ub95_70": all_kpis["ub95_70"],
            "ub95_70_lethal_adj": all_kpis["ub95_70_lethal_adj"],
        },
    }


def compute_ageing(doc, target_n_eff_70=600.0):
    """Computes the canonical `results['ageing']` dict (`schema_version: 2`) from a Wallaby results document."""
    samples = doc.get("samples") or []
    transfers = doc.get("transfers") or []
    contigs = (doc.get("donor") or {}).get("contigs") or []
    by_contig = {c["name"]: c for c in contigs if isinstance(c, dict) and c.get("name")}
    all_sample_by_name = {s["name"]: s for s in samples if isinstance(s, dict) and s.get("name")}

    # Calibration check: Wave 0 viral baselines + honestly scoped MEI recall + label-blind neg-ctrl floor
    recalls = [
        float(s["longread_summary"]["germline_mei_recall"])
        for s in samples
        if isinstance((s.get("longread_summary") or {}).get("germline_mei_recall"), (int, float))
        and not isinstance((s.get("longread_summary") or {}).get("germline_mei_recall"), bool)
    ]
    mei_recall = round(sum(recalls) / len(recalls), 4) if recalls else None
    mei_pass = bool(mei_recall is not None and mei_recall >= 0.85)
    viral_ctrl_samples = {
        s["name"] for s in samples
        if _is_control_sample(s) and _is_done_sample(s)
    }
    viral_hits = sum(
        1 for tr in transfers
        if (tr.get("tier") or 5) <= 2
        and canonical_kind((c := _lookup_contig(by_contig, tr.get("virus") or "")).get("kind"), c.get("info")) == "virus"
        and any(sn in viral_ctrl_samples for sn in (tr.get("samples") or []))
    )
    viral_ok = bool(viral_hits >= 1) if viral_ctrl_samples else False

    lr_done = [s for s in samples if s.get("longread_summary")]
    lr_fp_rates = [float(s["longread_summary"].get("neg_ctrl_k", 0) or 0) for s in lr_done]
    single_mol_fp = round(sum(lr_fp_rates) / len(lr_fp_rates), 5) if lr_fp_rates else None
    mei_hits_total = sum(int((s.get("longread_summary") or {}).get("germline_mei_hits") or 0) for s in lr_done)

    kpis, n_eff_map, foreign_tr_by_s, neg_by_s, human_te_by_s = _compute_slice_kpis(
        samples, transfers, by_contig, all_sample_by_name, target_n_eff_70=target_n_eff_70
    )

    # Require >=85% MEI recall only when a truth BED actually produced recall measurements
    mei_required = bool(recalls)
    mei_scope = "longread" if recalls else ("longread_no_truth" if lr_done else "longread_pending")

    paired_strata, upper_bound_only, pooled_f, pooled_h, mh_rr, mh_p = _build_strata_and_trends(
        samples, n_eff_map, foreign_tr_by_s, neg_by_s, human_te_by_s
    )

    kpis["n_studies_paired"] = len(paired_strata)
    if pooled_f is not None:
        kpis["slope_per_10y"] = pooled_f["slope_per_10y"]
        kpis["slope_ci95"] = pooled_f["ci95"]
        kpis["slope_p"] = pooled_f["score_p"]
        kpis["score_stat"] = pooled_f["score_stat"]
        kpis["score_p"] = pooled_f["score_p"]
    kpis["mh_rr"] = mh_rr
    kpis["mh_p"] = mh_p

    human_te_slope = pooled_h["slope_per_10y"] if pooled_h is not None else None
    human_te_p = pooled_h["score_p"] if pooled_h is not None else None
    kpis["endog_te_slope_10y"] = human_te_slope

    cal = {
        "passed": bool(viral_ok and (mei_pass if mei_required else True)),
        "germline_mei_recall": mei_recall,
        "germline_mei_pass": mei_pass,
        "germline_mei_required": mei_required,
        "germline_mei_hits_total": mei_hits_total,
        "mei_scope": mei_scope,
        "viral_pos_ctrl_ok": viral_ok,
        "neg_ctrl_raw_k": kpis["neg_ctrl_raw_k"],
        "neg_ctrl_floor_ok": bool(kpis["neg_ctrl_raw_k"] == 0),
        "single_mol_neg_fp_per_sample": single_mol_fp,
        "human_te_age_slope_10y": human_te_slope,
        "human_te_p": human_te_p,
    }
    verdict_core = _verdict_from(kpis, cal, len(paired_strata))

    # Live monotonic filtering funnel: [total_transfers, tier12_all, tier12_nonviral_bio, single_cell_aged, de_novo_somatic_k]
    sc_aged_names = {
        s["name"] for s in samples
        if _is_done_sample(s) and not _is_control_sample(s) and _is_normal_arm(s)
        and _sample_age(s) is not None and n_eff_map.get(s["name"], 0.0) > 0.0
    }
    f_total = len(transfers)
    f_tier12 = 0
    f_nonviral = 0
    f_sc_aged = 0
    f_denovo = 0
    below_cohort_fwer = 0
    for tr in transfers:
        is_p12 = (tr.get("disposition") == "pass" and tr.get("ev_grade") in ("P1", "P2")) if tr.get("disposition") else ((tr.get("tier") or 5) <= 2)
        if is_p12:
            if tr.get("disposition") == "pass" and tr.get("coh_sig") is False:
                if any(sn in sc_aged_names for sn in (tr.get("samples") or [])):
                    below_cohort_fwer += 1
                continue
            f_tier12 += 1
            c = _lookup_contig(by_contig, tr.get("virus") or "")
            if _is_tier12_nonviral_bio(tr, c):
                f_nonviral += 1
                if any(sn in sc_aged_names for sn in (tr.get("samples") or [])):
                    f_sc_aged += 1
                    if not _is_cross_donor_shared(tr, all_sample_by_name):
                        f_denovo += 1
    funnel = [f_total, f_tier12, f_nonviral, f_sc_aged, f_denovo]
    batch_age_confound = _batch_age_confounds(samples)

    # Power curve points on log-spaced n_eff_70
    grid = [1, 2, 5, 10, 20, 36, 60, 100, 150, 250, 353, 500, 600, 800, 1000, 1500, 2000]
    curve_pts = []
    k0 = kpis["foreign_k"]
    b0 = kpis["neg_ctrl_k"]
    for ne in grid:
        ub, ub15, ub50, _ = _poisson_ub_for(k0, b0, float(ne))
        curve_pts.append({
            "n_eff_70": float(ne),
            "ub95_70": ub,
            "ub95_70_lethal_adj": ub15,
            "ub95_70_lethal_50": ub50,
        })

    done_aged_nonctrl = [
        s for s in samples
        if _is_done_sample(s) and not _is_control_sample(s) and _is_normal_arm(s) and _sample_age(s) is not None
    ]
    by_mod = []
    tot_ne70 = max(1e-9, kpis["n_eff_70"])
    for mod in ("clonal", "hifi", "ont", "bulk"):
        ms = [s for s in done_aged_nonctrl if _sample_mod(s) == mod]
        ne_m = round(sum(n_eff_map.get(s["name"], 0.0) * _sample_age(s) for s in ms) / 70.0, 2)
        by_mod.append({
            "mod": mod,
            "samples": len(ms),
            "n_eff_70": ne_m,
            "share_pct": round(100.0 * ne_m / tot_ne70, 1) if kpis["n_eff_70"] > 0 else 0.0,
            "scope": MODALITY_SCOPES[mod],
        })

    # Locus selection (Method B2)
    age_by_s = {s["name"]: _sample_age(s) for s in samples if isinstance(s, dict) and s.get("name")}
    known_ages = sorted(a for a in age_by_s.values() if a is not None)
    med_cohort_age = known_ages[len(known_ages) // 2] if known_ages else 50.0
    locus_sel = _compute_locus_selection(transfers, by_contig, all_sample_by_name, n_eff_map, age_by_s, med_cohort_age)

    # Bulk Clonal-Sweep Lane (Method B3)
    bulk_lane = _build_bulk_lane(samples, transfers, by_contig, all_sample_by_name)

    # Disease / post-chemo arm sensitivity (quarantined from primary healthy-ageing KPIs)
    sensitivity = _build_disease_arm_sensitivity(
        samples, transfers, by_contig, all_sample_by_name, target_n_eff_70=target_n_eff_70
    )

    # Planned + done study coverage swimlane (true biological donor clustering)
    study_coverage = _build_study_coverage(samples, n_eff_map)

    # 5 x 6 Mechanism x Donor audit matrix (all tiers, descriptive)
    all_mat = [[0] * len(CANONICAL_KINDS) for _ in MECH_ROWS]
    y_mat = [[0] * len(CANONICAL_KINDS) for _ in MECH_ROWS]
    o_mat = [[0] * len(CANONICAL_KINDS) for _ in MECH_ROWS]
    row_idx = {r: i for i, r in enumerate(MECH_ROWS)}
    col_idx = {c: i for i, c in enumerate(CANONICAL_KINDS)}
    for tr in transfers:
        c = _lookup_contig(by_contig, tr.get("virus") or "")
        mc = tr.get("mechanism_class") or "unresolved"
        if is_numt_paralog(tr, c):
            mc = "human_paralog"
        ri = row_idx.get(mc, row_idx["unresolved"])
        ck = canonical_kind(c.get("kind"), c.get("info"))
        ci = col_idx.get(ck, col_idx["bacterial_mge"])
        all_mat[ri][ci] += 1
        s_ages = [age_by_s[sn] for sn in (tr.get("samples") or []) if age_by_s.get(sn) is not None]
        if s_ages:
            if min(s_ages) < med_cohort_age:
                y_mat[ri][ci] += 1
            if max(s_ages) >= med_cohort_age:
                o_mat[ri][ci] += 1

    # Modality slices for instant client-side switching
    slices = {"all": {"verdict": dict(verdict_core), "kpis": kpis}}
    for mod in ("clonal", "hifi", "ont", "bulk"):
        ms = [s for s in samples if _sample_mod(s) == mod]
        if ms:
            mk, mne, mf_tr, mn_s, mh_s = _compute_slice_kpis(
                ms, transfers, by_contig, all_sample_by_name, target_n_eff_70=target_n_eff_70
            )
            m_paired, _, m_pf, m_ph, m_rr, m_mp = _build_strata_and_trends(ms, mne, mf_tr, mn_s, mh_s)
            mk["n_studies_paired"] = len(m_paired)
            if m_pf is not None:
                mk["slope_per_10y"] = m_pf["slope_per_10y"]
                mk["slope_ci95"] = m_pf["ci95"]
                mk["slope_p"] = m_pf["score_p"]
                mk["score_stat"] = m_pf["score_stat"]
                mk["score_p"] = m_pf["score_p"]
            mk["mh_rr"] = m_rr
            mk["mh_p"] = m_mp
            mk["endog_te_slope_10y"] = m_ph["slope_per_10y"] if m_ph is not None else None
            # Modality-specific calibration gate matches global rule (mei_required guards HiFi/ONT without a truth BED)
            m_cal = dict(cal)
            m_cal["passed"] = bool(viral_ok and (mei_pass if (mei_required and mod in ("hifi", "ont")) else True))
            mv = _verdict_from(mk, m_cal, len(m_paired))
            slices[f"mod:{mod}"] = {"verdict": mv, "kpis": mk}

    return {
        "schema_version": SCHEMA_VERSION,
        "verdict": {
            **verdict_core,
            "thresh_driver": THRESH_DRIVER,
            "thresh_minor": THRESH_MINOR,
            "p_lethal_default": P_LETHAL_DEFAULT,
            "survivorship_caveat": SURVIVORSHIP_CAVEAT,
        },
        "calibration": cal,
        "kpis": kpis,
        "funnel": funnel,
        "below_cohort_fwer": below_cohort_fwer,
        **({"batch_age_confound": batch_age_confound} if batch_age_confound else {}),
        "bulk_lane": bulk_lane,
        "sensitivity": sensitivity,
        "study_coverage": study_coverage,
        "slices": slices,
        "paired_strata": paired_strata,
        "upper_bound_only_strata": upper_bound_only,
        "power_curve": {
            "x_axis": "n_eff_70",
            "thresh_driver": THRESH_DRIVER,
            "thresh_minor": THRESH_MINOR,
            "benchmarks": BENCHMARKS,
            "points": curve_pts,
            "current": {
                "n_eff_70": kpis["n_eff_70"],
                "k_obs": kpis["foreign_k"],
                "ub95_70": kpis["ub95_70"],
                "ub95_70_lethal_adj": kpis["ub95_70_lethal_adj"],
                "ub95_70_lethal_50": kpis["ub95_70_lethal_50"],
                "n_eff_60plus": kpis["n_eff_60plus"],
                "k_obs_60plus": kpis["foreign_k_60plus"],
                "ub95_60plus": kpis["ub95_60plus"],
                "ub95_60plus_lethal_adj": kpis["ub95_60plus_lethal_adj"],
                "ub95_60plus_lethal_50": kpis["ub95_60plus_lethal_50"],
            },
            "target": {
                "n_eff_70": float(target_n_eff_70),
                "ub95_70": round(garwood_poisson_ub(0) / target_n_eff_70, 5),
                "ub95_70_lethal_adj": round(garwood_poisson_ub(0) / target_n_eff_70 / (1.0 - P_LETHAL_DEFAULT), 5),
                "ub95_70_lethal_50": round(garwood_poisson_ub(0) / target_n_eff_70 / 0.50, 5),
            },
            "by_modality": by_mod,
        },
        "locus_selection": locus_sel,
        "mechanism_matrix": {
            "rows": list(MECH_ROWS),
            "cols": list(CANONICAL_KINDS),
            "all": all_mat,
            "young": y_mat,
            "old": o_mat,
        },
    }
