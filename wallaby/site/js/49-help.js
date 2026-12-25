// 49-help: how to read the pages: the evidence levels with their rules, the cautions, the words, the keys. Each is also said where it is first met.

// What each caution means, the engine's first (wallaby/rank.py: `warn`) and then those that the page's checks add (13-checks.js). The short name of each is in `cautionWord`.
const CAUTION_HELP = [
  ["unresolved", "The exact join is not read through, so the place is known only to within the stretch that the reads cover."],
  ["single_fragment", "The best join rests on one fragment."],
  ["short_overhang", "The join is not read through on its own: no read runs 35 or more bases into each genome, with 30 or more of them bases that only that genome explains (the bases that both genomes share at the join say nothing of either). The same few bases match by chance or by resemblance, however many reads there are. Such a join cannot make a call confirmed, and it makes one probable only through 5 or more pairs that count. (Results made before 2026-12-25 used the word only of a join with hardly a pair across it.)"],
  ["short_mates", "Too few of the read pairs can be shown to count. A pair counts when its stored reads show a human mate of 30 or more bases at the place and a donor mate of 30 or more; a stretch of 21 bases is found in the genome by chance, and then the mate lies elsewhere. Copies of one molecule count once."],
  ["donor_absent", "A sample that shows the place has more than twice as many fragments of the donor here as reads that match the donor well. A sample cannot hold an insertion of a donor it does not have, so what the place shows there is not one."],
  ["held", "The engine's earlier rule called this confirmed or probable, and its checks or artifact gate (short overhang, too few pairs, missing donor, lab vector, negative control, chrM, unplaced scaffold, <50% unique reads, masked donor patch, or known human TE site) lowered it to possible. Its reads are kept for audit, and it sorts after non-held calls with as many failed checks."],
  ["one_sided", "Only one end of the insertion was found."],
  ["duplicates", "Many reads are copies of the same molecules."],
  ["could_be_chance", "This many fragments is within what chance gives in a sample with this much stray donor DNA."],
  ["low_uniqueness", "Fewer than half of its fragments place uniquely in the host genome (repeat pile-up): held back at Possible even when a join is resolved."],
  ["shared_donor_end", "The same donor base is joined to many places of the genome in a sample: a stretch at the end of the donor that matches the genome in many places gives this, and so does an insertion that was copied."],
  ["shared_junction", "The same join, to the base, shows in several samples: check for a shared origin or contamination."],
  ["short_donor_overhang", "No read runs 35 or more bases into the donor at the best join: the same few bases match by chance or by resemblance. (The page's own words, for results whose engine did not say it.)"],
  ["short_host_overhang", "No read runs 35 or more bases into the host genome at the best join. (The page's own words, as above.)"],
  ["few_split_reads", "Under 1 in 10 of its fragments is a split read: most of the evidence is pairs, which a repeat can give."],
  ["pairs_one_stretch", "The pairs that span it lie on under 35 bases of the donor: too little to say that DNA joined here."],
  ["recurs_like_repeat", "No join is read through, and the same place shows in 5 or more samples: this recurs like a repeat."],
  ["mitochondrial", "On the mitochondrial genome (chrM/MT), whose DNA cross-maps to many viruses and transposons: not a nuclear insertion; held back at Possible."],
  ["unplaced_contig", "On an unplaced, alternate, or decoy scaffold (chrUn, *_random, *_alt, *_fix, chrEBV): held back at Possible so Confirmed and Probable hold nuclear-chromosome candidates only."],
  ["masked_patch", "Reads span only a short host segment enclosed by donor matches with no flanking host pairs: hallmark of a masked repeat patch inside the donor rather than an insertion; held back at Possible."],
  ["clipped_mates", "Most human-side matches of these unresolved pairs are clipped on both ends (e.g. 30S30M91S): hallmark of a short embedded cross-match inside foreign/bacterial reads rather than a full human mate; held back at Possible."],
  ["other_species", "The donor is an element of another species that is not a tool for human cells: contamination or a look-alike."],
  ["long_homology", "The two genomes share more than 10 bases at the join (10 or fewer are usual for a join made by the cell)."],
  ["wide_gap", "The two ends lie more than 25 bases apart on the host."],
  ["lab_vector", "Matches a lab vector, adapter, or plasmid-backbone decoy (engineered construct or carry-over, not a natural transfer); held back at Possible."],
  ["strand_bias", "Strong strand imbalance among distinct human-side fragments (binomial p < 0.001) on a two-sided integration where both flanks should balance: check for alignment or library bias."],
  ["organism_background", "Bulk DNA from the donor element's source organism was detected in the sample: likely contamination rather than horizontal transfer."],
  ["known_human_te_site", "The breakpoint lies inside or within 500 bp of a known human reference transposon (UCSC RepeatMasker): shared_te sites inside human repeats are held back at Possible."],
  ["negative_control", "Matches a non-human eukaryotic negative-control TE (plant, insect, or worm): expected absent from human DNA; held back at Possible."],
];

function howItWorksCard(host) {
  const steps = [
    ["1. Stream & gate", "Reads stream straight from SRA/FASTQ through a fast k-mer gate that drops the ~99% of pairs with no donor k-mer (CPU or RTX 5080 GPU for large libraries)."],
    ["2. Donor align", "Surviving pairs are trimmed with fastp and aligned to the masked donor panel with bwa (-T 20) to preserve short 20–29 bp junction overhangs."],
    ["3. Human align", `Only donor-touching pairs align to ${host} (no chrEBV decoy), making donor-first alignment lossless and ~10× faster.`],
    ["4. Evidence & rank", "Chimeric (split) reads and hybrid pairs collapse exact PCR copies, test against sample noise, fingerprint TSDs/termini, and rank across studies."],
  ];
  const defenses = [
    ["Shared-sequence masking", "Every donor 25-mer shared with hg38 + T2T-CHM13v2 is masked to N on viruses, bacterial-only TEs, vectors, and controls (0 shared 25-mers remain)."],
    ["Confirmed/Probable artifact gate", "Lab vectors/adapters (lab_vector, including internal breaks in vector-risk elements), negative controls (negative_control), mitochondrial hits (chrM/MT), unplaced/alt/decoy scaffolds (chrUn/*_random/*_alt), repeat pile-ups (<50% unique fragments, even when resolved), masked donor repeat patches (masked_patch), double-clipped unresolved host mates (clipped_mates), and shared_te inside known human RepeatMasker sites are held back at Tier 3 (Possible, reads kept for audit) so Confirmed & Probable hold only genuine nuclear-genome candidates."],
    ["Vector-priority split-vote", "Homologous plasmids/adapters sharing a cassette (such as Tn3/bla AmpR across pUC19, pT2_SB, and pBluescript) are pooled and attributed to the lab-vector decoy sink rather than a bacterial transposon."],
    ["Strict tier & presence checks", "Confirmed/Probable require ≥35 bp read reach (≥30 unique bases), ≥30 bp human+donor mates, PCR dedup (×N), E-value significance, and donor presence (score ≥30) in every sample showing the place."],
    ["TSD & termini proof", "True transposition leaves family-specific TSDs (e.g. 5 bp HIV-1/phage Mu, 9 bp Tn5/Tn10/IS1, 8 bp IS26) at exact TIR/LTR ends; internal breaks are flagged."],
    ["Multi-contig reads & WGS depth", "A heterozygous integration at ~30× diploid WGS typically shows ~12–18× junction fragments (half diploid depth). When reads align across homologous donor sequences, each match names its donor contig in the reads view."],
  ];
  return h("section", { class: "block how-card", id: "how-it-works" },
    h("header", null, h("h2", null, "How Wallaby works (in 60 seconds)")),
    h("div", { class: "how-steps" }, steps.map(([title, text]) => h("div", { class: "how-step" }, h("b", null, title), h("p", null, text)))),
    h("h3", null, "False-positive defenses"),
    h("dl", { class: "words how-def" }, defenses.flatMap(([k, v]) => [h("dt", null, k), h("dd", null, v)])),
    h("h3", null, "Ranking order"),
    h("p", null, "Tiers 1–4 reflect evidence strength (rules below); artifacts and held-back calls cap at Tier 3 (Possible). Default view orders by: ",
      bold("reads stored"), " → ", bold("join read through"), " → ", bold("fewest failed checks"), " → ", bold("not held back"),
      " → ", bold("tier"), " → ", bold("independent studies (BioProjects)"), " → ", bold("fragments"),
      ". ", h("a", { href: listHref({ order: "engine" }) }, "Switch to engine order"), "."));
}

function viewHelp(route) {
  const host = HOST(), part = route.query.get("part"), root = h("div", { class: "stack prose" });
  root.append(pageHead("How it works & evidence guide", "Succinct summary of mapping, false-positive defenses, ranking, and how to read the site."));
  root.append(howItWorksCard(host));
  root.append(block("The path through the results", { id: "path" }, h("ol", { class: "how" },
    h("li", null, bold("Overview "), "shows Genes × Donors, BioProject-grouped Groups × Donors (with donor/sample hover metadata), Chromosomes, Hotspots, and the sortable insertions table."),
    h("li", null, bold("Reads "), `opens when you click a row. The graph lays the reads out as ${upper(host)} | Donor | ${upper(host)}. Two more views pile the same reads up on the ${host} genome alone (Reads at locus) and on the donor alone (Reads mapped to donor).`),
    h("li", null, bold("Samples "), "(with Quality Control subtab) and ", bold("Donors "), "(with All Donors × Samples subtab) inspect each sample and each virus, transposon, or lab vector."))));
  root.append(block("The evidence levels", { id: "evidence" }, h("p", null, "The level says how sure the reads make us, using all the samples together. It is never proof: chance is one way to be wrong, and a stretch of ", host, " DNA that resembles the donor is another. The cautions on the page of an insertion name what speaks against it."),
    h("dl", { class: "levels" }, TIERS.flatMap(info => [h("dt", null, evidence(info.tier)), h("dd", null, info.rule ? `${upper(info.rule)}.` : "")])),
    h("p", { class: "note" }, "These are the engine's own rules. In them, a split read is a chimeric read, and a read pair that spans the join is a hybrid pair.")));
  root.append(block("The cautions", { id: "cautions" }, h("p", null, "A caution says what speaks against an insertion: a short name in the table, the full sentence on the page of the insertion. The engine writes most of them; the page adds “held back”, which the engine's own mark on a call says, and those where its own checks fail. Calls lowered from confirmed or probable by the engine's checks or artifact gate (overhang, counted pairs, donor presence, vectors, controls, chrM/unplaced scaffolds, low uniqueness, masked donor patches, or known human TE sites) are marked held back."),
    h("dl", { class: "words" }, CAUTION_HELP.flatMap(([code, text]) => [h("dt", null, upper(cautionWord(code))), h("dd", null, text)]))));
  root.append(block("The words", { id: "words" }, h("dl", { class: "words" }, Object.values(GLOSSARY).flatMap(([word, text]) => [h("dt", null, word), h("dd", null, text)]))));
  root.append(block("Keys", { id: "keys" }, h("dl", { class: "keylist" }, [["/", "Search for a gene, a place, a sample, a donor or a locus ID"], ["j  k", "The next and the previous insertion, in the order of the list"], ["↑  ↓", "In a reads graph that has the focus: go through the read pairs"], ["←  →", "In a chart that has the focus: go from mark to mark"], ["Esc", "Close what is open"], ["?", "This list"]]
    .flatMap(([keys, text]) => [h("dt", null, keys.split("  ").map(key => h("kbd", null, key))), h("dd", null, text)]))));
  if (META.summary) root.append(block("The run in the engine's own words", { id: "engine" }, h("p", null, bold(tidyChance(META.headline ?? "")), ". ", tidyChance(META.summary))));
  if (part) later(() => $(part)?.scrollIntoView({ block: "start", behavior: "instant" }));
  return finish("How to read these pages", root, "help");
}
