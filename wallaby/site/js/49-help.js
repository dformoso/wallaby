// 49-help: how to read the pages: the evidence levels with their rules, the cautions, the words, the keys. Each is also said where it is first met.

// What each caution means, the engine's first (wallaby/rank.py: `warn`) and then those that the page's checks add (13-checks.js). The short name of each is in `cautionWord`.
const CAUTION_HELP = [
  ["unresolved", "The exact join is not read through, so the place is known only to within the stretch that the reads cover."],
  ["single_fragment", "The best join rests on one fragment."],
  ["short_overhang", "The join is not read through on its own: no read runs 35 or more bases into each genome, with 30 or more of them bases that only that genome explains (the bases that both genomes share at the join say nothing of either). The same few bases match by chance or by resemblance, however many reads there are. Such a join cannot make a call confirmed, and it makes one probable only through 5 or more pairs that count. (Results made before 2026-12-25 used the word only of a join with hardly a pair across it.)"],
  ["short_mates", "Too few of the read pairs can be shown to count. A pair counts when its stored reads show a human mate of 30 or more bases at the place and a donor mate of 30 or more; a stretch of 21 bases is found in the genome by chance, and then the mate lies elsewhere. Copies of one molecule count once."],
  ["donor_absent", "A sample that shows the place has more than twice as many fragments of the donor here as reads that match the donor well. A sample cannot hold an insertion of a donor it does not have, so what the place shows there is not one."],
  ["held", "The engine's earlier rule called this call confirmed or probable, and its checks (the three cautions above) lowered it to possible. Its reads are kept, it is marked here so that it can be found, and it comes after the calls that fail as many checks and are not held back."],
  ["one_sided", "Only one end of the insertion was found."],
  ["duplicates", "Many reads are copies of the same molecules."],
  ["could_be_chance", "This many fragments is within what chance gives in a sample with this much stray donor DNA."],
  ["low_uniqueness", "Most of the reads could belong to more than one place."],
  ["shared_donor_end", "The same donor base is joined to many places of the genome in a sample: a stretch at the end of the donor that matches the genome in many places gives this, and so does an insertion that was copied."],
  ["shared_junction", "The same join, to the base, shows in several samples: check for a shared origin or contamination."],
  ["short_donor_overhang", "No read runs 35 or more bases into the donor at the best join: the same few bases match by chance or by resemblance. (The page's own words, for results whose engine did not say it.)"],
  ["short_host_overhang", "No read runs 35 or more bases into the host genome at the best join. (The page's own words, as above.)"],
  ["few_split_reads", "Under 1 in 10 of its fragments is a split read: most of the evidence is pairs, which a repeat can give."],
  ["pairs_one_stretch", "The pairs that span it lie on under 35 bases of the donor: too little to say that DNA joined here."],
  ["recurs_like_repeat", "No join is read through, and the same place shows in 5 or more samples: this recurs like a repeat."],
  ["mitochondrial", "On the mitochondrial genome, whose own DNA matches many viruses and transposons: not an insertion into the nuclear genome."],
  ["other_species", "The donor is an element of another species that is not a tool for human cells: contamination or a look-alike."],
  ["long_homology", "The two genomes share more than 10 bases at the join (10 or fewer are usual for a join made by the cell)."],
  ["wide_gap", "The two ends lie more than 25 bases apart on the host."],
];

function viewHelp(route) {
  const host = HOST(), part = route.query.get("part"), root = h("div", { class: "stack prose" });
  root.append(pageHead("How to read these pages"));
  root.append(block("The path through the results", { id: "path" }, h("ol", { class: "how" },
    h("li", null, bold("Insertions "), "is the first page: one table, one row for each putative insertion. The buttons above it choose the evidence level and the donor; each shows how many rows it leads to."),
    h("li", null, bold("Reads "), `opens when you click a row. The graph lays the reads out as ${upper(host)} | Donor | ${upper(host)}. Two more views pile the same reads up on the ${host} genome alone (Reads at locus) and on the donor alone (Reads mapped to donor).`),
    h("li", null, bold("Samples, Quality "), "and ", bold("Donors "), "look at the same insertions from the other side: which sample has what, how good its reads are, and which virus or transposon was found where."))));
  root.append(block("The evidence levels", { id: "evidence" }, h("p", null, "The level says how sure the reads make us, using all the samples together. It is never proof: chance is one way to be wrong, and a stretch of ", host, " DNA that resembles the donor is another. The cautions on the page of an insertion name what speaks against it."),
    h("dl", { class: "levels" }, TIERS.flatMap(info => [h("dt", null, evidence(info.tier)), h("dd", null, info.rule ? `${upper(info.rule)}.` : "")])),
    h("p", { class: "note" }, "These are the engine's own rules. In them, a split read is a chimeric read, and a read pair that spans the join is a hybrid pair.")));
  root.append(block("The cautions", { id: "cautions" }, h("p", null, "A caution says what speaks against an insertion: a short name in the table, the full sentence on the page of the insertion. The engine writes most of them; the page adds “held back”, which the engine's own mark on a call says, and those where its own checks fail. Three are the engine's checks of its first two levels (a join not read through on its own, too few pairs that count, a sample without the donor): a call that one of them lowered from confirmed or probable is told to be held back."),
    h("dl", { class: "words" }, CAUTION_HELP.flatMap(([code, text]) => [h("dt", null, upper(cautionWord(code))), h("dd", null, text)]))));
  root.append(block("The words", { id: "words" }, h("dl", { class: "words" }, Object.values(GLOSSARY).flatMap(([word, text]) => [h("dt", null, word), h("dd", null, text)]))));
  root.append(block("Keys", { id: "keys" }, h("dl", { class: "keylist" }, [["/", "Search for a gene, a place, a sample, a donor or a locus ID"], ["j  k", "The next and the previous insertion, in the order of the list"], ["↑  ↓", "In a reads graph that has the focus: go through the read pairs"], ["←  →", "In a chart that has the focus: go from mark to mark"], ["Esc", "Close what is open"], ["?", "This list"]]
    .flatMap(([keys, text]) => [h("dt", null, keys.split("  ").map(key => h("kbd", null, key))), h("dd", null, text)]))));
  if (META.summary) root.append(block("The run in the engine's own words", { id: "engine" }, h("p", null, bold(tidyChance(META.headline ?? "")), ". ", tidyChance(META.summary))));
  if (part) later(() => $(part)?.scrollIntoView({ block: "start", behavior: "instant" }));
  return finish("How to read these pages", root, "help");
}
