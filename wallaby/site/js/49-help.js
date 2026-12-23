// 49-help: how to read the pages: the evidence levels with their rules, the words, the keys. Each is also said where it is first met.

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
  root.append(block("The words", { id: "words" }, h("dl", { class: "words" }, Object.values(GLOSSARY).flatMap(([word, text]) => [h("dt", null, word), h("dd", null, text)]))));
  root.append(block("Keys", { id: "keys" }, h("dl", { class: "keylist" }, [["/", "Search for a gene, a place, a sample, a donor or a locus ID"], ["j  k", "The next and the previous insertion, in the order of the list"], ["↑  ↓", "In a reads graph that has the focus: go through the read pairs"], ["←  →", "In a chart that has the focus: go from mark to mark"], ["Esc", "Close what is open"], ["?", "This list"]]
    .flatMap(([keys, text]) => [h("dt", null, keys.split("  ").map(key => h("kbd", null, key))), h("dd", null, text)]))));
  if (META.summary) root.append(block("The run in the engine's own words", { id: "engine" }, h("p", null, bold(tidyChance(META.headline ?? "")), ". ", tidyChance(META.summary))));
  if (part) later(() => $(part)?.scrollIntoView({ block: "start", behavior: "instant" }));
  return finish("How to read these pages", root, "help");
}
