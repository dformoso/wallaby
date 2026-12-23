# Non-human transposon library

`data/ref_genomes/transposons/nonhuman_tes.fa` holds 66 transposable elements of organisms other than humans (insects, nematodes, fish, a frog, a bird, rodents, plants, yeasts, bacteria). It is meant as the donor of a Wallaby run over human whole-genome sequencing: a read that joins one of these elements to human sequence would be a transfer from outside the human lineage. Every sequence comes from a public record (NCBI nuccore, or a Dfam 4.0 family consensus) and no base was changed except by the human check below (the cut-outs of the element from its record are in the `record` column).

72 candidates were collected and each was checked against the human reference hg38 for the 25-mers it shares with it (both strands, low-complexity 25-mers left out of the count). 6 shared more than 2% and were **removed** as relatives of human elements, 29 shared less and had the shared stretches replaced by N (**masked**, 2,081 bases in all), and 37 shared nothing and are **kept** as they are. The check was then run again on the written library: **0 of its 314,295 25-mer windows occur in hg38** (either strand).

What this is not: the human check is exact k-mer sharing with `hg38.analysisSet.fa.gz`, not an alignment, so a diverged human relative of a kept sequence can still exist without sharing a 25-mer; the Dfam searches below look at Dfam's models of human-lineage repeat families, not at the genome. No element was tested in cells for this work.

## Contents

| group | in library | candidates |
|---|---|---|
| (a) DNA transposons | 34 | 34 |
| (b) LTR retrotransposons | 25 | 25 |
| (c) non-LTR retrotransposons and SINEs | 7 | 13 |
| total | 66 (319,662 bases) | 72 |

| files in `data/ref_genomes/transposons/` | |
|---|---|
| `nonhuman_tes.fa` | the library: FASTA, one record per element, header `>ID organism family accession:start-end` (organism with `_` for spaces; coordinates 1-based, inclusive, in the record or, for Dfam, in the consensus); N where the human check masked |
| `candidates_unmasked.fa` | the 72 candidates as they are in the public records (the input of the human check) |
| `manifest.json` | `{library, elements}`: for every candidate (removed ones too, with `in_library` false) the fields of the tables below, the source URL, the md5 of the record sequence (`md5`) and of the sequence as written (`md5_library`), and `human_check` |
| `human_check/` | `hg38_25mer.*`: the check (a line per sequence, a line per masked stretch with one place of hg38 where its k-mer is, the totals); `final_recheck_k25.*`: the same run on `nonhuman_tes.fa`; `diagnostic_k20.*`: a run with 20-mers, for information |
| `dfam_human_search.tsv` | every hit of the Dfam searches (91 lines) |

`tools/mask_library.py` does the check and `tests/test_mask_library.py` tests it (see the last section).

## How the sequences were taken and checked

- Sequences were fetched with NCBI E-utilities (`efetch` FASTA, with `seq_start`/`seq_stop` when only part of a record is the element) and from the Dfam REST API (`/families/DF...`, field `consensus_sequence`). Metadata (length, organism, taxon id) come from `esummary`; the references are the first REFERENCE of each GenBank record (read with a one-base `efetch`). About 2.3 MB were downloaded in 1069 requests, at most 3 a second; no genome, reads or other large file.
- For every sequence: the length equals the requested range and the record's length; the organism and taxon id are those of the record; the efetch header carries the requested coordinates; there is no run of two or more N or IUPAC codes (single ambiguity codes remain in 6 records, counted in the manifest as `ambiguous_bases`); the length is 0.5 to 15 kb, except the four SINEs, which are 147 to 224 bp by nature (`length_exception`). Where a record carries flank, the element was cut out with the coordinates of the record's own features (for Minos, IS5 and IS630, with the terminal repeats or the Dfam consensus as the guide). The ends of every sequence were inspected for the terminal inverted repeats of DNA transposons and insertion sequences or the long terminal repeats of LTR elements: present where the family has them, imperfect for Mos1, Minos and Ac, and absent by nature for IS200 and the LINEs and SINEs.
- Dfam search: every candidate was submitted to Dfam's `/searches` (nhmmscan against the families of the Homo sapiens lineage) with the curated gathering thresholds (`--cut_ga`) and with E <= 1e-3 (144 searches, 2026-12-22). That is a profile search against repeat-family models, **not** against the human genome.
- Literature: `tool_in_human_cells` is true only where an abstract (or, for MusD and ETn, the full text) read for this work says the element transposes or retrotransposes in human cells (or, for P element, is mobilized by a human protein in them). False means not shown by what was checked, not shown inactive, except Mos1 (reported inactive).

## The library

Risk (`human_homology_risk`) is the prior from lineage and Dfam, before the genome was looked at: **high** = the element shares ancestry with an abundant or active human repeat family, as the brief for this library defines it (Tc1/mariner, the LINE clades L1, L2 and CR1, Alu-like SINEs, and any element with a Dfam hit at E <= 1e-20 over 100 bp or more), **low** = only superfamily-level relics or domesticated genes in human, **none** = no family of its kind on the human lineage in Dfam 4.0. The `hg38 25-mers` column is the measurement: shared / counted 25-mers.

### (a) DNA transposons

| id | name | class / superfamily | organism (taxon id) | record | bases | md5 of the record sequence |
|---|---|---|---|---|---|---|
| `piggyBac` | piggyBac | DNA transposon, piggyBac | *Trichoplusia ni* (7111) | J04364.2:1-2472 | 2,472 | `f5d91db6b098e04d1642ac3358479aa1` |
| `Tol2` | Tol2 | DNA transposon, hAT (Ac-like) | *Oryzias latipes* (8090) | D84375.2:1-4682 | 4,682 | `28145150ccaf7ac23af2f0a514e675b5` |
| `FrogPrince` | Frog Prince | DNA transposon, Tc1/mariner | *Lithobates pipiens* (8404) | BK001476.1:1-1621 | 1,621 | `616f04fac76d48a58b808e0b004fbc0a` |
| `Mos1` | Mos1 | DNA transposon, Tc1/mariner (mariner) | *Drosophila mauritiana* (7226) | M14653.1:1-1286 | 1,286 | `9d715f36ec901cc465379daf9822dfd2` |
| `mariner_Hi6` | mariner Hi6 (horn fly) | DNA transposon, Tc1/mariner (mariner) | *Haematobia irritans* (7368) | U11645.1:174-1483 | 1,310 | `9dbf53c9b146955597a23a3eb9af32cc` |
| `Hermes` | Hermes | DNA transposon, hAT | *Musca domestica* (7370) | L34807.1:1-2749 | 2,749 | `7b699adf57082e3c72ecf6ce416b510e` |
| `Minos` | Minos | DNA transposon, Tc1/mariner | *Drosophila hydei* (7224) | X61695.1:11-1775 | 1,765 | `66bfc15ca460245b559b1dcb6a6e2037` |
| `hobo` | hobo | DNA transposon, hAT | *Drosophila melanogaster* (7227) | X04705.1:1-3016 | 3,016 | `983107ff113abd405e47a70737c17790` |
| `P_Dmel` | P element | DNA transposon, P element | *Drosophila melanogaster* (7227) | DF003894184.2:1-2907 | 2,907 | `f31e000807c3e8f5eae8ecdab5be9695` |
| `Ac` | Ac | DNA transposon, hAT (Ac) | *Zea mays* (4577) | X01380.1:1-4565 | 4,565 | `5e7a1bd0922eebb874d0d8b4f10e1bda` |
| `Ds_Wxm5` | Ds (Wx-m5) | DNA transposon, hAT (Ac) | *Zea mays* (4577) | X62655.1:1-2013 | 2,013 | `4ee91b3ae60e47544b6ec5b20cd23b3c` |
| `Ds_X51636` | Ds (wx-B4) | DNA transposon, hAT (Ac) | *Zea mays* (4577) | X51636.1:1-1494 | 1,494 | `2d0228ba3aa30a6115050ccd5d509030` |
| `MuDR` | MuDR (Mutator) | DNA transposon, Mutator-like (MULE) | *Zea mays* (4577) | M76978.1:1-4942 | 4,942 | `41e375a65f26bd65d03d776932a938bc` |
| `Tam3` | Tam3 | DNA transposon, hAT | *Antirrhinum majus* (4151) | X55078.1:1-3629 | 3,629 | `822a0f59fc8d0f5f40bda69d05bd2caf` |
| `EnSpm` | En-1 / Spm | DNA transposon, CACTA (En/Spm) | *Zea mays* (4577) | M25427.1:1-8287 | 8,287 | `f461a20af04d3f8ce411c799973d87e2` |
| `Tc1_Ce` | Tc1 | DNA transposon, Tc1/mariner | *Caenorhabditis elegans* (6239) | X01005.1:1-1610 | 1,610 | `eaad6a42c4db42970eded387f9068363` |
| `Hel8_Rcom` | Helitron-8 (castor bean) | Helitron, rolling-circle (Helitron) | *Ricinus communis* (3988) | DF003584381.2:1-8878 | 8,878 | `de1351bffe7f72bc48642e8f1c5087fc` |
| `Tn5` | Tn5 | bacterial transposon, Tn5 (IS4 family, composite) | *Escherichia coli* (562) | U00004.1:1-5818 | 5,818 | `f4d95e8f96e619556327993961cb81fc` |
| `Tn7` | Tn7 | bacterial transposon, Tn7 | *Escherichia coli* (562) | MN628641.1:2-14068 | 14,067 | `8b25f2c80b04fee500f2662a093fb86d` |
| `Tn10` | Tn10 | bacterial transposon, Tn10 (IS4 family, composite) | *Salmonella enterica subsp. enterica serovar Typhi* (90370) | AF223162.1:1-9147 | 9,147 | `3a6f627287867860689a2179a7ed7e33` |
| `Tn3` | Tn3 | bacterial transposon, Tn3 | *Escherichia coli* (562) | V00613.1:1-4957 | 4,957 | `e9dc5db98cfcb0e1a44ead1fbc3913ea` |
| `Tn903` | Tn903 | bacterial transposon, Tn903 (IS903 composite, IS5 family) | *Escherichia coli* (562) | V00359.1:1-3094 | 3,094 | `dfa9b296b3fb50c8b8b6f03f3731f329` |
| `Tn1000` | Tn1000 (gamma-delta) | bacterial transposon, Tn3 | *Escherichia coli* (562) | X60200.1:1-5981 | 5,981 | `4c248b2607c768d19af7681da75a7877` |
| `IS1` | IS1 | bacterial insertion sequence, IS1 | *Escherichia coli* (562) | U49270.1:10-777 | 768 | `b9799ff966b3f01d79e74fa285fc66ca` |
| `IS3` | IS3 | bacterial insertion sequence, IS3 | *Escherichia coli* (562) | X02311.1:1-1258 | 1,258 | `2110d1dde34f360f2be233be2eb5b66e` |
| `IS5` | IS5 | bacterial insertion sequence, IS5 | *Escherichia coli* (562) | U95365.1:5-1211 | 1,207 | `7db9b0de0bc4fc4c8b663b55dbbe530c` |
| `IS26` | IS26 | bacterial insertion sequence, IS6 | *Proteus vulgaris* (585) | X00011.1:22-841 | 820 | `b6644dcdeedd00603faa2694e8466f94` |
| `IS30` | IS30 | bacterial insertion sequence, IS30 | *Escherichia coli* (562) | X00792.1:1-1221 | 1,221 | `46a32caf42a1415d9009ac5f081efcda` |
| `IS150` | IS150 | bacterial insertion sequence, IS3 (IS150 group) | *Escherichia coli* (562) | X07037.1:1-1443 | 1,443 | `b1fa8b29f097827d81d8727f3e1ba1f8` |
| `IS186` | IS186 | bacterial insertion sequence, IS4 | *Escherichia coli* (562) | X03123.1:1-1336 | 1,336 | `e4a0419b2babc9a3a181dca27022aec4` |
| `IS200_St` | IS200 (Salmonella) | bacterial insertion sequence, IS200/IS605 | *Salmonella enterica subsp. enterica serovar Typhimurium* (90371) | X56834.1:1-707 | 707 | `1046f8c815cce3d73bff8d426bd55229` |
| `IS200_Ec` | IS200 (E. coli ECOR8) | bacterial insertion sequence, IS200/IS605 | *Escherichia coli* (562) | L25844.1:1-601 | 601 | `b60ed7fd3a695667d32e603d2a2016eb` |
| `IS630` | IS630 | bacterial insertion sequence, IS630 | *Shigella sonnei* (624) | X05955.1:1-1159 | 1,159 | `c9f90cc3a752d09e7810a4a3720946d1` |
| `HelA1c` | Helitron HelA-1c (maize) | Helitron, rolling-circle (Helitron) | *Zea mays* (4577) | DQ186637.1:1-5189 | 5,189 | `884678d96733793330e0a50e0d483ab5` |

| id | transposes in human cells | risk | hg38 25-mers | absent from human? | notes |
|---|---|---|---|---|---|
| `piggyBac` | yes: PMID 16096065 (human and mouse cell lines); PMID 17164785 (human cells); PMID 20372108 (SB, piggyBac and Tol2 compared in human cells) | low | masked 27 bases: 3/2434 = 0.12% | probably | TN-368 cell line (insertion in a baculovirus FP locus); used as a transgenesis or mutagenesis vector: engineered human cell lines can carry its ends |
| `Tol2` | yes: PMID 20372108 (SB, piggyBac and Tol2 compared in human cells); PMID 12768440 (excision in human and mouse cells) | low | masked 72 bases: 3/4621 = 0.06% | probably | medaka, strain i4; used as a transgenesis or mutagenesis vector: engineered human cell lines can carry its ends |
| `FrogPrince` | yes: PMID 14627820 (FP gene trapping in human cells) | high | kept: 0/1597 | unsure | third-party (TPA) record built from AY261370-AY261372 by the authors of the Frog Prince paper; whether it is identical to the engineered FP vector is not stated; used as a transgenesis or mutagenesis vector: engineered human cell lines can carry its ends |
| `Mos1` | not shown; reported inactive: no Mos1 activity in four mammalian cell lines, piggyBac active in all (PMID 17005721) | high | kept: 0/1262 | unsure | D. mauritiana |
| `mariner_Hi6` | not shown; this copy is a pseudogene; Himar1 with the hyperactive C9 transposase works in human cells (PMID 16989604) | high | kept: 0/1274 | unsure | natural copy, transposase pseudogene; it is NOT Himar1 itself (Himar1 is a repaired consensus of such copies, and no public nucleotide record of it was found) |
| `Hermes` | not shown | low | masked 52 bases: 0/2694 = 0.00% | probably | house fly, strain Maryland |
| `Minos` | yes: PMID 11258481 (stable integrations in HeLa cells) | high | kept: 0/1741 | unsure | record X61695 holds 10 bp of flank before and 26 bp after; the 1,765 bp used equal Dfam MINOS (DF000001674); used as a transgenesis or mutagenesis vector: engineered human cell lines can carry its ends |
| `hobo` | not shown | low | masked 25 bases: 1/2992 = 0.03% | probably | hobo108 |
| `P_Dmel` | yes: PMID 23349291 (human THAP9 mobilizes Drosophila P elements in human cells; the element is not engineered into human cells by its own transposase) | low | masked 53 bases: 2/2872 = 0.07% | probably | Dfam consensus (status Submitted) of the 2,907 bp P element, FlyBase FBte0000037 |
| `Ac` | not shown | low | masked 29 bases: 4/4540 = 0.09% | probably | maize |
| `Ds_Wxm5` | not shown | low | kept: 0/1988 | probably | a Ds element, an Ac derivative with internal deletions (record note), from the wx-m5 allele |
| `Ds_X51636` | not shown | low | kept: 0/1469 | probably | the wx-B4 Ds element (PMID 2160051) |
| `MuDR` | not shown | low | kept: 0/4918 | probably | maize, bz2::mu9 line |
| `Tam3` | not shown | low | masked 61 bases: 0/3494 = 0.00% | probably | snapdragon, line 98 |
| `EnSpm` | not shown | none | masked 63 bases: 4/8235 = 0.05% | yes | maize |
| `Tc1_Ce` | not shown | high | kept: 0/1565 | unsure | C. elegans |
| `Hel8_Rcom` | not shown | none | masked 92 bases: 5/8777 = 0.06% | yes | Dfam family of status Submitted: automatic library from three castor bean genome assemblies (PMID 39109065), not curated; 2 single N bases |
| `Tn5` | not shown | none | kept: 0/5794 | yes | E. coli; carries neo (aph(3')-II), used in many mammalian expression vectors; its 19 bp outer end (CTGACTCTTATACACAAGT) is close to the 19 bp mosaic end (CTGTCTCTTATACACATCT) that Tn5 tagmentation (Nextera, ATAC-seq) puts on read ends, which a 25-mer check cannot see: trim adapters first |
| `Tn7` | not shown | none | kept: 0/14043 | yes | E. coli; the record title lists dfrA1, sat2 and aadA1; the record carries the resistance cassettes dfrA1, sat2 and aadA1: plasmid carry-over can look like it |
| `Tn10` | not shown | none | masked 51 bases: 3/9121 = 0.03% | yes | plasmid R27 of Salmonella Typhi; carries the tetracycline-resistance genes tetA and tetR (the record is the tetracycline-resistance transposon Tn10): plasmid carry-over can look like it |
| `Tn3` | not shown | none | kept: 0/4933 | yes | E. coli; carries the beta-lactamase gene bla (ampicillin resistance), which is in most cloning vectors: plasmid carry-over can look like it |
| `Tn903` | not shown | none | kept: 0/3070 | yes | E. coli; carries the kanamycin-resistance gene aph(3')-Ia of common vectors: plasmid carry-over can look like it |
| `Tn1000` | not shown | none | kept: 0/5954 | yes | E. coli (F plasmid) |
| `IS1` | not shown | none | kept: 0/744 | yes | E. coli; record flanked by Moraxella catarrhalis target DNA |
| `IS3` | not shown | none | kept: 0/1234 | yes | E. coli |
| `IS5` | not shown | none | kept: 0/1183 | yes | E. coli strain TG1 (a K-12 derivative); 1,207 bp, the record's own IS5 5..1213 less 2 bases of flank at the right end |
| `IS26` | not shown | none | kept: 0/796 | yes | Proteus vulgaris (original record) |
| `IS30` | not shown | none | kept: 0/1197 | yes | E. coli K-12 |
| `IS150` | not shown | none | kept: 0/1419 | yes | E. coli |
| `IS186` | not shown | none | kept: 0/1312 | yes | E. coli |
| `IS200_St` | not shown | none | kept: 0/683 | yes | Salmonella Typhimurium LT2 (original record) |
| `IS200_Ec` | not shown | none | kept: 0/577 | yes | E. coli ECOR8, a natural isolate |
| `IS630` | not shown | low | kept: 0/1135 | probably | Shigella sonnei (original record); the right end is trimmed by 5 bases of flank |
| `HelA1c` | not shown | none | masked 35 bases: 1/5151 = 0.02% | yes | maize W23, Bz haplotype; unpublished record |

### (b) LTR retrotransposons

| id | name | class / superfamily | organism (taxon id) | record | bases | md5 of the record sequence |
|---|---|---|---|---|---|---|
| `Ty1` | Ty1 (H3) | LTR retrotransposon, Ty1/copia | *Saccharomyces cerevisiae* (4932) | M18706.1:1-5918 | 5,918 | `415f29b9be83181414fdedc0910e63d2` |
| `Ty3` | Ty3 | LTR retrotransposon, Ty3/gypsy | *Saccharomyces cerevisiae* (4932) | M34549.1:121-5471 | 5,351 | `9e09e7c07787b2c71dccb363ed54d6cf` |
| `Ty4` | Ty4 | LTR retrotransposon, Ty1/copia | *Saccharomyces cerevisiae* (4932) | X67284.1:262-6487 | 6,226 | `5bb4965e0d0f29cfd200d0d310d5a90a` |
| `Ty5` | Ty5-6p | LTR retrotransposon, Ty1/copia | *Saccharomyces paradoxus* (27291) | U19263.1:1228-6603 | 5,376 | `36447f2f859db711a808837c3dfc6341` |
| `Tf1` | Tf1 | LTR retrotransposon, Ty3/gypsy | *Schizosaccharomyces pombe* (4896) | M38526.1:1-4941 | 4,941 | `c2742d9efe082a94e9d25019406a2b81` |
| `Tf2` | Tf2 | LTR retrotransposon, Ty3/gypsy | *Schizosaccharomyces pombe* (4896) | L10324.1:1-4916 | 4,916 | `7036a95a5129241d05a6844114f46ce0` |
| `BARE1` | BARE-1 | LTR retrotransposon, Ty1/copia | *Hordeum vulgare subsp. vulgare* (112509) | Z17327.1:309-12397 | 12,089 | `c0bae0869fe8af955cd101b68fa90041` |
| `Tnt1` | Tnt1 | LTR retrotransposon, Ty1/copia | *Nicotiana tabacum* (4097) | X13777.1:1-5334 | 5,334 | `76c63928f5199c1971d6bcb5bacf5b58` |
| `Tto1` | Tto1 | LTR retrotransposon, Ty1/copia | *Nicotiana tabacum* (4097) | D83003.1:1-5300 | 5,300 | `a551af06b3db8317a39974dee6660e4d` |
| `copia` | copia | LTR retrotransposon, Ty1/copia | *Drosophila melanogaster* (7227) | X02599.1:21-5163 | 5,143 | `a57c83bcee900c5c6ba2cf614152cc13` |
| `gypsy` | gypsy | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | M12927.1:1-7469 | 7,469 | `ff59695645a6555febb74ed884519243` |
| `mdg1` | mdg1 | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | X59545.1:1-7480 | 7,480 | `b37e1bb199fcd66c00b99913f10832f6` |
| `e412` | 412 | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | AY928609.1:1-7567 | 7,567 | `09a65127014d3c89b32d233ebcf021d3` |
| `e17_6` | 17.6 | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | X01472.1:1-7439 | 7,439 | `f97af33bab2da06bc8cd1e8a2a32d4e0` |
| `e297` | 297 | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | X03431.1:1-6995 | 6,995 | `b26f293a91e4babebae72aad97134575` |
| `roo` | roo | LTR retrotransposon, Bel-Pao | *Drosophila melanogaster* (7227) | AY180917.1:1-9092 | 9,092 | `9e0e66dd8860e564504adeb3424a778e` |
| `blood` | blood | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | AY180916.1:1-7410 | 7,410 | `adceb616ea60b127c6e5000b849cfacc` |
| `ZAM` | ZAM | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | AJ000387.1:1-8435 | 8,435 | `5d1bf4fa8e655d870cecdad381e72502` |
| `Cer1` | Cer1 | LTR retrotransposon, Ty3/gypsy | *Caenorhabditis elegans* (6239) | U15406.1:1-8865 | 8,865 | `26e016787afed18ef37bee4db4b2a834` |
| `sushi_ichi` | sushi-ichi | LTR retrotransposon, Ty3/gypsy | *Takifugu rubripes* (31033) | AF030881.2:1-5645 | 5,645 | `dd3686b4ae12d2e4216968eedbdc7270` |
| `IAP_MIA14` | IAP (MIA14) | LTR retrotransposon, ERVK-like (IAP) | *Mus musculus domesticus* (10092) | M17551.1:1-7096 | 7,096 | `ebb6d65ecc2c19f303c782127acdb714` |
| `MusD` | MusD (Dac2J) | LTR retrotransposon, ERVK-like (MusD) | *Mus musculus* (10090) | EF490385.1:1-7471 | 7,471 | `bb042edf3acf206d366092f3fcdac5d4` |
| `ETn` | ETn (Sd allele) | LTR retrotransposon, ERVK-like (ETn) | *Mus musculus* (10090) | AB701682.1:1-8497 | 8,497 | `78cc4ec83933bba6d76b65d05f919c26` |
| `Athila` | Athila | LTR retrotransposon, Ty3/gypsy | *Arabidopsis thaliana* (3702) | X81801.1:1-10505 | 10,505 | `2b70a04bddaee42939dab57a9ab159aa` |
| `Idefix` | Idefix | LTR retrotransposon, Ty3/gypsy | *Drosophila melanogaster* (7227) | AJ009736.1:1-7411 | 7,411 | `feb8beb3266fac3b8b62b017f2c5d6db` |

| id | transposes in human cells | risk | hg38 25-mers | absent from human? | notes |
|---|---|---|---|---|---|
| `Ty1` | not shown | none | kept: 0/5894 | yes | S. cerevisiae |
| `Ty3` | not shown | low | masked 50 bases: 2/5327 = 0.04% | probably | S. cerevisiae; element only, without the tRNA-Cys gene it integrates beside |
| `Ty4` | not shown | none | masked 25 bases: 1/6202 = 0.02% | yes | S. cerevisiae; from the first tau LTR to the last, without the delta flank |
| `Ty5` | not shown | none | kept: 0/5352 | yes | S. paradoxus (the active Ty5 copy) |
| `Tf1` | not shown | low | kept: 0/4917 | probably | S. pombe; Tf1 and Tf2 are closely related |
| `Tf2` | not shown | low | masked 25 bases: 0/4887 = 0.00% | probably | S. pombe |
| `BARE1` | not shown | none | kept: 0/12044 | yes | barley |
| `Tnt1` | not shown | none | kept: 0/5310 | yes | tobacco (Tnt1-94) |
| `Tto1` | not shown | none | kept: 0/5276 | yes | tobacco |
| `copia` | not shown | none | masked 51 bases: 3/5118 = 0.06% | yes | D. melanogaster |
| `gypsy` | not shown | low | masked 35 bases: 0/7423 = 0.00% | probably | D. melanogaster (has an env gene) |
| `mdg1` | not shown | low | masked 283 bases: 20/7267 = 0.28% | probably | D. melanogaster |
| `e412` | not shown | low | masked 91 bases: 4/7480 = 0.05% | probably | D. melanogaster |
| `e17_6` | not shown | low | masked 152 bases: 2/7336 = 0.03% | probably | D. melanogaster (the record calls it copia-like; Dfam DM176 is Gypsy) |
| `e297` | not shown | low | masked 75 bases: 2/6947 = 0.03% | probably | D. melanogaster |
| `roo` | not shown | none | masked 190 bases: 29/9027 = 0.32% | yes | D. melanogaster |
| `blood` | not shown | low | masked 50 bases: 0/7350 = 0.00% | probably | D. melanogaster |
| `ZAM` | not shown | low | masked 115 bases: 0/8313 = 0.00% | probably | D. melanogaster |
| `Cer1` | not shown | low | kept: 0/8829 | probably | C. elegans |
| `sushi_ichi` | not shown | low | kept: 0/5621 | probably | Takifugu rubripes |
| `IAP_MIA14` | yes: PMID 15107856 (mobile in 'heterologous cells', ex vivo assay); PMID 16407327 (IAP retrotransposition in human cells) | high | masked 101 bases: 5/7072 = 0.07% | unsure | mouse BALB/c, clone M1A14; pol is a pseudogene |
| `MusD` | yes: PMID 15479948 (MusD copies retrotranspose in HeLa cells) | high | masked 29 bases: 5/7340 = 0.07% | unsure | mouse CBy.MRL-Fbxw4Dac-2J/J; 4 single IUPAC bases |
| `ETn` | yes: PMID 15479948 (ETn is mobilized in trans by MusD in HeLa cells) | low | masked 94 bases: 12/8432 = 0.14% | probably | mouse C57BL/6, Danforth's short tail insertion; unpublished record; 1 single N |
| `Athila` | not shown | low | masked 79 bases: 0/10417 = 0.00% | probably | A. thaliana |
| `Idefix` | not shown | low | kept: 0/7387 | probably | D. melanogaster |

### (c) non-LTR retrotransposons and SINEs

| id | name | class / superfamily | organism (taxon id) | record | bases | md5 of the record sequence |
|---|---|---|---|---|---|---|
| `L1Md_A2` | L1Md-A2 (mouse L1) | LINE, L1 | *Mus musculus domesticus* (10092) | M13002.1:1-7713 | 7,713 | `908871143e4c022d49be8c3aabaf8d52` |
| `L1Md_A101` | L1Md-A101 (mouse L1) | LINE, L1 | *Mus musculus domesticus* (10092) | AY053456.1:141-6736 | 6,596 | `acf5db70dc9e0ed51f2dbc04a40bd86c` |
| `R2Bm` | R2Bm (Bombyx) | LINE, R2 | *Bombyx mori* (7091) | M16558.1:63-4275 | 4,213 | `d43bfe9c46afc104a73c5df09c738d0a` |
| `jockey` | jockey | LINE, Jockey | *Drosophila melanogaster* (7227) | M22874.1:115-5134 | 5,020 | `18e8546f0d641342ecb0dd00829eb713` |
| `I_DM` | I element (I factor) | LINE, Jockey (I) | *Drosophila melanogaster* (7227) | DF000001648.3:1-5366 | 5,366 | `e404a4d4190ba7959691819891f3e530` |
| `ZfL2` | ZfL2 (zebrafish LINE) | LINE, L2 | *Danio rerio* (7955) | AB211150.1:591-4741 | 4,151 | `1325d47e76cc12d4b771a3676ae4ed23` |
| `CR1_Gg` | CR1 (chicken) | LINE, CR1 | *Gallus gallus* (9031) | U88211.1:1-4558 | 4,558 | `82ca6023848af9d4d71bde9f94c00d63` |
| `B1_Mm` | B1 (mouse) | SINE, 7SL-derived (Alu-like) | *Mus musculus* (10090) | DF000001733.1:1-147 | 147 | `656dc5851b808b596263eb8814eb26a7` |
| `B2_Mm1a` | B2 (mouse, Mm1a) | SINE, tRNA-derived (B2) | *Mus musculus* (10090) | DF000001735.1:1-193 | 193 | `8143b924d5a8e6a01ea43d285b8912cc` |
| `B2_Mm2` | B2 (mouse, Mm2) | SINE, tRNA-derived (B2) | *Mus musculus* (10090) | DF000001737.1:1-195 | 195 | `3dc9c3c9225156f06b8f151aa954f096` |
| `ID_B1` | ID (rodent identifier SINE) | SINE, ID (rodent) | *Myomorpha* (1963758) | DF000001792.1:1-224 | 224 | `daa41dfda835eda3471798a389d2ea55` |
| `RatL1_Dfam` | rat L1 (Dfam RatNor-3.124) | LINE, L1 | *Rattus norvegicus* (10116) | DF000280337.1:1-6884 | 6,884 | `999e3c262ef833e87c6696a3e6510a4f` |
| `BovB1_mMol` | BovB-type RTE (bat) | LINE, RTE (BovB) | *Molossus molossus* (27622) | DF003440084.2:1-2191 | 2,191 | `a4915e3eb950b56a561cb815b72688cf` |

| id | transposes in human cells | risk | hg38 25-mers | absent from human? | notes |
|---|---|---|---|---|---|
| `L1Md_A2` | not shown | high | **removed**: 228/7650 = 2.98% | no: 3.0% of its 25-mers are in hg38 (removed) | mouse; the record ends in GGATCC (a BamHI site), without a poly(A) tail |
| `L1Md_A101` | yes: PMID 11591644 (mouse L1 subfamilies in a cell-culture assay; the cell line is not named in the abstract); PMID 25951186 (an engineered mouse L1 retrotransposes in HeLa cells) | high | **removed**: 235/6411 = 3.67% | no: 3.7% of its 25-mers are in hg38 (removed) | mouse, A-type subfamily; 6 single IUPAC or N bases |
| `R2Bm` | not shown for Bombyx R2; avian R2 proteins insert transgenes into 28S rDNA of human cells (PMID 38960642) | none | kept: 0/4189 | yes | 28S rDNA insertion element; the 28S flanks of the record are left out |
| `jockey` | not shown | low | kept: 0/4989 | probably | D. melanogaster |
| `I_DM` | not shown | low | kept: 0/5338 | probably | Dfam consensus I_DM (DF000001648) without its last 12 bases, which hold four N |
| `ZfL2` | yes: PMID 16356661 (ZfL2-1 and ZfL2-2 retrotranspose in HeLa cells) | high | masked 43 bases: 0/4099 = 0.00% | unsure | zebrafish; the record has one ORF, the paper describes ZfL2-1 with two ORFs and ZfL2-2 with one, so this is probably ZfL2-2, but the record does not say |
| `CR1_Gg` | not shown | high | kept: 0/4534 | unsure | chicken; consensus of the record |
| `B1_Mm` | not shown | high | **removed**: 26/123 = 21.14% | no: 21.1% of its 25-mers are in hg38 (removed) | Dfam consensus B1_Mm; SINE: shorter than the 0.5 kb floor by nature |
| `B2_Mm1a` | not shown | low | masked 33 bases: 2/162 = 1.23% | probably | Dfam consensus, head from a tRNA gene (Dfam: most probably Ala-tRNA); SINE: shorter than the 0.5 kb floor by nature |
| `B2_Mm2` | not shown | low | **removed**: 5/164 = 3.05% | no: 3.0% of its 25-mers are in hg38 (removed) | Dfam consensus; SINE: shorter than the 0.5 kb floor by nature |
| `ID_B1` | not shown | high | **removed**: 31/199 = 15.58% | no: 15.6% of its 25-mers are in hg38 (removed) | Dfam consensus ID_B1 (clade Myomorpha); SINE: shorter than the 0.5 kb floor by nature |
| `RatL1_Dfam` | not shown | high | **removed**: 196/6804 = 2.88% | no: 2.9% of its 25-mers are in hg38 (removed) | Dfam consensus from an automatic library of the rat genome, not curated; 2 single N bases |
| `BovB1_mMol` | not shown | low | kept: 0/2142 | probably | Dfam family BovB1_mMol of the bat Molossus molossus, NOT the bovine Bov-B (no clean record of it was found); 1 single N |

## The human check against hg38

Run: `python tools/mask_library.py data/ref_genomes/transposons/candidates_unmasked.fa data/ref_genomes/human/hg38.analysisSet.fa.gz -k 25 --max-shared-share 0.02 --dust 2.0 --out nonhuman_tes.fa --report ... --intervals ... --summary ...` (one thread, in the engine container limited to 3 GB and 2 CPUs, 229 s; `hg38.analysisSet.fa.gz` is 949,157,663 bytes, md5 `6d3c82e1e12b127d526395294526b9c8`, no alternate contigs, 3,099,922,541 bases read).

- A window is a run of 25 bases that are all A, C, G or T; it counts for the sequence and for the genome by its canonical form (the smaller of its code and its reverse complement's), so the two strands are the same. Windows over N, and windows that would join two genome sequences, are skipped.
- The **share** of a sequence is shared / counted windows. Windows with a DUST-style score of 2.0 or more (pairs of equal triplets over triplets less one: poly(A) scores 11.5, (AT)n 5.5, random sequence about 0.2) are not counted, so a poly(A) tail or a simple repeat neither condemns a sequence nor saves it. A low-complexity window that is in hg38 is still masked.
- A sequence with a share above 2% is **removed**. Otherwise every base covered by a shared window is replaced by N (**masked**). The written library is checked again with the same program and thresholds.
- Totals: 72 checked, 37 kept, 29 masked (2,081 bases replaced by N, 0.65% of the bases written), 6 removed. Of the candidates' 311,360 distinct 25-mers, 818 occur in hg38 (1,163 of 339,314 windows).
- **Final check** (`human_check/final_recheck_k25.*`): the written `nonhuman_tes.fa` (66 sequences, md5 `d74661916fe3b8767d0604a43067f42c`) has **0 of 314,295 25-mer windows in hg38**, on either strand; the program, run on it, kept all 66 sequences untouched.
- For information, with 20-mers (`human_check/diagnostic_k20.*`) 6,852 of 314,969 windows of the written library are in hg38. Masking them would blank 62,577 bases (20% of the library), and 20-mers also occur by chance in a 3.1 Gb genome (roughly 0.5% of random 20-mers), so this was not applied; it is the likeliest place for a read-level check to find short partial matches.

### Removed

| id | name | shared / counted 25-mers | share | Dfam human-family search | |
|---|---|---|---|---|---|
| `B1_Mm` | B1 (mouse) | 26 / 123 | 21.14% | best AluJr (SINE) E=1.3e-20, 147/147 bp covered; families AluJr | removed: a relative of a human element |
| `ID_B1` | ID (rodent identifier SINE) | 31 / 199 | 15.58% | best AluSx3 (SINE) E=8.9e-21, 215/224 bp covered; families AluSx3, tRNA-Ala-GCY_v | removed: a relative of a human element |
| `L1Md_A101` | L1Md-A101 (mouse L1) | 235 / 6411 | 3.67% | best L1M2_orf2 (LINE) E=0, 4820/6596 bp covered; families L1M2_orf2, L1MA4_3end, L1PA15-16_5end | removed: a relative of a human element |
| `B2_Mm2` | B2 (mouse, Mm2) | 5 / 164 | 3.05% | best tRNA-Ala-GCY_v (tRNA) E=1.0e-04, 81/195 bp covered; families tRNA-Ala-GCY_v | removed: a relative of a human element |
| `L1Md_A2` | L1Md-A2 (mouse L1) | 228 / 7650 | 2.98% | best L1M2_orf2 (LINE) E=0, 4820/7713 bp covered; families L1M2_orf2, L1MA4_3end, L1PA15-16_5end | removed: a relative of a human element |
| `RatL1_Dfam` | rat L1 (Dfam RatNor-3.124) | 196 / 6804 | 2.88% | best L1M2_orf2 (LINE) E=0, 4624/6884 bp covered; families L1M2_orf2, L1MA4_3end, L1PA15-16_5end | removed: a relative of a human element |

### Masked

| id | shared / counted 25-mers | share | bases replaced by N | stretches |
|---|---|---|---|---|
| `B2_Mm1a` | 2 / 162 | 1.23% | 33 | 1 |
| `roo` | 29 / 9027 | 0.32% | 190 | 6 |
| `mdg1` | 20 / 7267 | 0.28% | 283 | 7 |
| `ETn` | 12 / 8432 | 0.14% | 94 | 3 |
| `piggyBac` | 3 / 2434 | 0.12% | 27 | 1 |
| `Ac` | 4 / 4540 | 0.09% | 29 | 1 |
| `P_Dmel` | 2 / 2872 | 0.07% | 53 | 2 |
| `IAP_MIA14` | 5 / 7072 | 0.07% | 101 | 4 |
| `MusD` | 5 / 7340 | 0.07% | 29 | 1 |
| `Tol2` | 3 / 4621 | 0.06% | 72 | 2 |
| `Hel8_Rcom` | 5 / 8777 | 0.06% | 92 | 3 |
| `copia` | 3 / 5118 | 0.06% | 51 | 2 |
| `EnSpm` | 4 / 8235 | 0.05% | 63 | 2 |
| `e412` | 4 / 7480 | 0.05% | 91 | 3 |
| `Ty3` | 2 / 5327 | 0.04% | 50 | 2 |
| `hobo` | 1 / 2992 | 0.03% | 25 | 1 |
| `Tn10` | 3 / 9121 | 0.03% | 51 | 2 |
| `e17_6` | 2 / 7336 | 0.03% | 152 | 4 |
| `e297` | 2 / 6947 | 0.03% | 75 | 3 |
| `Ty4` | 1 / 6202 | 0.02% | 25 | 1 |
| `HelA1c` | 1 / 5151 | 0.02% | 35 | 1 |
| `Hermes` | 0 / 2694 | 0.00% | 52 | 2 |
| `Tam3` | 0 / 3494 | 0.00% | 61 | 2 |
| `Tf2` | 0 / 4887 | 0.00% | 25 | 1 |
| `gypsy` | 0 / 7423 | 0.00% | 35 | 1 |
| `blood` | 0 / 7350 | 0.00% | 50 | 2 |
| `ZAM` | 0 / 8313 | 0.00% | 115 | 3 |
| `ZfL2` | 0 / 4099 | 0.00% | 43 | 1 |
| `Athila` | 0 / 10417 | 0.00% | 79 | 2 |

The other 37 sequences share no 25-mer with hg38 and are written as they are. The 66 masked stretches of the written sequences are short: median 27 bases, longest 70; 24 are a single shared 25-mer, 32 occur once in hg38 and 10 more than 100 times (repeat-rich or low-complexity stretches, e.g. 52 bases of mdg1 found 201 times). `human_check/hg38_25mer.intervals.tsv` gives, for every stretch, where in hg38 its first 25-mer was found and how many times its 25-mers occur.

In the manifest every candidate has `human_check`: `kmers` (the counted 25-mers), `shared_kmers`, `share`, `action` (kept, masked or removed), `masked_bases` (bases of the written sequence replaced by N; 0 for a removed one), `shared_bases` (bases of the candidate covered by a shared window, low-complexity ones included), `shared_windows_all` (all shared windows, low-complexity ones included) and `final_shared_kmers` (shared windows left in the written sequence by the final check: 0 for each; null for a removed one).

## Which elements are absent from the human genome

The labels combine three kinds of evidence: the lineage (Dfam 4.0 places the family of every Dfam-sourced element on a clade that is not on the human lineage, and the other elements come from fish, frogs, birds, insects, nematodes, plants, yeasts and bacteria), the Dfam profile search against the human families, and the hg38 25-mer check. None of them can prove that no copy exists.

- **yes** (27): `EnSpm`, `Hel8_Rcom`, `Tn5`, `Tn7`, `Tn10`, `Tn3`, `Tn903`, `Tn1000`, `IS1`, `IS3`, `IS5`, `IS26`, `IS30`, `IS150`, `IS186`, `IS200_St`, `IS200_Ec`, `Ty1`, `Ty4`, `Ty5`, `BARE1`, `Tnt1`, `Tto1`, `copia`, `roo`, `R2Bm`, `HelA1c`. No family of their kind is on the human lineage in Dfam 4.0 (the bacterial elements are not eukaryotic repeats at all; plant Helitrons, Ty1/copia and Bel-Pao have no representative there), the Dfam search finds no hit, and at most 0.32% of their 25-mers are in hg38 (isolated shared 25-mers, masked).
- **probably** (30): `piggyBac`, `Tol2`, `Hermes`, `hobo`, `P_Dmel`, `Ac`, `Ds_Wxm5`, `Ds_X51636`, `MuDR`, `Tam3`, `IS630`, `Ty3`, `Tf1`, `Tf2`, `gypsy`, `mdg1`, `e412`, `e17_6`, `e297`, `blood`, `ZAM`, `Cer1`, `sushi_ichi`, `ETn`, `jockey`, `I_DM`, `B2_Mm1a`, `Athila`, `Idefix`, `BovB1_mMol`. The element is not in the human genome as such, but its superfamily has diverged relics or domesticated genes there (hAT, piggyBac, Mutator-like, P element/THAP9, Ty3/gypsy and ERVK-like relics, Jockey and RTE relics, tRNA-derived SINEs), and some have weak Dfam hits (E from 1e-3 to 1e-16).
- **unsure** (9): `FrogPrince`, `Mos1`, `mariner_Hi6`, `Minos`, `Tc1_Ce`, `IAP_MIA14`, `MusD`, `ZfL2`, `CR1_Gg`. Their family is established on the human lineage (Tc1/mariner, L2, CR1, ERVK) and the sequences were not removed, because at most 0.07% of their 25-mers are in hg38 (none for most). The Dfam profile search finds homology to human repeats for six of them: Mos1 (HSMAR1, E = 4.9e-19), mariner Hi6 (HSMAR2, E = 1e-15), ZfL2 (L2, E = 1.1e-70), chicken CR1 (CR1-3_Croc and L3, E = 0), IAP and MusD (HERVK14C, E = 2.6e-248 and 9.7e-295); Frog Prince, Minos and Tc1 have no hit and are marked only because Tc1/mariner is the family the brief names as having human relics. A read-level alignment check may find partial alignments of diverged human copies to these.
- **no** (6): removed, because more than 2% of their 25-mers are in hg38: `L1Md_A2`, `L1Md_A101`, `B1_Mm`, `B2_Mm2`, `ID_B1`, `RatL1_Dfam`. These are the mouse and rat L1 elements and the rodent SINEs B1, B2 (Mm2) and ID, whose human relatives (L1, Alu) are among the commonest sequences of the genome.

## Evidence by family

Dfam 4.0 human-lineage lists were fetched on 2026-12-22 (`/families?clade=Homo sapiens&clade_relatives=ancestors`): 329 DNA-transposon, 194 LINE and 60 SINE families, and per-subtype counts for LTR families (ERV1 334, ERVL 130, ERVL-MaLR 57, ERVK 49, Gypsy 25, Copia 0, DIRS 3, BEL 0). A family on a clade of the human lineage (such as Eutheria) is expected in that lineage; it is not proof of a copy in the human genome. For each family: the reason, then each element's Dfam search result.

- **Tc1/mariner**: the human genome has Hsmar1, Hsmar2, MADE1/2, Kanga (Tc2), Tigger and MER relics (Dfam 4.0 lists 79 TcMar-Tigger, 8 TcMar-Tc2, 6 TcMar-Mariner and 5 TcMar-Tc1 families on the human lineage) and the primate gene SETMAR is a fusion of a SET gene to a mariner transposase (PMID 16672366). High because it shares ancestry with human repeats, as the brief for this library defines the label. Search: `FrogPrince` no hit; `Mos1` HSMAR1 E=4.9e-19 (849/1286 bp); `mariner_Hi6` HSMAR2 E=1.0e-15 (656/1310 bp); `Minos` no hit; `Tc1_Ce` no hit.
- **hAT**: Dfam 4.0 lists 81 hAT-Charlie, 54 hAT-Tip100, 6 hAT-Blackjack, 5 hAT-Ac and 2 hAT-Tag1 families on the human lineage; Pace and Feschotte found no human DNA-transposon element younger than about 37 My (PMID 17339369). Related by superfamily only. Search: `Tol2` no hit; `Hermes` no hit; `hobo` no hit; `Ac` no hit; `Ds_Wxm5` no hit; `Ds_X51636` no hit; `Tam3` no hit.
- **piggyBac**: Dfam lists Looper, MER75, MER75A, MER75B, MER85 and EUTREP4 on the human lineage, and human PGBD5 is a piggyBac-derived transposase that can transpose DNA in human cells (PMID 26406119). Related by superfamily only. Search: `piggyBac` Looper E=2.1e-08 (181/2472 bp).
- **Mutator-like**: Dfam lists 7 MULE-MuDR families on the human lineage (Ricksha, Ricksha_a/b/c/0, Eutr2, Eutr2B). Related by superfamily only. Search: `MuDR` no hit.
- **P element**: Dfam lists no family classified as P element on the human lineage, but the human gene THAP9 is a domesticated P-element-related transposase that can mobilize P elements (PMID 23349291): a homologous human gene, no repeat. Search: `P_Dmel` no hit.
- **En/Spm (CACTA)**: Dfam 4.0 lists no family classified as CACTA/CMC on the human lineage. Search: `EnSpm` no hit.
- **Helitron**: Helitrons were first reported in a mammal in 2007, in the bat Myotis lucifugus (PMID 17261799); Dfam places 5 short Helitron-type families (Helitron1Na/1Nb/2Na/3Na_Mam, UCON99) on Eutheria/Theria/Amniota clades, so short relics in primates cannot be excluded. Search: `Hel8_Rcom` no hit; `HelA1c` no hit.
- **Bacterial element**: not a eukaryotic repeat; Dfam (eukaryotic repeats) has nothing like it on the human lineage, and a copy in a human sample would be a contaminant, a vector or a library-preparation artefact. Search: `Tn5` no hit; `Tn7` no hit; `Tn10` no hit; `Tn3` no hit; `Tn903` no hit; `Tn1000` no hit; `IS1` no hit; `IS3` no hit; `IS5` no hit; `IS26` no hit; `IS30` no hit; `IS150` no hit; `IS186` no hit; `IS200_St` no hit; `IS200_Ec` no hit.
- **IS630 family**: the bacterial branch of the IS630/Tc1-mariner superfamily (Dfam files IS630-like ISRm11 elements under Tc1-Mariner); human Tc1/mariner relics are distant relatives at the transposase level only. Search: `IS630` no hit.
- **Ty1/copia**: Dfam 4.0 lists 0 Copia families on the human lineage (human LTR families are ERV1, ERVK, ERVL, MaLR and gypsy-like). Search: `Ty1` no hit; `Ty4` no hit; `Ty5` no hit; `BARE1` no hit; `Tnt1` no hit; `Tto1` no hit; `copia` no hit.
- **Bel-Pao**: Dfam 4.0 lists 0 BEL-class LTR families on the human lineage. Search: `roo` no hit.
- **Ty3/gypsy**: Dfam 4.0 lists 25 Gypsy-class LTR families on the human lineage (ancient mammalian relics such as MamGyp, LTR81, LTR104_Mam) and domesticated gypsy-like genes exist, such as PEG10 (PMID 11318613). Related by superfamily only. Search: `Ty3` ERV24B_Prim E=2.9e-04 (341/5351 bp); `Tf1` ERV24_Prim E=3.4e-06 (666/4941 bp); `Tf2` ERV24_Prim E=1.2e-06 (665/4916 bp); `gypsy` ERV24B_Prim E=7.9e-03 (262/7469 bp); `mdg1` no hit; `e412` no hit; `e17_6` MamGyp-int E=3.6e-11 (326/7439 bp); `e297` ERV24B_Prim E=2.7e-06 (593/6995 bp); `blood` no hit; `ZAM` MamGyp-int E=1.9e-12 (917/8435 bp); `Cer1` MamGyp-int E=1.9e-06 (801/8865 bp); `sushi_ichi` no hit; `Athila` no hit; `Idefix` MamGyp-int E=8.3e-16 (757/7411 bp).
- **ERVK/betaretrovirus-like**: Dfam 4.0 lists 49 ERVK families (HERV-K) on the human lineage. Search: `IAP_MIA14` HERVK14C E=2.6e-248 (4225/7096 bp); `MusD` HERVK14C E=9.7e-295 (4206/7471 bp); `ETn` HERVK14C E=1.3e-08 (2190/8497 bp).
- **LINE-1**: Dfam 4.0 lists 145 L1 families on the human lineage; mouse and rat L1 are L1-clade LINEs like the human ones. Search: `L1Md_A2` L1M2_orf2 E=0 (4820/7713 bp); `L1Md_A101` L1M2_orf2 E=0 (4820/6596 bp); `RatL1_Dfam` L1M2_orf2 E=0 (4624/6884 bp).
- **L2 clade**: Dfam 4.0 lists 14 L2 families on the human lineage; ZfL2 is an L2-clade LINE (PMID 16356661). Search: `ZfL2` L2 E=1.1e-70 (2228/4151 bp).
- **CR1 clade**: Dfam 4.0 lists 26 CR1-clade families on the human lineage, among them L3. Search: `CR1_Gg` CR1-3_Croc E=0 (3607/4558 bp).
- **R2 clade**: Dfam 4.0 lists no family classified as R2 on the human lineage (the only R4-type LINE there is Mam_R4). Search: `R2Bm` no hit.
- **Jockey/I group**: Dfam 4.0 lists one I-Jockey family on the human lineage, X12_LINE (371 bp, Mammalia), a relic. Search: `jockey` no hit; `I_DM` no hit.
- **RTE/BovB**: Dfam 4.0 lists MamRTE1 and MamRTE2 (RTE-BovB) and L4_A/B/C and L5 (RTE-X) on the human lineage. Search: `BovB1_mMol` L4_B_Mam E=1.5e-03 (399/2191 bp).
- **7SL-derived SINE**: Dfam 4.0 lists 50 Alu families on the human lineage; mouse B1 and primate Alu both originate from the 7SL RNA gene (Dfam B1_Mm). Search: `B1_Mm` AluJr E=1.3e-20 (147/147 bp); `ID_B1` AluSx3 E=8.9e-21 (215/224 bp).
- **tRNA-derived SINE**: the head is derived from a tRNA gene, and the human genome has tRNA genes, MIR SINEs (5 families in Dfam) and other tRNA-derived SINEs. Search: `B2_Mm1a` tRNA-Lys-AAA E=1.8e-06 (70/193 bp); `B2_Mm2` tRNA-Ala-GCY_v E=1.0e-04 (81/195 bp).

The Dfam-sourced elements are on clades off the human lineage: P_Dmel and I_DM (melanogaster subgroup), B1_Mm and B2_Mm1a (Mus), B2_Mm2 (Murinae), ID_B1 (Myomorpha), Helitron-8_rCom (*Ricinus communis*), RatNor-3.124 (*Rattus norvegicus*), BovB1_mMol (*Molossus molossus*).

## Not found or left out

- **Sleeping Beauty**: no nucleotide record of the reconstructed transposon was found. Title searches of nuccore found nothing; the protein database has the transposase only in patent records and PDB chains, and the plasmid record JQ692169.1 (pT2/Gene-Trap, 8,002 bp) is a vector, not the element. The natural fish Tc1-like elements found (L48685.1, L48686.1, AB180665.1, EF685962.1, EF685963.1) are not SB and were not used.
- **Himar1**: the natural horn fly copies in GenBank (U11641-U11645) have transposase pseudogenes and the active Himar1 is described as a consensus built from them; no public nucleotide record of it was found. U11645.1:174-1483 (Hi6) is in the library as `mariner_Hi6`, labelled as a natural copy. Himar1 with the hyperactive C9 transposase works in human cells (PMID 16989604).
- **Tc3** (*C. elegans*): the only consensus found, Dfam DF000004136, has 13 ambiguous bases including an NN pair, which the no-N-run rule excludes; no GenBank record was found.
- **Bacteriophage Mu**: 36,717 bp (NC_000929.1, AF083977.1), over the 15 kb limit of the library.
- **Tos17** (rice): only flanking-sequence tags and short fragments in nuccore; no full-length record.
- **Bov-B** of cattle: only fragments of 489 to 538 bp (X05090.1, X71731.1-X71733.1); the Dfam family BovB1_mMol of a bat stands in, labelled as such.
- **Canine SINE**: only single genomic copies in GenBank (AF221611.1, AF250317.1, AJ239541.1) and nothing in Dfam; no consensus.
- **Rat L1**: the GenBank hits are RefSeq predictions; the Dfam RatNor-3.124 was used and then removed by the human check.
- **Ty2**: only KT203716.1, marked partial. **Hopscotch** (maize): the five complete records checked (JN205138, JN205139, JN205144, JN205150, JN205156) each hold a 10 N gap.
- Removed by the human check (they were asked for): `B1_Mm`, `B2_Mm2`, `ID_B1`, `L1Md_A2`, `L1Md_A101`, `RatL1_Dfam`.

## For the screen: things that look like a transfer and are not

- **Vectors and engineered cell lines.** piggyBac, Tol2, Frog Prince and Minos are tools: a human cell line made with them carries their ends, and any plasmid read joins them to the host by construction. Several bacterial transposons carry resistance genes that sit in common vectors (bla in Tn3, aph(3')-Ia in Tn903, neo in Tn5, tet in Tn10, dfrA1/sat2/aadA1 in the Tn7 record): carry-over of a plasmid, or a transgene, gives reads of them.
- **Tn5 adapters.** Tn5 tagmentation libraries (Nextera, ATAC-seq) carry a 19 bp mosaic end (CTGTCTCTTATACACATCT) at read ends, close to the 19 bp outer end of `Tn5`. A 25-mer check cannot see it; trim adapters before the screen.
- **Microbial contamination.** `IS1`, `IS3`, `IS5`, `IS30`, `IS150` and `IS186` are from *E. coli* (IS30 from K-12 itself, IS5 from a K-12 derivative), and `IS26` (Proteus), `IS200_St` (Salmonella) and `IS630` (Shigella) come from the original records of those hosts: a sample with bacterial reads gives reads of them (and bacterial DNA next to them is not human).
- **Kept sequences with relatives in human.** The nine marked `unsure` above are the ones to look at first if a transfer is called.
- **Masked stretches are N.** A read cannot match a donor over a masked stretch, so a junction that falls inside one is lost.

## Rebuilding and testing

```
python tools/mask_library.py data/ref_genomes/transposons/candidates_unmasked.fa data/ref_genomes/human/hg38.analysisSet.fa.gz \
    -k 25 --max-shared-share 0.02 --dust 2.0 --out nonhuman_tes.fa --report hg38_25mer.report.tsv --intervals hg38_25mer.intervals.tsv --summary hg38_25mer.summary.json
python tools/mask_library.py nonhuman_tes.fa data/ref_genomes/human/hg38.analysisSet.fa.gz -k 25 --max-shared-share 1 --max-masked-fraction 1 --out /tmp/again.fa   # windows_shared must be 0
```

The tool keeps only the library's k-mers in an open-addressing hash set (numpy arrays) and reads the genome once in chunks of 1 M bases (plain or gzip), so its memory does not grow with the genome. `python -m pytest tests/test_mask_library.py -q` in the engine container runs 31 tests on synthetic genomes of a few thousand bases: k-mer codes against a plain-Python definition, the hash set against a dict, chunking with different chunk sizes, line widths, case and gzip, windows that must not join two sequences or cross an N, repeated k-mers and their first place, thresholds, the DUST-style score, and a made-up element with a 150-base stretch of real hg38 (chr1:290,001-290,150) that is removed and one with a 30-base piece of it that is masked, on either strand, with the written library then checking clean. One more test confirms that stretch is in hg38 when the file is on the machine.

Dfam sequence search and the 25-mer check were run on 2026-12-22. Dfam release 4.0 (May 2026).
