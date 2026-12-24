# The first 20 insertions, before and after the checks

Real results of 42 samples (2026-12-24), 16,691 insertions. Before: the engine's order (tier, then samples, then fragments). After: the page's order (reads kept first, a join read through before pairs alone, the fewest failed checks, the engine's level, an LTR bonus, then fragments). `checks` is failed of the checks that apply; `+` passed, `-` failed, `.` does not apply or is not known (joined, reach, split share, pairs, shared bases, gap, chance, clean), `*` an LTR end.

A join read through comes before the failed checks because a call with no join has three checks that cannot apply to it (reach, shared bases, the gap), so it has fewer that can fail: counting failures alone put pair-only calls above calls with a join that passed as many checks (the rule asked for the other way round). Before that change (the first version of this page) #6770 stood 78th, #1715 91st, #2566 116th and #16021 142nd; the first 20 were the same.

| # | Before (engine) | Level | After (checks) | Failed | Checks |
|---|---|---|---|---|---|
| 1 | #16023 HHV-6B chrM:10,934 | 1 | #1242 HIV-1 chr1:211,274,643 (engine 23) | 0 of 8 | `++++++++*` |
| 2 | #7329 HPV18 chr8:127,218,387 | 1 | #10408 KSHV chr12:108,689,368 (engine 20) | 0 of 7 | `+++++.++` |
| 3 | #14568 HAdV-5 chr19:43,193,132 | 1 | #10402 KSHV chr12:108,566,124 (engine 21) | 0 of 7 | `+++++.++` |
| 4 | #7330 HPV18 chr8:127,222,010 | 1 | #14568 HAdV-5 chr19:43,193,132 (engine 3) | 0 of 8 | `++++++++` |
| 5 | #558 EBV chr1:48,201,118 | 1 | #7329 HPV18 chr8:127,218,387 (engine 2) | 0 of 7 | `+++++.++` |
| 6 | #6770 KSHV chr7:155,571,025 | 1 | #856 HTLV-1 chr1:121,509,473 (engine 16) | 0 of 8 | `++++++++` |
| 7 | #7331 HPV18 chr8:127,229,303 | 1 | #7330 HPV18 chr8:127,222,010 (engine 4) | 0 of 7 | `+++++.++` |
| 8 | #10994 KSHV chr13:113,363,981 | 1 | #4433 HTLV-1 chr5:33,657,727 (engine 24) | 0 of 8 | `++++++++` |
| 9 | #3644 EBV chr4:3,788,203 | 1 | #7331 HPV18 chr8:127,229,303 (engine 7) | 0 of 7 | `+++++.++` |
| 10 | #6187 KSHV chr7:49,775,405 | 1 | #2245 HTLV-1 chr2:147,520,340 (engine 25) | 0 of 7 | `+++++.++` |
| 11 | #6630 EBV chr7:135,976,926 | 1 | #9740 HTLV-1 chr11:118,960,221 (engine 31) | 0 of 7 | `+++++.++` |
| 12 | #10129 KSHV chr12:52,006,879 | 1 | #7085 HTLV-1 chr8:59,059,023 (engine 28) | 0 of 8 | `++++++++` |
| 13 | #10647 KSHV chr12:132,556,605 | 1 | #5646 HTLV-1 chr6:134,981,856 (engine 30) | 0 of 8 | `++++++++` |
| 14 | #16021 HHV-6B chrM:5,066 | 1 | #14665 HTLV-1 chr19:48,985,672 (engine 36) | 0 of 8 | `++++++++` |
| 15 | #5745 KSHV chr6:156,778,894 | 1 | #4512 HTLV-1 chr5:61,535,883 (engine 35) | 0 of 8 | `++++++++` |
| 16 | #856 HTLV-1 chr1:121,509,473 | 1 | #16667 HTLV-1 chrX:156,002,366 (engine 26) | 0 of 8 | `++++++++` |
| 17 | #3983 KSHV chr4:93,407,807 | 1 | #11545 HTLV-1 chr15:24,781,494 (engine 32) | 0 of 8 | `++++++++` |
| 18 | #13996 KSHV chr19:2,037,676 | 1 | #11653 HTLV-1 chr15:43,031,659 (engine 29) | 0 of 8 | `++++++++` |
| 19 | #11783 HIV-1 chr15:67,840,045 | 1 | #9863 SV40 chr12:1,223,354 (engine 22) | 0 of 7 | `+++++.++` |
| 20 | #10408 KSHV chr12:108,689,368 | 1 | #7766 HTLV-1 chr9:85,568,210 (engine 40) | 0 of 8 | `++++++++` |

Where the ones that the engine ranked high but the checks do not trust now stand:

| Insertion | Engine rank | Page place | Checks | Why |
|---|---|---|---|---|
| #16023 HHV-6B chrM:10,934 | 1 | 41 | `+-+++.+-` | mitochondrial genome; reach on the donor 23 bases |
| #16021 HHV-6B chrM:5,066 | 14 | 61 | `--+-+.+-` | mitochondrial genome; 1 split fragment; reach on the donor 21 bases |
| #6770 KSHV chr7:155,571,025 | 6 | 46 | `+--++.+-` | reach on the donor 24 bases (35 needed), 9.6% split reads (10% needed), most reads fit other places (KSHV) |
| #1715 KSHV chr2:32,916,327 | 43 | 96 | `-.--..++` | no join read through (no split read at its best join, 0.1% split reads); 1 distinct pair of the 6,899 stored fits only here (3 in 3 places are needed); the same place in 13 samples (KSHV) |
| #2566 KSHV chr2:230,047,595 | 106 | 121 | `-.--..++` | no split read; 6 distinct pairs in 2 places (3 places are needed) |
