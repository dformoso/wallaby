"""Runs the checks of parts of the page's code that no document test reaches (tools/page-units.mjs): the reads graph's rules (copies, weak evidence, the read that crosses a join,
the words of the pop-up, why a donor match is not drawn to scale, the order in which a long list of rows is cut, the column of the xN badges), the order of the checklist and the live
page's poll. The page's modules run under Node, so the first test needs it; the second reads the page's source and runs anywhere."""
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "wallaby" / "site" / "js"


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_rules_of_the_reads_graph_the_order_and_the_poll_hold():
    done = subprocess.run(["node", str(ROOT / "tools" / "page-units.mjs")], capture_output=True, text=True, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr


def test_a_long_list_of_rows_is_ordered_before_it_is_cut_and_only_planrows_cuts_it():
    """The owner's rule (the longest donor overhang first, then hybrid pairs, then the rest) has to decide which rows a long list leaves out, so the rows are put in order first and cut after.
    That is done in one place, planRows (35-reads.js); the page (42-insertion.js) asks it and slices nothing itself. The Node check runs the rule on made-up reads; this one holds the shape
    of the code where Node is absent (the engine image)."""
    reads = (SITE / "35-reads.js").read_text(encoding="utf-8")
    insertion = (SITE / "42-insertion.js").read_text(encoding="utf-8")
    body = reads[reads.index("function planRows("):]
    body = body[: body.index("\n}\n")]
    assert "sort(byStrength)" in body, "planRows puts each list in the order of strength"
    assert body.count("cap(rank(") == 2 and "cap(strong)" not in body and "cap(faint)" not in body, "the strong rows and the weak rows are each cut after they are ranked"
    assert re.search(r"const byStrength = .*strengthOf\(b\) - strengthOf\(a\)", reads), "inside a kind the stronger row comes first"
    assert re.search(r"const byStrength = .*\(a\.weak \? 0 : GROUP_ORDER\.indexOf\(a\.group\)", reads), "the weak rows are one list for all kinds, so that a cut leaves out only the weakest"
    assert "pair.cross.unclear ? pair.cross.leastDonor : pair.cross.reach[1]" in reads and "overhangOf(b.pair) - overhangOf(a.pair)" in reads, "a read that fits together in more than one way stands by the least donor overhang of its ways, in the order of rows and in the picture"
    assert reads.count("slice(0, FIRST_ROWS)") == 1, "the cut of rows is made in planRows alone"
    assert "FIRST_ROWS" not in insertion and "planRows(" in insertion, "the page asks planRows and cuts nothing itself"
