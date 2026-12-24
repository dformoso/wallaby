"""Runs the checks of parts of the page's code that no document test reaches (tools/page-units.mjs): the reads graph's rules (copies, weak evidence, the read that crosses a join,
the words of the pop-up), the order of the checklist and the live page's poll. The page's modules run under Node, so this test needs it."""
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_the_rules_of_the_reads_graph_the_order_and_the_poll_hold():
    done = subprocess.run(["node", str(ROOT / "tools" / "page-units.mjs")], capture_output=True, text=True, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr
