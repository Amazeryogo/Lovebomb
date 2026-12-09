"""Every example in both wikis still runs and prints what the wiki says (slow: opt in with WIKI=1)."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

WIKI = Path(__file__).resolve().parent.parent / "wiki"


@pytest.mark.skipif(not os.environ.get("WIKI"), reason="slow; run with WIKI=1")
def test_wiki_examples_are_current():
    r = subprocess.run([sys.executable, str(WIKI / "build.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
