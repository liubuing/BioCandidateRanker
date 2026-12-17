"""Static governance guards for the public-research package.

中文：公开研究包的静态治理保护。
"""

from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "src" / "biocandidate" / "public_research"
ENTRYPOINT = ROOT / "scripts" / "run_public_research.py"


def test_public_research_never_calls_finalize():
    for path in [*PACKAGE.glob("*.py"), ENTRYPOINT]:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                called = node.func.attr if isinstance(node.func, ast.Attribute) else getattr(node.func, "id", "")
                assert called != "finalize", path


def test_public_research_does_not_import_the_lab_store():
    # The public workflows use independent public-data artifacts. The lab store
    # is the governed live-intake boundary and is not a source for this package.
    for path in PACKAGE.glob("*.py"):
        text = path.read_text(encoding="utf-8")
        assert "from biocandidate.lab.store" not in text, path
        assert "import biocandidate.lab.store" not in text, path
