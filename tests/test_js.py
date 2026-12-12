"""Run the browser-core JS unit checks under Node, if Node is installed."""

import shutil
import subprocess
from pathlib import Path

import pytest

NODE = shutil.which("node")


@pytest.mark.skipif(NODE is None, reason="node not installed")
@pytest.mark.parametrize("script", sorted(p.name for p in (Path(__file__).parent / "js").glob("*.mjs")))
def test_js(script):
    p = subprocess.run([NODE, str(Path(__file__).parent / "js" / script)], capture_output=True, text=True,
                       timeout=60, check=False)
    assert p.returncode == 0, p.stdout + p.stderr
