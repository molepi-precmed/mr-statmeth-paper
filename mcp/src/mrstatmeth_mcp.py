"""MCP server for the mr-statmeth-paper repository (see mcp/USAGE.md).

Run with a Python environment that has mcp/src/requirements.txt installed:

    python mcp/src/mrstatmeth_mcp.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True  # leave the checkout unchanged
sys.path.insert(0, str(Path(__file__).resolve().parent / "tools"))

from mrstatmeth_tools import mcp  # noqa: E402

if __name__ == "__main__":
    mcp.run()
