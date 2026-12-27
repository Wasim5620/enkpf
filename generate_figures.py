"""Run the figure notebook from the package directory using this Python interpreter."""
from __future__ import annotations

import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parent
NOTEBOOK = ROOT / "Figures_Only.ipynb"


def notebook_cells():
    """Validate the plain Python cells before executing any of them."""
    notebook = json.loads(NOTEBOOK.read_text(encoding="utf-8-sig"))
    cells = [
        compile("".join(cell["source"]), f"{NOTEBOOK.name} cell {index}", "exec")
        for index, cell in enumerate(notebook["cells"], 1)
        if cell["cell_type"] == "code" and "".join(cell["source"]).strip()
    ]
    if not cells:
        raise ValueError(f"No Python cells in {NOTEBOOK.name}")
    return cells


def main():
    # These cells are ordinary Python. Sharing one namespace preserves the
    # notebook's execution order without launching a separate Jupyter kernel.
    os.environ["MPLBACKEND"] = "Agg"
    os.chdir(ROOT)
    cells = notebook_cells()
    output = ROOT / "Figures"
    previous = {p: p.stat().st_mtime_ns for p in output.glob("*") if p.is_file()}
    namespace = {"__name__": "__main__"}
    for index, code in enumerate(cells, 1):
        print(f"Running figure cell {index} of {len(cells)}", flush=True)
        exec(code, namespace)
    written = {p for p in output.glob("*") if p.is_file()
               and p.stat().st_size and p.stat().st_mtime_ns != previous.get(p)}
    pairs = [p for p in written if p.suffix == ".pdf" and p.with_suffix(".png") in written]
    if len(pairs) != 10:
        raise RuntimeError(f"Expected 10 fresh PDF and PNG pairs. Found {len(pairs)} in {output}.")
    print(f"Verified {len(pairs)} figure pairs in {pairs[0].parent}.")


if __name__ == "__main__":
    main()
