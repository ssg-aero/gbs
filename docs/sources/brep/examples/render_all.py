"""Renders every figure of the BREP guide into `docs/sources/brep/images` (or `--out`): runs each
example script of this folder, checks its results, then renders its figures off screen.

    python render_all.py
    python render_all.py getting_started   # only some chapters

On Linux without a display, run it under `xvfb-run -a`.
"""
from __future__ import annotations

import argparse
import importlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# the example scripts, in the order of the chapters of the guide
CHAPTERS = ["getting_started", "concepts", "building", "exploring", "editing", "sweeps", "booleans", "offsets", "fillets", "blade_root", "pockets", "conics", "g2",
            "face_blends", "partial_strips", "full_round", "full_round_sets", "nsided", "meshing", "exchange"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("chapters", nargs="*", default=CHAPTERS, help="example scripts to run (default: all)")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/brep/images)")
    args = parser.parse_args()
    for name in args.chapters:
        module = importlib.import_module(name)
        module.verify()
        module.render(args.out)


if __name__ == "__main__":
    main()
