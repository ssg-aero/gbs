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
CHAPTERS = ["getting_started", "concepts", "building", "exploring", "editing", "sweeps", "booleans", "offsets", "fillets", "nsided", "meshing", "exchange"]

# the scripts of sections on pull requests merged after the version the pages describe: each has
# `available()`, false while the module loaded lacks the behaviour of its pull request (pockets:
# pull request #244; conics: #242; g2: #245; face_blends: #246; partial_strips: #249; full_round: stage 8, PR 3, in review)
NEWER = ["pockets", "conics", "g2", "face_blends", "partial_strips", "full_round"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("chapters", nargs="*", default=CHAPTERS + NEWER, help="example scripts to run (default: all)")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/brep/images)")
    args = parser.parse_args()
    for name in args.chapters:
        module = importlib.import_module(name)
        if name in NEWER and not module.available():
            print(f"skipped {name}: the module loaded lacks its pull request")
            continue
        module.verify()
        module.render(args.out)


if __name__ == "__main__":
    main()
