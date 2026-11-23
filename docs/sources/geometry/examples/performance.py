"""Performance: the figures of the page `docs/sources/geometry/performance.md`, drawn from the raw
outputs of the benchmarks kept in `docs/sources/geometry/bench`.

    python performance.py            # reads the outputs and checks the numbers the page quotes
    python performance.py --render   # also renders the figures of the page

The outputs are those of the benchmarks of `bench/`, run in release on the machine the page names.
This script runs no benchmark: to measure again, build `bench/` and replace the files.
"""
from __future__ import annotations

import argparse
import pathlib
import re
import sys

BENCH = pathlib.Path(__file__).resolve().parent.parent / "bench"


def evaluation():
    """Time of one point of a curve by degree: rows (degree, recursive ns, A2.3 ns, older evaluator ns)."""
    rows = []
    for line in (BENCH / "bench_eval_compare.txt").read_text().splitlines():
        m = re.match(r"^(\d+)\s+([\d.]+)\s+([\d.]+)\s+[\d.]+x\s+([\d.]+)$", line.strip())
        if m:
            rows.append((int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))))
    return rows


def against_occt():
    """The comparison with OpenCascade: {section title: [(size, gbs ms, occt ms, ratio)]}, the ratio
    being the time of OpenCascade over the time of gbs."""
    sections, current = {}, None
    for line in (BENCH / "bench_compare_occt.txt").read_text().splitlines():
        m = re.match(r"^\[(\w+)\]\s+(.*)$", line)
        if m:
            current = f"[{m.group(1)}] {re.split(' — | [(]', m.group(2))[0].strip()}"
            sections[current] = []
            continue
        m = re.match(r"^(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)x\s+\w+$", line.strip())
        if m and current:
            sections[current].append((int(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))))
    return sections


def closest_points():
    """Time per query of the closest-point searches, in microseconds: {case: time}."""
    cases = {}
    for line in (BENCH / "bench_extrema.txt").read_text().splitlines():
        m = re.match(r"^(.*?\((?:global|local)\))\s+([\d.]+) us", line)
        if m:
            cases[m.group(1).strip()] = float(m.group(2))
    return cases


def verify():
    """Checks that the raw outputs hold the numbers the page quotes."""
    rows = evaluation()
    assert [r[0] for r in rows] == [2, 3, 5, 7]
    by_degree = {r[0]: r for r in rows}
    assert by_degree[3][1:3] == (60.45, 7.20) and by_degree[7][1:3] == (2482.28, 34.44)

    sections = against_occt()
    assert len(sections) == 11

    def last(prefix):
        key = next(k for k in sections if k.startswith(prefix + " "))
        return sections[key][-1]

    assert last("[1]") == (1000000, 8.6466, 30.8599, 3.57)        # a point of a curve, per call
    assert last("[5]")[3] == 2.52 and last("[6]")[3] == 3.09      # surfaces
    assert last("[7]")[3] == 0.85                                 # interpolation: OpenCascade ahead
    assert sections[next(k for k in sections if k.startswith("[8] "))][0][3] == 9.42
    assert last("[8]")[3] == 1.79
    assert last("[9]")[3] == 5.32 and last("[10]")[3] == 0.35     # knot insertion, degree elevation

    cases = closest_points()
    assert cases["PC circle (global)"] == 3.7 and cases["PS sphere (local)"] == 2.7
    assert cases["CS sphere-segment (global)"] == 114.5
    return rows, sections, cases


def render(out=None):
    """Renders the figures of the page into `out` (default: docs/sources/geometry/images)."""
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import _geometry_render as rd

    folder = rd.images(out)
    rows, sections, _ = verify()

    # the time of a point by degree
    fig, ax = rd.figure(size=(1200, 560))
    degrees = [r[0] for r in rows]
    ax.semilogy(degrees, [r[1] for r in rows], "-o", color=rd.PALETTE[1], lw=2, label="recursive evaluation (before)")
    ax.semilogy(degrees, [r[3] for r in rows], "-o", color=rd.PALETTE[3], lw=2, label="eval_value_deboor_cox (allocates)")
    ax.semilogy(degrees, [r[2] for r in rows], "-o", color=rd.CURVE, lw=2.5, label="A2.3, no allocation (now)")
    ax.set_xticks(degrees)
    ax.set_xlabel("degree")
    ax.set_ylabel("time of one point of a curve, ns")
    ax.grid(True, which="both", color="#dddddd", lw=0.5)
    ax.legend(frameon=False)
    rd.save_figure(fig, folder / "pf_evaluation.png")

    # gbs against OpenCascade: the ratio of the times at the largest size of each case
    labels = ["curve point\nper call", "curve points\nbulk", "curve 1st\nderivative", "curve 2nd\nderivative",
              "surface\npoints", "surface\nd/du", "interpol.\n800 points", "interpol.\nconstraints",
              "approx.\n800 points", "knot\ninsertion", "degree\nelevation"]
    ratios = [rows_[-1][3] for rows_ in sections.values()]
    fig, ax = rd.figure(size=(1200, 600))
    colors = [rd.CURVE if r >= 1.0 else rd.PALETTE[1] for r in ratios]
    ax.bar(range(len(ratios)), ratios, color=colors)
    ax.axhline(1.0, color="#333333", lw=1)
    for k, r in enumerate(ratios):
        ax.text(k, r + 0.08, f"{r:.2f}", ha="center", fontsize=8)
    ax.set_xticks(range(len(ratios)))
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("time of OpenCascade / time of gbs")
    rd.save_figure(fig, folder / "pf_occt.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--render", action="store_true", help="also render the figures of the page")
    parser.add_argument("--out", help="folder of the figures (default: docs/sources/geometry/images)")
    args = parser.parse_args()
    verify()
    print("performance: all checks passed")
    if args.render:
        render(args.out)


if __name__ == "__main__":
    main()
