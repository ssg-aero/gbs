"""Generates the small IGES test files of tests/in/iges (ASCII fixed-line form, IGES 5.3).

Usage: python make_test_files.py tests/in/iges

Each file is written by hand, entity by entity: the columns, sequence numbers, DE and P pointers
and the Terminate section are made right here. Read by tests/tests_iges_read.cpp and
python/tests/test_iges.py.
"""
import math
import os
import re
import sys

OUT = sys.argv[1]


def r(x, d=False):
    """A real as IGES writes it: with a point or an exponent; `d`: FORTRAN double exponent D."""
    x = float(x)
    if x == int(x) and abs(x) < 1e15:
        return f"{int(x)}."
    s = f"{x:.17G}"
    if "E" in s:
        m, e = s.split("E")
        if "." not in m:
            m += "."
        s = m + ("D" if d else "E") + e
    return s


def h(s):
    """Hollerith string."""
    return f"{len(s)}H{s}"


class Iges:
    def __init__(self, name, units_flag=2, units_name="MM", pd=",", rd=";", resolution=1e-6, eol="\n", d_exponent=False):
        self.name = name
        self.ents = []  # (type, params text, form, transform, status, label, subscript)
        self.units = (units_flag, units_name)
        self.pd, self.rd = pd, rd
        self.resolution = resolution
        self.eol = eol
        self.d = d_exponent

    def add(self, type_, params, form=0, transform=0, status="00000000", label="", subscript=0):
        """Adds an entity; params: list of str (already formatted); returns its DE pointer."""
        self.ents.append((type_, params, form, transform, status, label, subscript))
        return 2 * len(self.ents) - 1

    def R(self, x):
        return r(x, self.d)

    # entities ---------------------------------------------------------------
    def point(self, p, **k):
        return self.add(116, [self.R(c) for c in p] + ["0"], **k)

    def line(self, a, b, **k):
        return self.add(110, [self.R(c) for c in list(a) + list(b)], **k)

    def arc(self, zt, c, s, e, **k):
        return self.add(100, [self.R(x) for x in (zt, c[0], c[1], s[0], s[1], e[0], e[1])], **k)

    def composite(self, segs, **k):
        return self.add(102, [str(len(segs))] + [str(s) for s in segs], **k)

    def matrix(self, rot, t, **k):
        p = []
        for i in range(3):
            p += [self.R(rot[i][j]) for j in range(3)] + [self.R(t[i])]
        return self.add(124, p, **k)

    def bspline(self, degree, knots, weights, poles, v0, v1, polynomial=False, periodic=False, **k):
        p = [str(len(poles) - 1), str(degree), "0", "0", "1" if polynomial else "0", "1" if periodic else "0"]
        p += [self.R(x) for x in knots] + [self.R(w) for w in weights]
        for q in poles:
            p += [self.R(c) for c in q]
        p += [self.R(v0), self.R(v1), "0.", "0.", "1."]
        return self.add(126, p, **k)

    def bspline_surface(self, du, dv, ku, kv, weights, poles, bounds, polynomial=False, **k):
        """poles: list over v of lists over u (u fastest when written)."""
        nu, nv = len(poles[0]), len(poles)
        p = [str(nu - 1), str(nv - 1), str(du), str(dv), "0", "0", "1" if polynomial else "0", "0", "0"]
        p += [self.R(x) for x in ku] + [self.R(x) for x in kv]
        p += [self.R(w) for row in weights for w in row]
        for row in poles:
            for q in row:
                p += [self.R(c) for c in q]
        p += [self.R(b) for b in bounds]
        return self.add(128, p, **k)

    # writing ----------------------------------------------------------------
    def global_tokens(self):
        """The fields of the Global section, each with its delimiter."""
        pd, rd = self.pd, self.rd
        f1 = "" if pd == "," else h(pd)
        f2 = "" if rd == ";" else h(rd)
        fields = [f1, f2, h("gbs test"), h(self.name), h("gbs make_test_files.py"), h("1.0"), "32", "38", "6", "308", "15",
                  h("gbs test"), "1.", str(self.units[0]), h(self.units[1]), "1", "0.1", h("20261217.120000"),
                  self.R(self.resolution), "1000.", h("gbs"), h("ssg-aero"), "11", "0", h("20261217.120000")]
        return [f + (pd if k + 1 < len(fields) else rd) for k, f in enumerate(fields)]

    @staticmethod
    def pack(tokens, width):
        """Lines of `width` columns holding the tokens (each with its delimiter), cut between them as IGES
        writers do: only a Hollerith string (or a token longer than a line) goes on across a line end."""
        lines = [""]
        for tok in tokens:
            hollerith = re.match(r"\s*\d+[Hh]", tok) is not None
            if not hollerith and lines[-1] and len(lines[-1]) + len(tok) > width:
                lines.append("")
            while len(lines[-1]) + len(tok) > width:
                room = width - len(lines[-1])
                lines[-1] += tok[:room]
                tok = tok[room:]
                lines.append("")
            lines[-1] += tok
        if len(lines) > 1 and not lines[-1]:
            lines.pop()
        return [l.ljust(width) for l in lines]

    def text(self):
        def chunks(s, w):
            out = [s[i:i + w].ljust(w) for i in range(0, len(s), w)]
            return out or [" " * w]

        S = [c + f"S{i + 1:7d}" for i, c in enumerate(chunks("gbs IGES reader test file: " + self.name, 72))]
        G = [c + f"G{i + 1:7d}" for i, c in enumerate(self.pack(self.global_tokens(), 72))]
        D, P = [], []
        for i, (t, params, form, tr, status, label, sub) in enumerate(self.ents):
            de = 2 * i + 1
            toks = [str(t)] + params
            lines = self.pack([tok + (self.pd if k + 1 < len(toks) else self.rd) for k, tok in enumerate(toks)], 64)
            first = len(P) + 1
            for l in lines:
                P.append(l.ljust(64) + f" {de:7d}P{len(P) + 1:7d}")
            D.append(f"{t:8d}{first:8d}{0:8d}{0:8d}{0:8d}{0:8d}{tr:8d}{0:8d}{status}D{len(D) + 1:7d}")
            D.append(f"{t:8d}{0:8d}{0:8d}{len(lines):8d}{form:8d}{'':8s}{'':8s}{label:>8s}{sub:8d}D{len(D) + 1:7d}")
        T = f"S{len(S):7d}G{len(G):7d}D{len(D):7d}P{len(P):7d}".ljust(72) + f"T{1:7d}"
        return self.eol.join(S + G + D + P + [T]) + self.eol

    def write(self):
        with open(os.path.join(OUT, self.name), "w", newline="") as f:
            f.write(self.text())


DEP = "00010000"   # physically dependent
PARAM = "00010500" # dependent, parameter space
W = math.sqrt(0.5)

# 126: polynomial cubic, rational quarter circle, periodic (unclamped) cubic, cubic restricted to [0.25, 0.75]
f = Iges("nurbs_curves.igs")
f.bspline(3, [0, 0, 0, 0, 1, 1, 1, 1], [1, 1, 1, 1], [(0, 0, 0), (1, 2, 0), (2, 2, 0), (3, 0, 1)], 0, 1, polynomial=True, label="BEZIER")
f.bspline(2, [0, 0, 0, 1, 1, 1], [1, W, 1], [(2, 0, 0), (2, 2, 0), (0, 2, 0)], 0, 1, label="QCIRCLE")
f.bspline(3, [0, 1, 2, 3, 4, 5, 6, 7], [1, 1, 1, 1], [(0, 0, 0), (6, 0, 0), (6, 6, 0), (0, 6, 0)], 3, 4, periodic=True, label="UNIFORM")
f.bspline(3, [0, 0, 0, 0, 1, 1, 1, 1], [1, 1, 1, 1], [(0, 0, 0), (1, 2, 0), (2, 2, 0), (3, 0, 1)], 0.25, 0.75, label="PART")
f.write()

# 128: quarter of a cylinder of radius 1 and height 2 (rational in u), u along the arc
f = Iges("nurbs_surface.igs")
f.bspline_surface(2, 1, [0, 0, 0, 1, 1, 1], [0, 0, 2, 2], [[1, W, 1], [1, W, 1]],
                  [[(1, 0, 0), (1, 1, 0), (0, 1, 0)], [(1, 0, 2), (1, 1, 2), (0, 1, 2)]], [0, 1, 0, 2], label="CYL")
f.write()

# 110, 100 in the plane z = 1.5, 102 of a line, an arc and a line
f = Iges("line_arc_composite.igs")
f.line((0, 0, 0), (1, 0, 0), label="LINE")
f.arc(1.5, (0, 0), (2, 0), (0, 2), label="ARC")
a = f.line((0, 0, 0), (1, 0, 0), status=DEP)
b = f.arc(0, (1, 1), (1, 0), (2, 1), status=DEP)
c = f.line((2, 1, 0), (2, 3, 0), status=DEP)
f.composite([a, b, c], label="PATH")
f.write()

# 124 chained: a point and an arc under a rotation of 90 degrees about z and a translation (1, 0, 0),
# itself under a translation (0, 0, 5)
f = Iges("transform.igs")
f.point((1, 0, 0), transform=3)
f.matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]], [1, 0, 0], transform=5)
f.matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0, 0, 5])
f.arc(0, (0, 0), (1, 0), (1, 0), transform=3)
f.write()

# 120: the segment (2, 0, 0)-(2, 0, 1) around the z axis, a full turn; 122: a quarter circle extruded to z = 3
f = Iges("revolution_tabcyl.igs")
ax = f.line((0, 0, 0), (0, 0, 1), status=DEP)
g = f.line((2, 0, 0), (2, 0, 1), status=DEP)
f.add(120, [str(ax), str(g), "0.", r(2 * math.pi)], label="REV")
d = f.arc(0, (0, 0), (1, 0), (0, 1), status=DEP)
f.add(122, [str(d), "1.", "0.", "3."], label="TABCYL")
f.write()

# 118 form 1 between two lines, the second reversed (DIRFLG = 1)
f = Iges("ruled.igs")
l1 = f.line((0, 0, 0), (1, 0, 0), status=DEP)
l2 = f.line((1, 1, 1), (0, 1, 1), status=DEP)
f.add(118, [str(l1), str(l2), "1", "0"], form=1, label="RULED")
f.write()

# 112: two cubic pieces on [0, 2] and [2, 3]
f = Iges("spline112.igs")
p = ["3", "2", "3", "2", "0.", "2.", "3."]
p += ["1.", "2.", "3.", "4.", "0.", "1.", "0.", "0.", "0.", "0.", "0.", "1."]
p += ["49.", "1.", "0.", "0.", "2.", "0.", "-1.", "0.", "8.", "0.", "0.", "0.5"]
p += ["0."] * 12
f.add(112, p, label="SPLINE")
f.write()

# 144: a plane [0, 2] x [0, 2] with an outer boundary (model space lines and parameter space 126) and a
# triangular hole (model space only), plus a 144 on its natural bounds
f = Iges("trimmed.igs")
plane = f.bspline_surface(1, 1, [0, 0, 2, 2], [0, 0, 2, 2], [[1, 1], [1, 1]],
                          [[(0, 0, 0), (2, 0, 0)], [(0, 2, 0), (2, 2, 0)]], [0, 2, 0, 2], polynomial=True, status=DEP)
corners = [(0, 0), (2, 0), (2, 2), (0, 2)]
uv = [f.bspline(1, [0, 0, 1, 1], [1, 1], [(*corners[i], 0), (*corners[(i + 1) % 4], 0)], 0, 1, polynomial=True, status=PARAM) for i in range(4)]
bptr = f.composite(uv, status=PARAM)
xyz = [f.line((*corners[i], 0), (*corners[(i + 1) % 4], 0), status=DEP) for i in range(4)]
cptr = f.composite(xyz, status=DEP)
outer = f.add(142, ["0", str(plane), str(bptr), str(cptr), "2"], status=DEP)
tri = [(0.5, 0.5), (1, 0.5), (0.5, 1)]
hole = f.composite([f.line((*tri[i], 0), (*tri[(i + 1) % 3], 0), status=DEP) for i in range(3)], status=DEP)
inner = f.add(142, ["0", str(plane), "0", str(hole), "0"], status=DEP)
f.add(144, [str(plane), "1", "1", str(outer), str(inner)], label="FACE")
f.add(144, [str(plane), "0", "0", "0"], label="NATURAL")
f.write()

# units: inches by flag, and by name
for name, flag, uname in (("units_inch.igs", 1, "INCH"), ("units_named.igs", 3, "INCH")):
    f = Iges(name, units_flag=flag, units_name=uname)
    f.line((0, 0, 0), (1, 2, 3))
    f.point((1, 1, 1))
    f.write()

# entities not read: 186 (BREP solid), 308 (subfigure), 999 (unknown) unsupported; 314, 402, 406 ignored
f = Iges("unsupported.igs")
f.add(186, ["0", "1", "0"])
f.add(308, ["0", h("SUB"), "0"])
f.add(999, ["1"])
f.add(314, ["10.", "20.", "30."])
f.add(402, ["0"], form=1)
f.add(406, ["1", h("name")], form=15)
f.point((1, 2, 3))
f.write()

# non default delimiters (';' between parameters, '/' at the end of records), exponents D
f = Iges("custom_delims.igs", pd=";", rd="/", d_exponent=True)
f.line((0, 0, 0), (1e-3, 2.5e-7, 1), label="LINE")
f.add(116, ["1.", "2.", "3.", "0", "0", "1", "5"])
f.add(406, ["1", h("a;b/c")], form=15)
f.write()

# CR LF line ends
f = Iges("crlf.igs", eol="\r\n")
f.line((0, 0, 0), (1, 1, 1))
f.write()
