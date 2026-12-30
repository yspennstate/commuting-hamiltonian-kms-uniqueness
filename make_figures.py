"""Figures of the paper.  Every number in them is computed here, and the checks are asserted.

Writes fig_*.tex (TikZ) and figures_out.txt.  Standard library only.
  python make_figures.py
The centres Z_Lambda of the toric, colour, X-cube and grouped codes come from check_boundary_groups.py.
"""
import math
import random
from itertools import product

from check_boundary_groups import centre, colour_code, cut, dressed_toric, rank, toric_code, xcube

LOG = []


def say(line):
    LOG.append(line)
    print(line)


def write(name, body):
    with open(name, "w", encoding="utf-8", newline="\n") as f:
        f.write("% written by make_figures.py\n" + body)


def figure(name, inner, caption, label):
    write(name, "\\begin{figure}[tbp]\n\\centering\n" + inner + "\\caption{" + caption + "}\n\\label{" + label + "}\n\\end{figure}\n")


# --------------------------------------------------------------- toric code, exact sector kernels
def toric_counts(k):
    """Numbers of vertex and plaquette terms inside the square [-k,k]^2."""
    return (2 * k - 1) ** 2, (2 * k) ** 2


def pair_kernel(theta_in, theta_out):
    """t(eps', eps) for one of the two signs: product of independent signs inside and outside."""
    return {(e1, e): (1 + e * theta_in) * (1 + e * e1 * theta_out) / (2 * (1 + e1 * theta_in * theta_out))
            for e1 in (1, -1) for e in (1, -1)}


def kernel(va, vb, pa, pb):
    """4x4 matrix t(s', s), s = (eps, eta); va,vb mean tanh products of the vertex signs inside and outside."""
    tv, tp = pair_kernel(va, vb), pair_kernel(pa, pb)
    sectors = list(product((1, -1), repeat=2))
    return [[tv[(s1[0], s[0])] * tp[(s1[1], s[1])] for s in sectors] for s1 in sectors]


def uniform_kernel(beta, k0, k1):
    th = math.tanh(beta)
    v0, p0 = toric_counts(k0)
    v1, p1 = toric_counts(k1)
    return kernel(th ** v0, th ** (v1 - v0), th ** p0, th ** (p1 - p0))


def dobrushin(t):
    return max(sum(abs(a - b) for a, b in zip(r, s)) / 2 for r in t for s in t)


def brute_check():
    """Check the product formula by summing over every configuration of the signs, sides 1 and 2."""
    beta = 0.7
    rng = random.Random(7)
    worst = 0.0
    for count_in, count_all in ((toric_counts(1)[0], toric_counts(2)[0]), (toric_counts(1)[1], toric_counts(2)[1])):
        coupling = [rng.uniform(-1, 1) for _ in range(count_all)]
        joint = {}
        for conf in range(1 << count_all):
            weight, inner, total = 1.0, 1, 1
            for i in range(count_all):
                sign = -1 if conf >> i & 1 else 1
                weight *= math.exp(beta * coupling[i] * sign)
                total *= sign
                if i < count_in:
                    inner *= sign
            joint[(total, inner)] = joint.get((total, inner), 0.0) + weight
        ti = math.prod(math.tanh(beta * c) for c in coupling[:count_in])
        to = math.prod(math.tanh(beta * c) for c in coupling[count_in:])
        formula = pair_kernel(ti, to)
        for e1 in (1, -1):
            z = joint[(e1, 1)] + joint[(e1, -1)]
            for e in (1, -1):
                worst = max(worst, abs(joint[(e1, e)] / z - formula[(e1, e)]))
    say("kernel formula against the sum over all signs (9 vertex and 16 plaquette terms): largest error %.1e" % worst)
    assert worst < 1e-12


def fig_bratteli():
    beta = 2.0
    levels = (1, 3, 5)
    sectors = ["$++$", "$+-$", "$-+$", "$--$"]
    lines = ["\\begin{tikzpicture}[x=3.6cm,y=1.15cm]"]
    for col, k in enumerate(levels):
        for row, s in enumerate(sectors):
            lines.append("\\node[circle,draw,inner sep=1.2pt,minimum size=8mm] (n%d%d) at (%d,%d) {%s};" % (col, row, col, 3 - row, s))
        lines.append("\\node at (%d,4) {$S_{%d}$, $k=%d$};" % (col, col + 1, k))
    note = []
    for col in range(len(levels) - 1):
        t = uniform_kernel(beta, levels[col], levels[col + 1])
        for i1 in range(4):
            for i in range(4):
                w = t[i1][i]
                lines.append("\\draw[blue!70!black,line width=%.2fpt,opacity=%.2f] (n%d%d.west) -- (n%d%d.east);"
                             % (0.2 + 3.6 * w, 0.18 + 0.8 * w, col + 1, i1, col, i))
        note.append((min(min(r) for r in t), max(max(r) for r in t), dobrushin(t)))
        say("toric kernel beta=2 sides %d->%d: smallest entry %.4f, largest %.4f, contraction %.4f"
            % (levels[col], levels[col + 1], *note[-1]))
    lines.append("\\end{tikzpicture}\n")
    figure("fig_bratteli.tex", "\n".join(lines),
           "The sectors of the $\\Z_2$ toric code, $H=-\\sum_vA_v-\\sum_pB_p$, at $\\beta=2$ for the squares $[-k,k]^2$ with $k=1,3,5$. "
           "A node is a sector $(\\eps,\\eta)$: the products of $A_v$ and of $B_p$ inside the square. A line from a node of $S_{n+1}$ "
           "to a node of $S_n$ has width growing with the transition probability $t_n(s',s)$ of \\eqref{eq:compat}, computed from the "
           "closed formula \\eqref{eq:toricT}. In the two steps shown the four rows of $t_n$ differ from each other by at most "
           "$%.3f$ and $%.3f$ in total variation: a node of $S_n$ receives nearly the same weight from each of the four nodes to its "
           "right, which is why \\eqref{eq:compat} has one solution." % (note[0][2], note[1][2]),
           "fig:bratteli")


def fig_contraction():
    betas = [0.05 * i for i in range(1, 61)]
    curves = []
    for k0, k1, style in ((1, 3, "blue,thick"), (3, 5, "red!80!black,thick,densely dotted"),
                          (5, 7, "green!50!black,thick,dash dot")):
        pts = [(b, dobrushin(uniform_kernel(b, k0, k1))) for b in betas]
        curves.append(("$k=%d,%d$" % (k0, k1), style, pts))
        say("contraction sides %d->%d at beta = 1, 2, 3: %s" % (k0, k1, " ".join("%.3f" % dobrushin(uniform_kernel(b, k0, k1)) for b in (1, 2, 3))))
    bound = [(b, 1 - math.exp(-12 * b)) for b in betas]
    for _, _, pts in curves:
        assert all(v <= w + 1e-12 for (_, v), (_, w) in zip(pts, bound))
    body = ["\\begin{tikzpicture}", "\\begin{axis}[width=0.8\\textwidth,height=0.48\\textwidth,xlabel={$\\beta$},",
            "ylabel={contraction coefficient},ymin=0,ymax=1.05,xmin=0,xmax=3,legend style={at={(0.1,0.84)},anchor=north west},legend cell align=left]"]
    for name, style, pts in curves:
        body.append("\\addplot[%s,no marks] coordinates {%s};" % (style, "".join("(%.3f,%.5f)" % p for p in pts)))
        body.append("\\addlegendentry{exact, %s}" % name)
    body.append("\\addplot[black,dashed,no marks] coordinates {%s};" % "".join("(%.3f,%.5f)" % p for p in bound))
    body.append("\\addlegendentry{bound $1-e^{-12\\beta}$}")
    body += ["\\end{axis}", "\\end{tikzpicture}\n"]
    figure("fig_contraction.tex", "\n".join(body),
           "How fast the sectors forget the boundary. The coloured lines are the exact Dobrushin contraction coefficient of $t_n$ "
           "(half the largest $\\ell^1$ distance between two rows) for the toric code with all couplings $1$, between the squares "
           "$[-k,k]^2$ for the two values of $k$ shown. The dashed line is the bound $1-\\delta=1-e^{-6|\\beta|J}$ of Theorem~\\ref{thm:criterion} with "
           "$J=2$. The bound is far from sharp here, and it does not need to be: the theorem uses only that it does not depend "
           "on $n$.", "fig:contraction")


def fig_random():
    rng = random.Random(20261225)
    betas = [0.1 * i for i in range(1, 21)]
    pts, worst = [], 10 ** 9
    for b in betas:
        for _ in range(40):
            vi = [rng.uniform(-1, 1) for _ in range(toric_counts(1)[0])]
            vo = [rng.uniform(-1, 1) for _ in range(toric_counts(3)[0] - toric_counts(1)[0])]
            pi = [rng.uniform(-1, 1) for _ in range(toric_counts(1)[1])]
            po = [rng.uniform(-1, 1) for _ in range(toric_counts(3)[1] - toric_counts(1)[1])]
            f = lambda c: math.prod(math.tanh(b * x) for x in c)
            t = kernel(f(vi), f(vo), f(pi), f(po))
            ratio = min(min(r) for r in t) / (math.exp(-12 * b) / 4)
            worst = min(worst, ratio)
            pts.append((b + rng.uniform(-0.03, 0.03), math.log10(ratio)))
    say("Doeblin bound, %d random coupling sets: smallest t_min / (e^{-12 beta}/4) = %.3f" % (len(pts), worst))
    assert worst >= 1
    body = ["\\begin{tikzpicture}", "\\begin{axis}[width=0.8\\textwidth,height=0.45\\textwidth,xlabel={$\\beta$},",
            "ylabel={$\\log_{10}$ of smallest entry over bound},xmin=0,xmax=2.1,ymin=0]",
            "\\addplot[only marks,mark=*,mark size=0.6pt,blue!70!black] coordinates {%s};" % "".join("(%.3f,%.4f)" % p for p in pts),
            "\\end{axis}", "\\end{tikzpicture}\n"]
    figure("fig_random.tex", "\n".join(body),
           "Lemma~\\ref{lem:doeblin} with couplings which vary from term to term. For $\\beta=0.1,0.2,\\dots,2$ and $40$ random "
           "choices of couplings in $[-1,1]$ each, the smallest entry of the matrix $t_n$ between the squares $[-1,1]^2$ and $[-3,3]^2$, "
           "divided by the bound $e^{-6\\beta J}/4$ with $J=2$. All %d ratios are at least $%.2f$, so the bound holds with "
           "room to spare. (The points are shifted slightly sideways.)" % (len(pts), worst), "fig:random")


# --------------------------------------------------------------- colour code
CC_H = math.sqrt(3) / 2


def cc_xy(a, b):
    return a + b / 2, b * CC_H


def fig_colour():
    k = 3
    inside = lambda a, b: max(abs(a), abs(b), abs(a + b)) <= k
    tri = []
    for a, b in product(range(-k - 1, k + 1), repeat=2):
        for t in (((a, b), (a + 1, b), (a, b + 1)), ((a + 1, b), (a, b + 1), (a + 1, b + 1))):
            if all(inside(*v) for v in t):
                tri.append(t)
    dirs = [(-1, 1), (-1, 0), (0, -1), (1, -1), (1, 0), (0, 1)]
    cycle, v = [], (k, 0)
    for d in dirs:
        for _ in range(k):
            cycle.append(v)
            v = (v[0] + d[0], v[1] + d[1])
    assert len(cycle) == 6 * k and v == (k, 0)
    corner = [sum(1 for u in [(k, 0), (0, k), (-k, k), (-k, 0), (0, -k), (k, -k)] if u == w) for w in cycle]
    sols = []
    for c0, c1 in product((0, 1), repeat=2):
        c = [c0, c1]
        for i in range(1, 6 * k - 1):
            c.append((c[i - 1] + (0 if corner[i] else 1) * c[i]) % 2)
        n = 6 * k
        if all((c[(i + 1) % n] - c[i - 1] - (0 if corner[i] else 1) * c[i]) % 2 == 0 for i in range(n)):
            sols.append(c)
    assert len(sols) == 4
    say("colour code side 3: %d solutions of the boundary recursion" % len(sols))
    panels = []
    for idx, c in enumerate(sols):
        chosen = {v for v, b in zip(cycle, c) if b}
        lines = ["\\begin{tikzpicture}[scale=0.47]"]
        shaded = 0
        for t in tri:
            odd = sum(1 for v in t if v in chosen) % 2
            shaded += odd
            coords = "--".join("(%.3f,%.3f)" % cc_xy(*v) for v in t)
            lines.append("\\draw[gray!60%s] %s--cycle;" % (",fill=blue!30" if odd else "", coords))
        for v, b in zip(cycle, c):
            lines.append("\\filldraw[fill=%s,draw=black] (%.3f,%.3f) circle (5pt);" % (("black" if b else "white",) + cc_xy(*v)))
        lines.append("\\end{tikzpicture}")
        panels.append("\n".join(lines))
        say("  solution %d: %d vertices chosen, x has %d triangles" % (idx, len(chosen), shaded))
    inner = "\\hfill\n".join(panels) + "\n"
    figure("fig_colour.tex", inner,
           "The centre of the colour code on the hexagon of side $3$. Each panel is one of the four solutions of the recursion "
           "\\eqref{eq:rec}: the black boundary vertices are those with $c_i=1$, and the shaded triangles are the set "
           "$x=\\sum_ic_if_i$. These sets have an even overlap with every boundary set $f_j$, so both $X$ and $Z$ on them "
           "commute with all the truncated terms. With the two Pauli types this gives the sixteen elements of $Z_\\Lambda$.",
           "fig:colour")


# --------------------------------------------------------------- growth of the boundary groups
def haah_centre(L):
    """log2 of the order of Z_Lambda for Haah's cubic code on a cube of L^3 cells (two qubits each)."""
    pos = {}
    for v in product(range(L), repeat=3):
        for q in (0, 1):
            pos[(v, q)] = len(pos)
    f = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    g = [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
    add = lambda v, d, s: tuple(a + s * b for a, b in zip(v, d))
    xs, zs = [], []
    for x in product(range(-2, L + 2), repeat=3):
        sup = [(add(x, d, 1), 0) for d in f] + [(add(x, d, 1), 1) for d in g]
        xs.append(cut(pos, sup))
        sup = [(add(x, d, -1), 0) for d in g] + [(add(x, d, -1), 1) for d in f]
        zs.append(cut(pos, sup))
    cx, cz = centre([v for v in xs if v], [v for v in zs if v])
    return len(cx) + len(cz)


def toric3d_centre(L):
    """The same for the toric code on the edges of a cube with L edges along each side."""
    edges = {}
    for v in product(range(L + 1), repeat=3):
        for d in range(3):
            if v[d] < L:
                edges[(v, d)] = len(edges)

    def step(v, d, t):
        return tuple(c + t * (i == d) for i, c in enumerate(v))

    xs, zs = [], []
    for v in product(range(-1, L + 2), repeat=3):
        sup = []
        for d in range(3):
            sup += [(v, d), (step(v, d, -1), d)]
        xs.append(cut(edges, sup))
        for a, b in ((0, 1), (1, 2), (0, 2)):
            zs.append(cut(edges, [(v, a), (step(v, a, 1), b), (step(v, b, 1), a), (v, b)]))
    cx, cz = centre([v for v in xs if v], [v for v in zs if v])
    return len(cx) + len(cz)


def check_commute_haah():
    f = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    g = [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
    neg = lambda s: {tuple(-a for a in d) for d in s}
    for shift in product(range(-3, 4), repeat=3):
        moved = lambda s: {tuple(a + b for a, b in zip(d, shift)) for d in s}
        overlap = len(set(f) & moved(neg(g))) + len(set(g) & moved(neg(f)))
        assert overlap % 2 == 0


def fig_growth():
    check_commute_haah()
    data = {}
    data["toric code, $D=2$"] = [(2 * n, round(math.log2(toric_code(n)[1]))) for n in (1, 2, 3, 4, 5, 6)]
    data["colour code"] = [(2 * n, round(math.log2(colour_code(n)[1]))) for n in (2, 3, 4, 5, 6)]
    data["grouped plaquettes"] = [(2 * k, dressed_toric(k)[1]) for k in (2, 4, 6)]
    data["toric code, $D=3$"] = [(L, toric3d_centre(L)) for L in range(2, 9)]
    data["Haah's cubic code"] = [(L, haah_centre(L)) for L in range(2, 10)]
    data["X-cube"] = [(L, xcube(L)[1]) for L in (2, 3, 4, 5, 6, 7)]
    for name, pts in data.items():
        say("log2|Z| %s: %s" % (name, pts))
    styles = ["blue,mark=*", "red!80!black,mark=square*", "orange!90!black,mark=triangle*", "green!50!black,mark=diamond*",
              "violet,mark=pentagon*", "brown,mark=otimes*"]
    body = ["\\begin{tikzpicture}", "\\begin{semilogyaxis}[width=0.82\\textwidth,height=0.55\\textwidth,",
            "xlabel={side of the region},ylabel={$\\log_2|Z_\\Lambda|$},ymin=1,legend style={at={(0.5,-0.2)},anchor=north},",
            "legend columns=3,legend cell align=left]"]
    for (name, pts), style in zip(data.items(), styles):
        body.append("\\addplot[%s] coordinates {%s};" % (style, "".join("(%d,%d)" % p for p in pts)))
        body.append("\\addlegendentry{%s}" % name)
    body += ["\\end{semilogyaxis}", "\\end{tikzpicture}\n"]
    figure("fig_growth.tex", "\n".join(body),
           "The size of the boundary group, computed over $\\F_2$ from the truncated boundary terms "
           "(\\texttt{make\\_figures.py}). The horizontal axis is the side of the square or cube, and for the colour code the width $2k$ "
           "of the hexagon of side $k$. The centres of the toric code in the plane and of the colour code "
           "stay bounded, so Theorem~\\ref{thm:weyl} applies. The other four grow, and Theorem~\\ref{thm:free} treats three of "
           "them: Haah's cubic code, the X-cube model and the grouped plaquettes of Section~\\ref{sec:fail}. The toric code in "
           "three dimensions is not covered (Section~\\ref{sec:open}).", "fig:growth")


# --------------------------------------------------------------- Haah's code and Lemma away
def fig_fractal():
    base = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    f = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    g = [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
    panels = []
    for n in (2, 3, 4):
        # support of the Z operator on the first qubit: fbar^(2^n - 1), with fbar = f(1/t)
        sup = {(0, 0, 0)}
        for j in range(n):
            new = set()
            for p in sup:
                for d in base:
                    q = tuple(a - (b << j) for a, b in zip(p, d))
                    new ^= {q}
            sup = new
        assert len(sup) == 4 ** n
        # syndrome against every X generator: cell x anticommutes iff the overlap with x + supp f is odd
        syn = set()
        for p in sup:
            for d in f:
                syn ^= {tuple(a - b for a, b in zip(p, d))}
        N = 1 << n
        assert syn == {(0, 0, 0), (-N, 0, 0), (0, -N, 0), (0, 0, -N)}
        say("Haah code n=%d: operator on %d qubits, syndrome %d cells at distance %d" % (n, len(sup), len(syn), N))
        scale = 2.6 / (1 << n)
        ca, sa, ce, se = math.cos(0.5), math.sin(0.5), math.cos(0.38), math.sin(0.38)
        proj = lambda p: (scale * (ca * p[0] - sa * p[1]), scale * (ce * p[2] + se * (sa * p[0] + ca * p[1])))
        flat = [proj(p) for p in sup]
        near = min(math.dist(u, v) for i, u in enumerate(flat) for v in flat[i + 1:]) / scale
        say("  smallest distance of two projected qubits: %.3f lattice units" % near)
        lines = ["\\begin{tikzpicture}"]
        order = sorted(sup, key=lambda p: -sum(p))
        for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            corner = [(0, 0, 0), (-N, 0, 0), (0, -N, 0), (0, 0, -N)]
            lines.append("\\draw[gray!55,thin] (%.3f,%.3f) -- (%.3f,%.3f);" % (proj(corner[a]) + proj(corner[b])))
        for p in order:
            x, y = proj(p)
            lines.append("\\fill[blue!65!black] (%.3f,%.3f) circle (%.4fcm);" % (x, y, {2: 0.075, 3: 0.055, 4: 0.038}[n]))
        for p in syn:
            x, y = proj(p)
            lines.append("\\draw[red!85!black,line width=1.1pt] (%.3f,%.3f) circle (3.2pt);" % (x, y))
        lines.append("\\node at (0,%.2f) {$n=%d$};" % (-N * 1.25 * scale, n))
        lines.append("\\end{tikzpicture}")
        panels.append("\n".join(lines))
    figure("fig_fractal.tex", "\\hfill\n".join(panels) + "\n",
           "Lemma~\\ref{lem:away} for Haah's cubic code, seen at an angle. The blue dots are the "
           "$4^n$ qubits on which the operator $F_n$ acts by $Z$, the first qubit of each cell in the support of "
           "$\\bar f^{\\,2^n-1}$, where $f=1+t_1+t_2+t_3$. The red circles are the only four cells whose $X$ generator does "
           "not commute with $F_n$: one at the origin and three at distance $2^n$, the pattern of "
           "$\\bar f^{\\,2^n}=1+t_1^{-2^n}+t_2^{-2^n}+t_3^{-2^n}$. So one flux is flipped at the price of three more "
           "arbitrarily far away. The script checks both statements for $n=2,3,4$.", "fig:fractal")


# --------------------------------------------------------------- two states for the coupled plaquettes
def fig_magnetisation():
    bc = 0.5 * math.log(1 + math.sqrt(2))

    def m(x):
        return (1 - math.sinh(2 * x) ** -4) ** 0.125

    xs = [bc + (1.2 - bc) * (i / 60.0) ** 3 for i in range(0, 61)]
    up = [(x, 0.0 if i == 0 else m(x)) for i, x in enumerate(xs)]
    say("spontaneous magnetisation at beta K = 0.5, 0.7, 1.0: %.4f %.4f %.4f" % (m(0.5), m(0.7), m(1.0)))
    down = [(x, -y) for x, y in up]
    body = ["\\begin{tikzpicture}", "\\begin{axis}[width=0.72\\textwidth,height=0.45\\textwidth,xlabel={$\\beta K$},",
            "ylabel={$\\varphi(B_p)$},xmin=0,xmax=1.2,ymin=-1.1,ymax=1.1]",
            "\\addplot[blue,thick,no marks] coordinates {%s};" % "".join("(%.4f,%.4f)" % p for p in up),
            "\\addplot[red!80!black,thick,no marks] coordinates {%s};" % "".join("(%.4f,%.4f)" % p for p in down),
            "\\addplot[black,thick,no marks] coordinates {(0,0)(%.4f,0)};" % bc,
            "\\addplot[black,dashed,no marks] coordinates {(%.4f,-1.1)(%.4f,1.1)};" % (bc, bc),
            "\\end{axis}", "\\end{tikzpicture}\n"]
    figure("fig_magnetisation.tex", "\n".join(body),
           "The two equilibrium states of the toric code with plaquette couplings $-K\\sum_{p\\sim p'}B_pB_{p'}$: their "
           "values $\\varphi(B_p)$ are $\\pm(1-\\sinh^{-4}2\\beta K)^{1/8}$, the spontaneous magnetisation of the square "
           "lattice Ising model \\cite{Yang}, above the critical value $\\beta K=\\tfrac12\\log(1+\\sqrt2)$ (dashed). Below it "
           "the magnetisation vanishes and the two limits give $0$.",
           "fig:magnetisation")


# --------------------------------------------------------------- schematic pictures
def fig_regions():
    lines = ["\\begin{tikzpicture}[scale=0.95]", "\\draw[gray!55] (-0.6,-0.6) grid (5.6,5.6);",
             "\\draw[very thick] (1,1) rectangle (4,4);",
             # a vertex term inside, one crossing
             "\\draw[blue,line width=2.4pt] (2,3)--(3,3) (3,3)--(4,3) (3,2)--(3,3) (3,3)--(3,4);",
             "\\fill[blue] (3,3) circle (2.4pt);",
             "\\draw[red!80!black,line width=2.4pt] (1,1)--(2,1) (1,1)--(1,2);",
             "\\draw[red!80!black,line width=2.4pt,dashed] (0,1)--(1,1) (1,0)--(1,1);",
             "\\fill[red!80!black] (1,1) circle (2.4pt);",
             "\\fill[green!30] (4,2) rectangle (5,3);", "\\draw[green!45!black,line width=2.4pt] (4,2)--(4,3);",
             "\\node[font=\\small] at (2.5,4.45) {$\\Lambda$};",
             "\\node[font=\\small,blue] at (3.0,1.65) {inside};",
             "\\node[font=\\small,red!80!black,align=left] at (0.0,0.2) {crossing};",
             "\\end{tikzpicture}\n"]
    figure("fig_regions.tex", "\n".join(lines),
           "The objects of Section~\\ref{sec:sectors} for the toric code, $\\Lambda$ being the set of edges of the square. "
           "A vertex term inside $\\Lambda$ (blue) is part of $H_\\Lambda$. A term which crosses the boundary (red) sees "
           "only the edges in $\\Lambda$ (solid); a crossing plaquette (green) sees one edge. These truncations "
           "generate the algebra $\\B_\\Lambda$. Everything in $\\Cc_\\Lambda$, its commutant, commutes with the terms outside, "
           "which is why the dynamics of $\\Cc_\\Lambda$ is that of $H_\\Lambda$, and the minimal central projections of "
           "$\\Cc_\\Lambda$ are the sectors.", "fig:regions")


def fig_grouped():
    lines = ["\\begin{tikzpicture}[scale=0.9]", "\\draw[gray!55] (0,0) grid (7,2);",
             "\\draw[very thick] (6,-0.4)--(6,2.4);",
             "\\node[font=\\small] at (5.0,2.6) {inside};", "\\node[font=\\small] at (7.0,2.6) {outside};"]
    for j in (0, 1):
        for i in (0, 2, 4, 6):
            lines.append("\\node[font=\\small] at (%.1f,%.1f) {$p_1$};" % (i + 0.5, j + 0.5))
        for i in (1, 3, 5):
            lines.append("\\node[font=\\small] at (%.1f,%.1f) {$p_2$};" % (i + 0.5, j + 0.5))
    lines += ["\\draw[red!80!black,line width=1.8pt,rounded corners=2pt] (4.08,0.08) rectangle (6.92,0.92);",
              "\\draw[blue,line width=1.8pt] (4,0) rectangle (6,1);",
              "\\end{tikzpicture}\n"]
    figure("fig_grouped.tex", "\n".join(lines),
           "Grouped plaquettes. Along every row the plaquettes are paired, and the second generator $B_{p_2}$ of each pair is "
           "replaced by $B_{p_1}B_{p_2}B_{p_3}$ (red), where $p_3$ is the first plaquette of the next pair. At the right side "
           "of the square the plaquette $p_3$ lies outside, and both the new generator and $B_{p_3}$ cross the boundary. So "
           "$G_\\Lambda$ contains the cuts of both, whose product is $B_{p_1}B_{p_2}$ (blue) for the last pair of the row: one "
           "central element for every row.",
           "fig:grouped")


def fig_layer():
    lines = ["\\begin{tikzpicture}[scale=0.8]", "\\draw[gray!55] (-1,-1) grid (6,5);"]
    for i in range(-1, 6):
        for j in range(-1, 5):
            if 0 <= i <= 4 and 0 <= j <= 3:
                lines.append("\\fill[blue!25] (%d,%d) rectangle (%d,%d);" % (i, j, i + 1, j + 1))
            elif (-1 <= i <= 5 and -1 <= j <= 4):
                lines.append("\\fill[red!25] (%d,%d) rectangle (%d,%d);" % (i, j, i + 1, j + 1))
    lines += ["\\draw[gray!55] (-1,-1) grid (6,5);", "\\draw[very thick] (0,0) rectangle (5,4);", "\\end{tikzpicture}\n"]
    figure("fig_layer.tex", "\n".join(lines),
           "A layer of cubes of the X-cube model seen from above. The thick rectangle is the trace of $\\Lambda$. The product of "
           "all cube operators of the layer is $1$, so the product $V$ of the cubes inside $\\Lambda$ (blue) equals the product "
           "of the restrictions of the cubes which cross the boundary (red), for a layer well inside $\\Lambda$ in the third "
           "direction. Hence $V\\in G_\\Lambda$ although no single inside "
           "cube is, and the $V$ of different layers are independent.", "fig:layer")


def main():
    brute_check()
    fig_bratteli()
    fig_contraction()
    fig_random()
    fig_colour()
    fig_growth()
    fig_fractal()
    fig_magnetisation()
    fig_regions()
    fig_grouped()
    fig_layer()
    with open("figures_out.txt", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
