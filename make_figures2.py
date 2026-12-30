"""Writes nine figures of the paper: fig_split, fig_decay, fig_s3, fig_sectors, fig_flip, fig_frob,
fig_newton, fig_xcube and fig_haah. Standard library only.

    python3 make_figures2.py
"""
import math


def figure(name, body, caption, label):
    text = ("% written by make_figures2.py\n\\begin{figure}[tbp]\n\\centering\n" + body
            + "\\caption{" + caption + "}\n\\label{" + label + "}\n\\end{figure}\n")
    with open(name, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def split():
    out = ["\\begin{tikzpicture}[scale=0.62]"]
    inner = (2, 8, 1, 6)   # x0, x1, y0, y1 of the smaller region
    red = [(7, 3), (7, 4)]  # the two sites of R_n
    touched = set()
    for (sx, sy) in red:
        for cx in (sx - 1, sx):
            for cy in (sy - 1, sy):
                touched.add((cx, cy))
    for cx, cy in sorted(touched):
        out.append("\\fill[red!25] (%d,%d) rectangle (%d,%d);" % (cx, cy, cx + 1, cy + 1))
    out.append("\\draw[gray!55] (0,0) grid (10,7);")
    out.append("\\draw[thick] (0,0) rectangle (10,7);")
    out.append("\\draw[thick,blue!70] (%d,%d) rectangle (%d,%d);" % (inner[0], inner[2], inner[1], inner[3]))
    for (sx, sy) in red:
        out.append("\\fill[red!80!black] (%d,%d) circle (3.2pt);" % (sx, sy))
    out.append("\\node[left] at (0,6.5) {$\\Lambda_{n+1}$};")
    out.append("\\node[left] at (0,5.4) {$\\Lambda_n$};")
    out.append("\\draw[blue!70] (0,5.4)--(2,5.4);")
    out.append("\\node[right] at (10,3.5) {$R_n$};")
    out.append("\\draw[red!80!black] (7,3.5)--(10,3.5);")
    out.append("\\end{tikzpicture}\n")
    figure("fig_split.tex", "\n".join(out),
           "The splitting of $H_{n+1}$ in the proof of Lemma~\\ref{lem:doeblin}, for terms on the squares of a "
           "grid. $H''$ consists of the terms which meet $R_n$ (shaded), at most $M$ of them, and $H'$ of all "
           "others, which commute with every unitary operator on $R_n$.", "fig:split")


def decay():
    out = ["\\begin{tikzpicture}[scale=0.9]"]
    radii = [(1.0, "\\Lambda_m"), (2.3, "\\Lambda_{m+1}"), (3.9, "\\Lambda_{n-1}"), (5.2, "\\Lambda_n")]
    for r, name in radii:
        out.append("\\draw (-%.2f,-%.2f) rectangle (%.2f,%.2f);" % (r, 0.62 * r, r, 0.62 * r))
        out.append("\\node[above] at (%.2f,%.2f) {$%s$};" % (r - 0.45, 0.62 * r - 0.02, name))
    out.append("\\node at (0,0) {$X$};")
    out.append("\\node at (6.3,0.0) {$Y$};")
    out.append("\\draw[->,thick,blue!70] (-5.05,-0.2)--(-4.05,-0.2) node[midway,below] {$t_{n-1}$};")
    out.append("\\node at (-3.1,-0.2) {$\\cdots$};")
    out.append("\\draw[->,thick,blue!70] (-2.15,-0.2)--(-1.15,-0.2) node[midway,below] {$t_{m+1}$};")
    out.append("\\end{tikzpicture}\n")
    figure("fig_decay.tex", "\n".join(out),
           "The decay estimate \\eqref{eq:decay}. Conditioning on $Y$, which acts outside $\\Lambda_n$, changes "
           "the sector probabilities of $\\Lambda_n$. The difference passes through the $n-m-1$ matrices "
           "$t_{n-1},\\dots,t_{m+1}$ before it reaches $X$ in $\\Lambda_m$, and each of them multiplies its "
           "norm by at most $1-\\delta$.", "fig:decay")


def s3():
    # sectors of the Drinfeld double of S_3: (class size) x (dimension of a representation of the centraliser)
    sectors = [("$e,1$", 1), ("$e,\\mathrm{sgn}$", 1), ("$e,2$", 2), ("$(12),+$", 3), ("$(12),-$", 3),
               ("$(123),1$", 2), ("$(123),\\omega$", 2), ("$(123),\\bar\\omega$", 2)]
    assert sum(d * d for _, d in sectors) == 36
    coords = " ".join("(%d,%.6f)" % (i + 1, d * d / 36.0) for i, (_, d) in enumerate(sectors))
    ticks = ",".join("{" + n + "}" for n, _ in sectors)
    body = ("\\begin{tikzpicture}\n\\begin{axis}[width=0.8\\textwidth,height=0.42\\textwidth,ybar,bar width=14pt,"
            "ymin=0,ymax=0.29,xmin=0.4,xmax=8.6,xtick={1,...,8},xticklabels={" + ticks + "},"
            "x tick label style={font=\\footnotesize},ylabel={$d_s^2/36$},xlabel={sector $s$}]\n"
            "\\addplot[fill=blue!45,draw=blue!70!black] coordinates {" + coords + "};\n"
            "\\end{axis}\n\\end{tikzpicture}\n")
    figure("fig_s3.tex", body,
           "The quantum double of $S_3$: the average $d_s^2/|G|^2$ of $z_{\\Lambda,s}$ over two edges for the "
           "eight sectors, labelled by a conjugacy class, given by one of its elements ($e$, $(12)$ or $(123)$), "
           "and a representation of the centraliser of that element \\cite{QD}. The values add up to one and none is smaller "
           "than $1/36$, whatever the size of the region.", "fig:s3")


def sectors():
    lines = []
    styles = ["blue,thick", "red!80!black,thick,densely dashed", "green!50!black,thick,dash dot"]
    for k, style in zip((1, 2, 3), styles):
        pts = []
        for i in range(0, 121):
            beta = 3.0 * i / 120
            t = math.tanh(beta)
            a = t ** ((2 * k - 1) ** 2)
            c = t ** (4 * k * k)
            pts.append("(%.3f,%.5f)" % (beta, (1 + a) * (1 + c) / 4))
        lines.append("\\addplot[%s,no marks] coordinates {%s};\n\\addlegendentry{$k=%d$}" % (style, "".join(pts), k))
    body = ("\\begin{tikzpicture}\n\\begin{axis}[width=0.78\\textwidth,height=0.44\\textwidth,xlabel={$\\beta$},"
            "ylabel={probability of the sector $(+,+)$},xmin=0,xmax=3,ymin=0.2,ymax=1,"
            "legend style={at={(0.04,0.96)},anchor=north west},legend cell align=left]\n"
            + "\n".join(lines) + "\n\\end{axis}\n\\end{tikzpicture}\n")
    figure("fig_sectors.tex", body,
           "Toric code with $N=2$ and all couplings equal to one. The probability of the sector $(+,+)$ of the "
           "square $[-k,k]^2$ in the equilibrium state is $(1+a)(1+c)/4$, where $a=(\\tanh\\beta)^{(2k-1)^2}$ "
           "and $c=(\\tanh\\beta)^{4k^2}$ come from the vertex and the plaquette terms inside the square. For "
           "every $\\beta$ it tends to $1/4$ as $k$ grows: the four sectors become equally likely.", "fig:sectors")


def flip():
    out = ["\\begin{tikzpicture}[scale=0.85]"]
    out.append("\\fill[blue!10] (-1,-0.7) rectangle (1,0.7);")
    out.append("\\draw[blue!70,thick] (-1,-0.7) rectangle (1,0.7);")
    out.append("\\draw[thick,dashed] (-3,-2) rectangle (3,2);")
    for p in [(-0.5, 0.2), (0.1, -0.3), (0.55, 0.25)]:
        out.append("\\fill[blue!70] (%.2f,%.2f) circle (2.6pt);" % p)
    for x, y in [(-4.3, 1.5), (-3.9, -1.9), (1.6, 2.7), (4.2, 0.6), (3.7, -2.4)]:
        out.append("\\draw[red!80!black,line width=1.3pt] (%.2f,%.2f)--(%.2f,%.2f) (%.2f,%.2f)--(%.2f,%.2f);"
                   % (x - 0.13, y - 0.13, x + 0.13, y + 0.13, x - 0.13, y + 0.13, x + 0.13, y - 0.13))
    out.append("\\node[below] at (0,-0.75) {$B$, exponents $a$};")
    out.append("\\node[above] at (-2.45,1.95) {$B_n$};")
    out.append("\\node at (0,1.35) {exponents $0$};")
    out.append("\\node[right,red!80!black] at (4.4,0.6) {$g_n$};")
    out.append("\\end{tikzpicture}\n")
    figure("fig_flip.tex", "\n".join(out),
           "The Weyl operator $F$ in the proof of Theorem~\\ref{thm:free}. Its exponents are $a$ on $B$, vanish "
           "on the rest of $B_n$, and are nonzero at no more than $l=k|B|$ points outside $B_n$ (crosses). As "
           "$B_n$ grows these points move away and decouple from $u$, while $|\\Delta_{g_n}|\\le Jl$.",
           "fig:flip")


def frob():
    a = [(0, 0), (1, 0), (1, 1)]
    shift = 8
    out = ["\\begin{tikzpicture}[scale=0.42]"]
    out.append("\\draw[gray!30] (-2,-2) grid (12,12);")
    out.append("\\draw[thick,dashed] (-1.5,-1.5) rectangle (3.5,3.5);")
    for x, y in a:
        out.append("\\fill[blue!70] (%d,%d) circle (6pt);" % (x, y))
    for x, y in a:
        for dx, dy in ((shift, 0), (0, shift)):
            out.append("\\fill[red!80!black] (%d,%d) circle (6pt);" % (x + dx, y + dy))
    out.append("\\node[above,fill=white,inner sep=1pt] at (-0.5,3.6) {$B$};")
    out.append("\\node[right,fill=white,inner sep=1pt] at (1.5,0.5) {$a$};")
    out.append("\\node[above,fill=white,inner sep=1pt] at (8.5,1.3) {$t_1^{8}a$};")
    out.append("\\node[right,fill=white,inner sep=1pt] at (1.5,8.5) {$t_2^{8}a$};")
    out.append("\\end{tikzpicture}\n")
    figure("fig_frob.tex", "\n".join(out),
           "The last step of the proof of Lemma~\\ref{lem:away}, shown for $p=2$ and "
           "$h=1+t_1+t_2$: $h^{8}=1+t_1^{8}+t_2^{8}$, so $h^{8}a$ is $a$ together with two translates of $a$ "
           "at distance $8$, which do not meet $B$.", "fig:frob")


def hull(points):
    pts = sorted(set(points))

    def half(seq):
        out = []
        for p in seq:
            while len(out) >= 2 and ((out[-1][0] - out[-2][0]) * (p[1] - out[-2][1])
                                     - (out[-1][1] - out[-2][1]) * (p[0] - out[-2][0])) <= 0:
                out.pop()
            out.append(p)
        return out[:-1]

    return half(pts) + half(pts[::-1])


def newton():
    theta = [(0, 0), (1, 0), (0, 1)]
    n = [(0, 0), (2, 0), (3, 2), (1, 3)]
    total = hull([(a[0] + b[0], a[1] + b[1]) for a in theta for b in n])
    z = (1, 0)

    def poly(pts, dx, opts):
        return "\\draw[%s] %s--cycle;" % (opts, "--".join("(%d,%d)" % (x + dx, y) for x, y in pts))

    out = ["\\begin{tikzpicture}[scale=0.7]"]
    out.append("\\draw[gray!30] (-1,-1) grid (13,5);")
    out.append(poly(theta, 0, "thick,fill=green!20"))
    out.append(poly(n, 3, "thick,fill=blue!15"))
    out.append(poly(total, 8, "thick"))
    out.append(poly([(x + z[0], y + z[1]) for x, y in n], 8, "blue!70,thick,fill=blue!15"))
    out.append("\\draw[thick,dashed] (7.6,-0.4) rectangle (12.4,4.4);")
    out.append("\\fill (%d,%d) circle (3pt);" % z)
    out.append("\\node[above right] at (1.05,0.05) {$z$};")
    out.append("\\node[below] at (0.5,-1.05) {$\\mathrm{Newt}(\\vartheta)$};")
    out.append("\\node[below] at (4.5,-1.05) {$\\mathrm{Newt}(n_j)$};")
    out.append("\\node[below] at (10,-1.05) {$\\mathrm{Newt}(\\vartheta n_j)$};")
    out.append("\\end{tikzpicture}\n")
    figure("fig_newton.tex", "\n".join(out),
           "The proof of Lemma~\\ref{lem:local}. The polytope of a product is the sum of the polytopes, so for a "
           "point $z$ of $\\mathrm{Newt}(\\vartheta)$ the translate $z+\\mathrm{Newt}(n_j)$ (shaded on the "
           "right) lies in $\\mathrm{Newt}(\\vartheta n_j)$, and that one lies in a fixed neighbourhood of $Q$ "
           "(dashed).", "fig:newton")


def proj(x, y, z, dx):
    return (x + 0.45 * y + dx, z + 0.35 * y)


def seg(p, q, opts):
    return "\\draw[%s] (%.3f,%.3f)--(%.3f,%.3f);" % (opts, p[0], p[1], q[0], q[1])


def xcube():
    out = ["\\begin{tikzpicture}[scale=1.05]"]
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for mu in range(3):
        dx = 3.0 * mu
        c = proj(0, 0, 0, dx)
        for nu in range(3):
            for sign in (1, -1):
                e = axes[nu]
                end = proj(sign * 0.95 * e[0], sign * 0.95 * e[1], sign * 0.95 * e[2], dx)
                out.append(seg(c, end, "gray!60" if nu == mu else "red!80!black,line width=1.6pt"))
        out.append("\\fill (%.3f,%.3f) circle (2pt);" % c)
        out.append("\\node at (%.3f,-1.6) {$A^%d_v$};" % (dx, mu + 1))
    dx = 8.6
    corners = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
    for p in corners:
        for nu in range(3):
            if p[nu] == 0:
                q = tuple(p[m] + (1 if m == nu else 0) for m in range(3))
                out.append(seg(proj(1.4 * p[0], 1.4 * p[1], 1.4 * p[2] - 0.8, dx),
                               proj(1.4 * q[0], 1.4 * q[1], 1.4 * q[2] - 0.8, dx), "blue!70,line width=1.6pt"))
    out.append("\\node at (%.3f,-1.6) {$B_v$};" % (dx + 0.9))
    out.append("\\end{tikzpicture}\n")
    figure("fig_xcube.tex", "\n".join(out),
           "The terms of the X-cube model. $A^\\mu_v$ is the product of $Z$ over the four edges at $v$ "
           "perpendicular to the direction $\\mu$ (thick), here $\\mu=1,2,3$; every edge at $v$ occurs in two of "
           "the three, so $A^1_vA^2_vA^3_v=1$. $B_v$ is the product of $X$ over the twelve edges of a cube.",
           "fig:xcube")


def haah():
    one = {(0, 0, 0)}
    single = {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
    double = {(1, 1, 0), (0, 1, 1), (1, 0, 1)}
    f, g = one | single, one | double

    out = ["\\begin{tikzpicture}[scale=1.0]"]
    for dx, letter, first, second, mirror, name in (
            (0.0, "X", f, g, False, "$X$ type, vector $(f,g)$"),
            (5.6, "Z", g, f, True, "$Z$ type, vector $(\\bar g,\\bar f)$")):
        corners = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
        where = {p: proj(2.2 * p[0], 2.2 * p[1], 2.2 * p[2], dx) for p in corners}
        for p in corners:
            for nu in range(3):
                if p[nu] == 0:
                    q = tuple(p[m] + (1 if m == nu else 0) for m in range(3))
                    out.append(seg(where[p], where[q], "gray!70"))
        for p in corners:
            y = tuple(1 - c for c in p) if mirror else p
            text = (letter if y in first else "I") + (letter if y in second else "I")
            out.append("\\node[fill=white,inner sep=1.5pt] at (%.3f,%.3f) {$\\mathrm{%s}$};"
                       % (where[p][0], where[p][1], text))
        out.append("\\node at (%.3f,-0.75) {%s};" % (dx + 1.6, name))
    out.append("\\end{tikzpicture}\n")
    figure("fig_haah.tex", "\n".join(out),
           "The two generators of Haah's cubic code on a cube of the lattice, two qubits at each corner, with "
           "$f=1+t_1+t_2+t_3$ and $g=1+t_1t_2+t_2t_3+t_3t_1$. The $X$ type generator is on the cube $[0,1]^3$ "
           "and the $Z$ type one on $[-1,0]^3$. A pair of letters gives the operators on the two qubits of a "
           "corner, $\\mathrm{I}$ being the identity.", "fig:haah")


if __name__ == "__main__":
    split()
    decay()
    s3()
    sectors()
    flip()
    frob()
    newton()
    xcube()
    haah()
    print("9 figures written")
