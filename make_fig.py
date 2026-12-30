"""Draw fig.tex: the two sites used to reset the sectors, for the toric code and for the colour code."""
from itertools import product

K = 3
H = 3 ** 0.5 / 2


def inside(a, b):
    return max(abs(a), abs(b), abs(a + b)) <= K


def xy(a, b):
    return "(%.3f,%.3f)" % (a + b / 2, b * H)


def hexagon():
    out = []
    for a, b in product(range(-K - 1, K + 1), repeat=2):
        for t in (((a, b), (a + 1, b), (a, b + 1)), ((a + 1, b), (a, b + 1), (a + 1, b + 1))):
            if all(inside(*v) for v in t):
                out.append(t)
    return out


def main():
    v0, v1, v2 = (K, -K), (K, -K + 1), (K, -K + 2)
    marked = [t for t in hexagon() for u, w in ((v0, v1), (v1, v2)) if u in t and w in t]
    assert len(marked) == 2
    lines = [r"\begin{figure}[tbp]", r"\centering", r"\begin{tikzpicture}[scale=0.82]",
             r"\draw[gray!70] (0,0) grid (4,4);", r"\draw[thick] (0,0) rectangle (4,4);",
             r"\draw[red,line width=2.2pt] (1,0)--(2,0);", r"\draw[red,line width=2.2pt] (1,0)--(1,1);",
             r"\node[below] at (1.5,0) {$e'$};", r"\node[left] at (1,0.5) {$e''$};",
             r"\node[below left] at (1,0) {$v$};", r"\fill (1,0) circle (2pt);",
             r"\node at (2,-1.05) {(a)};", r"\end{tikzpicture}\qquad\qquad", r"\begin{tikzpicture}[scale=0.82]"]
    for t in marked:
        lines.append(r"\fill[red!45] %s--%s--%s--cycle;" % tuple(xy(*v) for v in t))
    for t in hexagon():
        lines.append(r"\draw[gray!70] %s--%s--%s--cycle;" % tuple(xy(*v) for v in t))
    corners = [(K, -K), (K, 0), (0, K), (-K, K), (-K, 0), (0, -K)]
    lines.append(r"\draw[thick] " + "--".join(xy(*v) for v in corners) + "--cycle;")
    for v in corners:
        lines.append(r"\fill %s circle (2.4pt);" % xy(*v))
    for name, v, pos in (("v_0", v0, "below right"), ("v_1", v1, "right"), ("v_2", v2, "right")):
        lines.append(r"\node[%s] at %s {$%s$};" % (pos, xy(*v), name))
    lines += [r"\node at (0,-3.75) {(b)};", r"\end{tikzpicture}",
              r"\caption{The sites which reset the sectors. (a) The toric code on a square: the edge $e'$ on the bottom side and the edge $e''$ which leads into the square from an end point $v$ of $e'$ (Proposition~\ref{prop:toric}). (b) The colour code on the hexagon of side $3$, with one qubit on every triangle. The dots mark the six corners, where $d_i=0$ in \eqref{eq:rec}; the two shaded qubits at the boundary edges $v_0v_1$ and $v_1v_2$ form the set $R$ of Proposition~\ref{prop:colour}.}",
              r"\label{fig:reset}", r"\end{figure}", ""]
    with open("fig.tex", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines))
    print("fig.tex written, %d triangles, marked %s" % (len(hexagon()), marked))


if __name__ == "__main__":
    main()
