"""Lecture minimale des fichiers OpenFOAM ASCII (polyMesh, champs scalaires) sans OpenFOAM."""
import re
from pathlib import Path

NUM = r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?"


def _corps_liste(txt, debut=0):
    """Renvoie (n, contenu entre parentheses) de la premiere liste 'n ( ... )' apres debut."""
    m = re.compile(r"^(\d+)\s*\n\(", re.M).search(txt, debut)
    n = int(m.group(1))
    i = m.end()
    prof, j = 1, i
    while prof:
        c = txt[j]
        if c == "(":
            prof += 1
        elif c == ")":
            prof -= 1
        j += 1
    return n, txt[i:j - 1]


def points(d):
    _, c = _corps_liste(Path(d, "points").read_text())
    return [tuple(map(float, t.split())) for t in re.findall(r"\(([^()]*)\)", c)]


def faces(d):
    _, c = _corps_liste(Path(d, "faces").read_text())
    return [list(map(int, t.split())) for t in re.findall(r"\d+\(([^()]*)\)", c)]


def labels(path):
    _, c = _corps_liste(Path(path).read_text())
    return list(map(int, c.split()))


def centres(d):
    """Centres approches des cellules : moyenne des centres de leurs faces (suffisant pour des hexaedres/prismes)."""
    P, F = points(d), faces(d)
    own, nei = labels(Path(d, "owner")), labels(Path(d, "neighbour"))
    nc = max(own) + 1
    s = [[0.0, 0.0, 0.0] for _ in range(nc)]
    k = [0] * nc
    for fi, f in enumerate(F):
        cf = [sum(P[p][a] for p in f) / len(f) for a in range(3)]
        for c in ([own[fi]] + ([nei[fi]] if fi < len(nei) else [])):
            for a in range(3):
                s[c][a] += cf[a]
            k[c] += 1
    return [tuple(v / k[c] for v in s[c]) for c in range(nc)]


def champ_interne(path):
    """Valeurs internes d'un champ scalaire (liste ou uniform), plus le nombre de cellules si uniform."""
    txt = Path(path).read_text()
    m = re.search(r"^internalField\s+uniform\s+(" + NUM + r")\s*;", txt, re.M)
    if m:
        return float(m.group(1))
    i = txt.index("internalField")
    _, c = _corps_liste(txt, i)
    return list(map(float, c.split()))


def volumes(d):
    """Volumes des cellules par le theoreme de la divergence (faces decoupees en triangles autour de leur centre)."""
    P, F = points(d), faces(d)
    own, nei = labels(Path(d, "owner")), labels(Path(d, "neighbour"))
    nc = max(own) + 1
    v = [0.0] * nc
    for fi, f in enumerate(F):
        c = [sum(P[p][a] for p in f) / len(f) for a in range(3)]
        s = 0.0
        for k in range(len(f)):
            a, b = P[f[k]], P[f[(k + 1) % len(f)]]
            # (1/6) * c . ((a-c) x (b-c)) somme sur les triangles = (1/3) * flux de x
            ax, ay, az = a[0] - c[0], a[1] - c[1], a[2] - c[2]
            bx, by, bz = b[0] - c[0], b[1] - c[1], b[2] - c[2]
            nx, ny, nz = ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx
            s += (c[0] * nx + c[1] * ny + c[2] * nz) / 6.0
        v[own[fi]] += s
        if fi < len(nei):
            v[nei[fi]] -= s
    return v
