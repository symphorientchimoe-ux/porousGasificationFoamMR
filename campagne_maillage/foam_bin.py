"""Lecture minimale des fichiers OpenFOAM 8, ASCII ou binaires (labels 32 bits, scalaires 64 bits), sans OpenFOAM."""
import re
from pathlib import Path
import numpy as np

COMP = {"scalar": 1, "vector": 3, "tensor": 9}


def _liste(b, i, dtype, k=1):
    """Lit 'n (contenu)' a partir de i ; renvoie (tableau, position apres la parenthese)."""
    m = re.compile(rb"\s*(\d+)\s*\(").match(b, i)
    n, s = int(m[1]), m.end()
    a = np.frombuffer(b[s:s + n * k * np.dtype(dtype).itemsize], dtype)
    assert b[s + a.nbytes:s + a.nbytes + 1] == b")", "liste binaire mal lue"
    return (a.reshape(n, k) if k > 1 else a), s + a.nbytes + 1


def _debut(b):
    return re.compile(rb"\n\d+\s*\(").search(b, b.index(b"FoamFile")).start()


def binaire(b):
    return b"binary" in b[:b.index(b"}")]


def points(d):
    b = Path(d, "points").read_bytes()
    if binaire(b):
        return _liste(b, _debut(b), "<f8", 3)[0]
    import foam_ascii
    return np.array(foam_ascii.points(d))


def faces(d):
    b = Path(d, "faces").read_bytes()
    if binaire(b):
        off, i = _liste(b, _debut(b), "<i4")
        lab, _ = _liste(b, i, "<i4")
        return [lab[off[j]:off[j + 1]] for j in range(len(off) - 1)]
    import foam_ascii
    return [np.array(f) for f in foam_ascii.faces(d)]


def labels(p):
    b = Path(p).read_bytes()
    if binaire(b):
        return _liste(b, _debut(b), "<i4")[0]
    import foam_ascii
    return np.array(foam_ascii.labels(p))


def centres(d):
    P, F = points(d), faces(d)
    own, nei = labels(Path(d, "owner")), labels(Path(d, "neighbour"))
    n = own.max() + 1
    s, k = np.zeros((n, 3)), np.zeros(n)
    fc = np.array([P[f].mean(0) for f in F])
    np.add.at(s, own, fc); np.add.at(k, own, 1)
    np.add.at(s, nei, fc[:len(nei)]); np.add.at(k, nei, 1)
    return s / k[:, None]


def champ(p):
    """Champ interne : tableau (n,) ou (n, k), ou valeur uniforme."""
    b = Path(p).read_bytes()
    i = b.index(b"internalField")
    m = re.compile(rb"internalField\s+uniform\s+([^;]+);").match(b, i)
    if m:
        v = np.array(re.sub(rb"[()]", b" ", m[1]).split(), float)
        return v if len(v) > 1 else v[0]
    m = re.compile(rb"internalField\s+nonuniform\s+List<(\w+)>").match(b, i)
    k = COMP[m[1].decode()]
    if binaire(b):
        return _liste(b, m.end(), "<f8", k)[0]
    j = b.index(b"(", m.end())
    a = np.array(re.sub(rb"[()]", b" ", b[j:b.index(b"\n;", j)]).split(), float)
    return a.reshape(-1, k) if k > 1 else a
