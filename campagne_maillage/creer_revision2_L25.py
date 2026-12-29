#!/usr/bin/env python3
"""Quatre calculs complementaires (evaluations ECM du 28/12/2026).

  L125_149rb    1,25 mm, couvercle, poreScale, bilans, 149 kg/m2h : convergence sur T5-T4 et T4-T3, BR, gaz, bilan.
                P125 (meme maillage, meme etat a 60 s, haut ouvert) avec le couvercle de L25_149rb. L'etat a 60 s de
                L25_149rb est identique a celui de P25 (haut ouvert) : le depart est donc le meme qu'a 2,5 mm.
                Arret 60 s apres T3 (fenetre T5-T3, celle de la comparaison 5 / 2,5 mm avec couvercle, section 5.2).
  L25_149k10    L25_149rb, intervalle de tassement 20 -> 10 s
  L25_149k40    L25_149rb, intervalle de tassement 20 -> 40 s
  L25_596z30    allumeur de 30 mm a 596 depuis t = 0 (creer_allumeur_t0_L25.py)
Usage : python3 creer_revision2_L25.py   (depuis campagne_maillage/)"""
import re
import shutil
from pathlib import Path
import numpy as np
import foam_bin as fb
from creer_allumeur_t0_L25 import creer

NS = 2                                   # faces de sortie gardees (r < 20 mm), comme L25


def couvercle_maillage(mesh):
    p = mesh / "boundary"
    s = p.read_text(encoding="latin1")
    m = re.search(r"\n    outlet\s*\n    \{.*?nFaces\s+(\d+);\s*startFace\s+(\d+);\s*\}", s, re.S)
    n, i0 = int(m[1]), int(m[2])
    assert n in (0, 15)
    if n:
        P, F = fb.points(mesh), fb.faces(mesh)
        r = [P[F[i]][:, 0].mean() for i in range(i0, i0 + n)]
        assert r == sorted(r) and r[NS - 1] < 0.02 < r[NS], r
    k = min(n, NS)
    bloc = (f"\n    outlet\n    {{\n        type            patch;\n        nFaces          {k};\n        startFace       {i0};\n    }}"
            f"\n    lid\n    {{\n        type            wall;\n        inGroups        List<word> 1(wall);\n        nFaces          {n - k};\n        startFace       {i0 + k};\n    }}")
    s = s[:m.start()] + bloc + s[m.end():]
    s, c = re.subn(r"\n(\d+)\s*\n\(", lambda q: f"\n{int(q[1]) + 1}\n(", s, count=1)
    assert c == 1
    p.write_text(s, encoding="latin1")


def couvercle_champ(p):
    """Ajoute le patch lid (conditions de L25_149rb) et reduit la sortie a ses NS premieres faces (binaire conserve)."""
    b = p.read_bytes()
    i = b.index(b"boundaryField")
    j = b.index(b"    outlet", i)
    m = re.compile(rb"nonuniform\s+List<(\w+)>\s*(\d+)\s*\(").search(b, j)
    fin = b.index(b"\n    }", j)
    if m and m.start() < b.index(b"\n    back", j) and int(m[2]) == 15:
        k = 8 * fb.COMP[m[1].decode()]
        a = m.end()
        assert b[a + 15 * k:a + 15 * k + 1] == b")"
        b = b[:m.start()] + b"nonuniform List<" + m[1] + b"> \n%d\n(" % NS + b[a:a + NS * k] + b[a + 15 * k:]
        fin = b.index(b"\n    }", m.start() + 30 + NS * k)
    fin += len(b"\n    }")
    ref = Path("L25_149rb/processor1/60/fluidZone", p.name).read_text()
    bc = re.search(r"\n    lid\s*\n    \{(.*?)\n    \}", ref, re.S)[1].strip().encode()   # entree lid de reference, telle quelle
    assert b"nonuniform" not in bc, p
    p.write_bytes(b[:fin] + b"\n    lid\n    {\n        " + bc + b"\n    }" + b[fin:])


def fin_maille():
    d = Path("L125_149rb")
    assert not d.exists()
    shutil.copytree("P125", d)
    couvercle_maillage(d / "constant/fluidZone/polyMesh")
    for q in sorted(d.glob("processor*")):
        mesh = q / "constant/fluidZone/polyMesh"
        couvercle_maillage(mesh)
        np_ = (mesh / "boundary").read_text(encoding="latin1").count("procBoundary")
        nb = len(re.findall(r"\n    (procBoundary\w+)\s*\n", (mesh / "boundary").read_text(encoding="latin1")))
        f = mesh / "boundaryProcAddressing"
        ent = f.read_bytes()
        ent = ent[:ent.index(b"// * * *")].replace(b"binary", b"ascii ").decode("latin1")
        f.write_text(ent + "// * * * //\n\n%d(%s)\n" % (6 + nb, " ".join(map(str, list(range(6)) + [-1] * nb))))
        for c in sorted((q / "60/fluidZone").iterdir()):
            if c.name in ("qr", "surfFrad"):      # absents de L25_149rb/60, recalcules au demarrage
                c.unlink()
            else:
                couvercle_champ(c)
    for f in ("coupes", "bilanPostes"):
        shutil.copy(f"L25_149rb/system/{f}", d / "system" / f)
    shutil.copy("L25_149rb/constant/fluidZone/pyrolysisProperties", d / "constant/fluidZone/pyrolysisProperties")
    cd = d / "system/controlDict"
    s = cd.read_text()
    s, n = re.subn(r'(\n\s*#include "sondesAxe"[^\n]*\n)', r'\g<1>    #include "coupes"\n    #include "bilanPostes"\n', s); assert n == 1
    s, n = re.subn(r"(?m)^(writeInterval\s+)60;", r"\g<1>15;", s, count=1); assert n == 1   # environ 17 s simulees par heure
    cd.write_text(s)
    (d / "ARRET").write_text("5 60\n")
    (d / "LISEZMOI.txt").write_text(
        "L125_149rb (29/12/2026, evaluations ECM du 28/12) : 149 kg/m2h, 1,25 mm (240 couches), couvercle, melange de pore, bilans\n"
        "(bilanPostes, reactionBalance, coupes). P125 avec le couvercle de L25_149rb ; etat a 60 s et proprietes identiques.\n"
        "Arret T3 + 60 s : comparer T5-T4, T4-T3, BR, gaz et bilans a L25_149rb sur la fenetre T5-T3.\n"
        "Genere par campagne_maillage/creer_revision2_L25.py.\n")


def tassement(nom, dt):
    d = Path(nom)
    assert not d.exists()
    shutil.copytree("L25_149rb", d)
    f = d / "constant/fluidZone/pyrolysisProperties"
    s, n = re.subn(r"(\n    collapseInterval )20;", rf"\g<1>{dt};", f.read_text()); assert n == 1
    f.write_text(s)
    (d / "LISEZMOI.txt").write_text(
        f"{nom} (29/12/2026, evaluations ECM du 28/12) : copie exacte de L25_149rb. UN SEUL changement : collapseInterval 20 -> {dt} s.\n"
        "Reference L25_149rb : T5 796,0 s ; T1 3978,5 s ; IFS 3,77 mm/min ; BR 139,4 kg/m2h.\nGenere par campagne_maillage/creer_revision2_L25.py.\n")


if __name__ == "__main__":
    fin_maille()
    tassement("L25_149k10", 10)
    tassement("L25_149k40", 40)
    creer("L25_596z30", 30)
