#!/usr/bin/env python3
"""Cree L25_596z10 et L25_596z20 : allumeurs de 10 et 20 mm a 596 kg/m2h, 2,5 mm, poreScale, calcules DEPUIS t = 0
(evaluations ECM du 28/12/2026). L25_596i1/i2/i3 partaient de l'etat a 65 s du calcul de 40 mm : l'allumeur de 10 mm
y etait vide au depart.

Etape 1, 0-60 s : lit froid (300 K), allumeur a 800 K, reacteur OUVERT (un depart a froid avec couvercle s'arrete en
0,04 s, cf. tutorials/kimReactor149_lid/Allrun). Le maillage est celui de L25_596 ; son patch 'lid' porte pendant
cette etape les conditions de sortie, ce qui equivaut a un haut ouvert.
Etape 2, a partir de 60 s : ETAPE_SUIVANTE.py (appele par lancer_cas.sh) met les conditions de couvercle de L25_596
sur 'lid' et l'allumeur a 1000 K jusqu'a 300 s. Meme enchainement que les cas de reference.
Usage : python3 creer_allumeur_t0_L25.py   (depuis campagne_maillage/)"""
import re
import shutil
from pathlib import Path
import foam_ascii as fa

BASE, ORIG = Path("L25_596"), Path("../tutorials/kimReactor149/0.orig")
LIT = {"porosityF": 0.38, "porosityF0": 0.38, "Ymoisture": 0.0799, "Yfuel": 0.9184, "Yash": 0.0017}
DEBIT = "constant 0.00016253"          # inlet de L25_596


def ens(path, obj, cel):
    path.write_text('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class cellSet;\n'
                    f'    location "constant/fluidZone/polyMesh/sets";\n    object {obj};\n}}\n\n{len(cel)}\n(\n' + "\n".join(map(str, cel)) + "\n)\n")


def creer(nom, mm):
    d = Path(nom)
    assert not d.exists(), f"{nom} existe deja"
    shutil.copytree(BASE, d, ignore=shutil.ignore_patterns("processor*"))
    mesh = d / "constant/fluidZone/polyMesh"
    C = fa.centres(mesh)
    lit = {i for i, c in enumerate(C) if 0.1 < c[2] < 0.4 and c[0] < 0.15}
    ign = [i for i in sorted(lit) if C[i][2] > 0.4 - mm / 1000]
    assert len(lit) == 120 * 15 and len(ign) == 15 * round(mm / 2.5), (len(lit), len(ign))
    ens(mesh / "sets/igniterZone", "igniterZone", ign)
    shutil.copytree(ORIG, d / "0")
    for f in (d / "0/fluidZone").iterdir():
        s = f.read_text()
        if f.name == "U":
            s, n = re.subn(r"massFlowRate\s+[^;]+;", f"massFlowRate {DEBIT};", s); assert n == 1
        if f.name in LIT:
            v = "\n".join(repr(LIT[f.name] if i in lit else (1.0 if f.name.startswith("poro") else 0.0)) for i in range(len(C)))
            s, n = re.subn(r"internalField\s+uniform\s+[^;]+;", lambda m: f"internalField nonuniform List<scalar>\n{len(C)}\n(\n{v}\n)\n;", s); assert n == 1
        i = s.index("boundaryField")
        m = re.search(r"\n(\s*)outlet\s*(\{[^{}]*\})", s[i:])
        s = s[:i] + s[i:][:m.end()] + f"\n{m[1]}lid\n{m[1]}{m[2]}" + s[i:][m.end():]
        f.write_text(s)
    py = d / "constant/fluidZone/pyrolysisProperties"
    s = py.read_text()
    s, n = re.subn(r"(\n    igniterTemperature\s+)1000;", r"\g<1>800;", s); assert n == 1
    s, n = re.subn(r"(\n    ashDensity\s+2162;[^\n]*\n)", r"\g<1>    reactionBalance     on;\n    reactionBalanceInterval 1;\n", s); assert n == 1
    py.write_text(s)
    for f in ("coupes", "bilanPostes"):
        shutil.copy(Path("L25_149/system") / f, d / "system" / f)
    cd = d / "system/controlDict"
    s = cd.read_text()
    s, n = re.subn(r'(\n\s*#include "sondesAxe"[^\n]*\n)', r'\g<1>    #include "coupes"\n    #include "bilanPostes"\n', s); assert n == 1
    for cle, v in (("endTime", "60"), ("writeInterval", "10")):
        s, n = re.subn(rf"(?m)^({cle}\s+)[^;]+;", rf"\g<1>{v};", s, count=1); assert n == 1
    cd.write_text(s)
    (d / "ARRET").write_text("3 420\n")
    shutil.copy("etape_couvercle_1000K.py", d / "ETAPE_SUIVANTE.py")
    (d / "LISEZMOI.txt").write_text(f"{nom} (29/12/2026, evaluations ECM du 28/12) : 596 kg/m2h, 2,5 mm, poreScale, allumeur de {mm} mm calcule DEPUIS t = 0.\n"
        "0-60 s : allumeur 800 K, haut ouvert ; puis couvercle et 1000 K jusqu'a 300 s (ETAPE_SUIVANTE.py). Proprietes, maillage et debit de L25_596.\n"
        "Arret T1 + 420 s, ou 2400 s sans allumage. Genere par campagne_maillage/creer_allumeur_t0_L25.py.\n")
    print(nom, len(ign), "mailles d'allumeur")


if __name__ == "__main__":
    creer("L25_596z10", 10)
    creer("L25_596z20", 20)
