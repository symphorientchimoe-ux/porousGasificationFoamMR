#!/usr/bin/env python3
"""Cree L25_596i2 (allumeur 20 mm), L25_596i3 (allumeur 30 mm) et L25_596i1 (allumeur 10 mm) a partir de L25_596 (allumeur 40 mm).

But (revision ECM, 10/12/2026) : verifier sur la maille de 2,5 mm avec poreScale si un allumeur de 20 ou 30 mm
allume le lit a 596 kg/m2h. F596_ign2r_M25 (2,5 mm, sources 1.0, ancien melange) allume avec 20 mm, alors que les
calculs de 5 mm (O596_ign2r) ne s'allument pas.

Etat de depart : celui de L25_596 a 65 s (allumeur z 0,360-0,400 tenu a 800 K jusqu'a 60 s, puis 1000 K).
L'allumeur garde son sommet (0,400) ; son bas remonte a zb = 0,380 (20 mm) ou 0,370 (30 mm). Sous zb, l'etat est
TRANSLATE vers le haut de d = zb - 0,360 : la cellule (x, z) recoit les valeurs internes de la cellule (x, z - d),
pour tous les champs de 65/fluidZone. La zone prechauffee sous l'allumeur (10 mm, 320-456 K) se retrouve donc sous
le nouvel allumeur, et les cellules de l'ancien allumeur sous zb redeviennent du lit frais. Les cellules de l'allumeur
au-dessus de zb gardent leur etat. Approximations : le refractaire (solidZone) et les valeurs de paroi ne sont pas
translates ; les 65 premieres secondes ont chauffe 40 mm au lieu de 20/30 mm (cellules au-dessus de zb inchangees).
Arret : 60 s apres T4 (ARRET "6 60") ou a 1500 s sans allumage, comme O596_ign2r et F596_ign2r_M25.

Usage : python3 creer_allumeur_L25_596.py   (depuis campagne_maillage/)
"""
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import foam_ascii as fa  # noqa: E402

BASE = Path("L25_596")
T0 = "65"
ZB40 = 0.360
ZTOP = 0.400
ZMIN = 0.300   # en dessous, tout est du lit frais identique : rien a translater


def ecrire_set(path, cellules):
    txt = path.read_text()
    tete = txt[:txt.index("}") + 1]
    corps = "\n\n" + f"{len(cellules)}\n(\n" + "".join(f"{c}\n" for c in cellules) + ")\n"
    path.write_text(tete + corps)


def translater_champ(path, carte):
    """carte : {cellule cible: cellule source}. Remplace les lignes de la liste interne (scalaires ou vecteurs)."""
    lignes = path.read_text().splitlines(keepends=True)
    i = next((k for k, l in enumerate(lignes) if l.startswith("internalField")), None)
    if i is None or "nonuniform" not in lignes[i]:
        return False
    n = int(lignes[i + 1].strip())
    assert lignes[i + 2].strip() == "(", path
    debut = i + 3
    vals = lignes[debut:debut + n]
    nouv = list(vals)
    for cible, source in carte.items():
        nouv[cible] = vals[source]
    lignes[debut:debut + n] = nouv
    path.write_text("".join(lignes))
    return True


def creer(nom, zb):
    d = zb - ZB40
    dst = Path(nom)
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(BASE, dst)
    total = 0
    for proc in sorted(dst.glob("processor*")):
        mesh = proc / "constant" / "fluidZone" / "polyMesh"
        C = fa.centres(mesh)
        index = {(round(c[0], 5), round(c[2], 5)): i for i, c in enumerate(C)}
        carte = {}
        for i, c in enumerate(C):
            if ZMIN < c[2] < zb and c[2] < ZTOP:
                j = index.get((round(c[0], 5), round(c[2] - d, 5)))
                if j is None:   # cellule source sur l'autre processeur ou hors maille : lit frais si assez bas
                    assert c[2] - d < 0.30, (proc, c)
                    continue
                carte[i] = j
        n = sum(translater_champ(f, carte) for f in sorted((proc / T0 / "fluidZone").iterdir()) if f.is_file())
        setf = mesh / "sets" / "igniterZone"
        anciens = fa.labels(setf)
        nouveaux = sorted(c for c in anciens if C[c][2] > zb)
        ecrire_set(setf, nouveaux)
        total += len(nouveaux)
        print(f"{nom} {proc.name}: {len(carte)} cellules translatees ({n} champs), allumeur {len(anciens)} -> {len(nouveaux)}")
    # le set global (non decompose) de L25_596 est un reste de 60 mailles, non lu en parallele : laisse tel quel
    # topoSetDict de reference
    ts = dst / "system" / "fluidZone"
    t = (ts / "topoSetDict.ign4r").read_text().replace("0.360)", f"{zb:.3f})")
    (ts / f"topoSetDict.ign{round((ZTOP - zb) * 100)}r").write_text(t)
    (dst / "ARRET").write_text("6 60\n")
    cd = dst / "system" / "controlDict"
    c = cd.read_text()
    c, k = re.subn(r"^endTime\s+9000;.*$", "endTime         1500;   // arret par ARRET (T4 + 60 s) ou a 1500 s sans "
                   "allumage, comme O596_ign2r et F596_ign2r_M25", c, flags=re.M)
    assert k == 1
    cd.write_text(c)
    mm = round((ZTOP - zb) * 1000)
    (dst / "LISEZMOI.txt").write_text(
        f"{nom} (10/12/2026, revision ECM) : L25_596 (2,5 mm, poreScale, 596 kg/m2h, couvercle) avec un allumeur de "
        f"{mm} mm (z {zb:.3f}-0,400, {total} mailles) au lieu de 40 mm.\n"
        f"Etat a 65 s de L25_596, zone sous l'allumeur translatee de +{d * 1000:.0f} mm (voir creer_allumeur_L25_596.py).\n"
        f"Arret 60 s apres T4 (ARRET 6 60) ou a 1500 s sans allumage. Question : le lit s'allume-t-il ? "
        f"(F596_ign2r_M25, 2,5 mm sources 1.0 : T5 442,1 s, T4 880,6 s avec 20 mm ; L25_596 40 mm : reference)\n")


CAS = {"L25_596i2": 0.380, "L25_596i3": 0.370,
       "L25_596i1": 0.390}   # 12/12/2026 : allumeur de 10 mm, lance apres l'allumage de L25_596i2 (T5 416,3 s)

if __name__ == "__main__":
    # sans argument : i2 et i3 (comme le 10/12) ; sinon les cas nommes, ex. python3 creer_allumeur_L25_596.py L25_596i1
    for nom in (sys.argv[1:] or ["L25_596i2", "L25_596i3"]):
        creer(nom, CAS[nom])
