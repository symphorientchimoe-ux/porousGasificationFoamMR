#!/usr/bin/env python3
"""Cree les 6 cas de sensibilite de la revision ECM (commentaire majeur 5) a partir de L25_149.

Base : L25_149 (maille 2,5 mm, poreScale, 149 kg/m2h, etat a 60 s). Un seul parametre change par cas.

  L25_149s_ep   porosite initiale du lit +10 % (0,38 -> 0,418)
  L25_149s_em   porosite initiale du lit -10 % (0,38 -> 0,342)
  L25_149s_c05  oxydation du char x0,5 (A de C+O2->CO2 et C+0,5O2->CO)
  L25_149s_c3   oxydation du char x3
  L25_149s_t05  transferts gaz-solide x0,5 (h chaleur et h matiere)
  L25_149s_t2   transferts gaz-solide x2

Porosite : granule inchange (rho 1200), donc masse chargee x(1-eps')/0,62 (-6,1 % / +6,1 %).
Toutes les grandeurs en (1-eps) suivent le meme facteur f = (1-eps')/(1-0,38) :
  - champs de l'etat a 60 s : porosityF, porosityF0 (x -> 1-(1-x) f), phiS0 (x f) ;
  - SAV = 6(1-eps)/d_sv des deux transferts, as = (1-eps)/d_sv du rayonnement, champs CONVvol et as.
porosityMax est recalcule par le solveur (NO_READ). La chimie deja amorcee a 60 s pres de
l'allumeur garde sa fraction de solide consomme (transformation affine de porosityF).

Usage : python3 creer_sensibilite_L25.py   (depuis campagne_maillage/)
"""
import re
import shutil
from pathlib import Path

BASE = Path("L25_149")
EPS0 = 0.38
NUM = r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?"


def fmt(x):
    return repr(float(x))


def transforme_champ(path, fn):
    """Applique fn a toutes les valeurs scalaires des listes et des 'uniform' d'un champ ASCII."""
    lignes = path.read_text().splitlines(keepends=True)
    out, prof = [], 0
    for i, l in enumerate(lignes):
        s = l.strip()
        if s == "(":
            prof += 1
        elif s == ")" or s == ");":
            prof = max(prof - 1, 0)
        elif prof > 0 and re.fullmatch(NUM, s):
            l = l.replace(s, fmt(fn(float(s))))
        else:
            l = re.sub(r"(uniform\s+)(" + NUM + r")(\s*;)",
                       lambda m: m.group(1) + fmt(fn(float(m.group(2)))) + m.group(3), l)
        out.append(l)
    path.write_text("".join(out))


def remplace(path, motif, fn, n_attendu=1):
    txt = path.read_text()
    txt2, n = re.subn(motif, fn, txt, flags=re.M)
    assert n == n_attendu, f"{path}: {n} remplacement(s) pour {motif!r}"
    path.write_text(txt2)


def facteur_ligne(nom, f):
    """Multiplie la valeur de 'nom <valeur>;' en debut de ligne (dictionnaire OpenFOAM)."""
    return (rf"^(\s*{nom}\s+)({NUM})(\s*;)",
            lambda m: m.group(1) + f"{float(m.group(2)) * f:.6g}" + m.group(3))


def copie(nom):
    dst = Path(nom)
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(BASE, dst)
    return dst


def champs(cas):
    return [p / "60" / "fluidZone" for p in sorted(cas.glob("processor*"))]


def lisezmoi(cas, texte):
    (cas / "LISEZMOI.txt").write_text(
        f"{cas.name} (10/12/2026, revision ECM, commentaire majeur 5) : copie exacte de L25_149 "
        f"(maille 2,5 mm, poreScale, 149 kg/m2h, couvercle, etat a 60 s, arret T1+420 s),\n"
        f"UN SEUL changement : {texte}\n"
        f"Reference L25_149 : T5 a 795,2 s, T1 a 3978,3 s ; IFS 3,77 mm/min, BR 139,3 kg/m2h, BR/IR 0,854, ER 0,211.\n"
        f"Genere par campagne_maillage/creer_sensibilite_L25.py.\n")


def transferts(cas, f):
    cf = cas / "constant" / "fluidZone"
    remplace(cf / "heatTransferProperties", *facteur_ligne("h", f))
    remplace(cf / "specieTransferProperties", *facteur_ligne("h", f))
    for d in champs(cas):
        transforme_champ(d / "CONVvol", lambda x: x * f)


def porosite(cas, eps):
    f = (1 - eps) / (1 - EPS0)
    cf = cas / "constant" / "fluidZone"
    remplace(cf / "heatTransferProperties", *facteur_ligne("SAV", f))
    remplace(cf / "specieTransferProperties", *facteur_ligne("SAV", f))
    remplace(cf / "radiationProperties",
             rf"^(\s*as\s+as\s+\[[^\]]*\]\s+)({NUM})(\s*;)",
             lambda m: m.group(1) + f"{float(m.group(2)) * f:.6g}" + m.group(3))
    sfd = cas / "system" / "fluidZone" / "setFieldsDict"
    remplace(sfd, rf"^(\s*bedPorosity\s+)({NUM})(\s*;)", lambda m: m.group(1) + f"{eps:g}" + m.group(3))
    for d in champs(cas):
        for nom in ("porosityF", "porosityF0"):
            transforme_champ(d / nom, lambda x: 1 - (1 - x) * f)
        transforme_champ(d / "phiS0", lambda x: x * f)
        transforme_champ(d / "CONVvol", lambda x: x * f)
        transforme_champ(d / "as", lambda x: x * f)
    return f


def oxydation(cas, f):
    cp = cas / "constant" / "fluidZone" / "chemistryProperties"
    for reac in (r"12 char \+ 32 O2 = 44 CO2", r"12 char \+ 16 O2 = 28 CO"):
        remplace(cp, rf"({reac}\s*\n\s*\()({NUM})",
                 lambda m: m.group(1) + f"{float(m.group(2)) * f:.6g}")


def main():
    for nom, eps in (("L25_149s_ep", 0.418), ("L25_149s_em", 0.342)):
        cas = copie(nom)
        f = porosite(cas, eps)
        lisezmoi(cas, f"porosite initiale du lit {EPS0} -> {eps} ({'+' if eps > EPS0 else '-'}10 %), granule "
                      f"inchange, masse chargee x{f:.4f} ; SAV (2 transferts), as, champs porosityF/porosityF0/phiS0/"
                      f"CONVvol/as de l'etat a 60 s mis a l'echelle par f = (1-eps')/0,62 = {f:.4f}.")
    for nom, f in (("L25_149s_c05", 0.5), ("L25_149s_c3", 3.0)):
        cas = copie(nom)
        oxydation(cas, f)
        lisezmoi(cas, f"facteur pre-exponentiel des deux oxydations du char (C+O2->CO2, C+0,5O2->CO) x{f:g} "
                      f"(rapport CO/CO2 d'Arthur conserve) ; Boudouard et gaz a l'eau inchanges.")
    for nom, f in (("L25_149s_t05", 0.5), ("L25_149s_t2", 2.0)):
        cas = copie(nom)
        transferts(cas, f)
        lisezmoi(cas, f"coefficients de transfert gaz-solide x{f:g} : h chaleur (44,7 W/m2/K) et h matiere "
                      f"(0,0748 m/s), champ CONVvol de l'etat a 60 s idem.")
    print("6 cas crees")


if __name__ == "__main__":
    main()
