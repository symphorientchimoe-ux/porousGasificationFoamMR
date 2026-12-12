#!/usr/bin/env python3
"""Cas A, B, C de l'article ECM (modeles a l'echelle de la particule, §5.4) sur la maille convergee.

A lancer avec les sources v1.3 (entree ref = v1.3 du workflow), qui contiennent le melange de pore
et les modeles de l'article 2, tous coupes par defaut (= v1.1).

  L25_149nr  L25_149 sans changement, arret a 61 s : test de non-regression v1.3 / campagne-v4
  L25_149pA  retrecissement de la particule a nombre constant : shrinkingSphereCONV/ST (h constants),
             diametre d'Ergun local (ergunLocalDp)
  L25_149pB  A + coefficients de Wakao locaux (Wakao-Kaguei pour h, Wakao-Funazkri pour h_m)
  L25_149pC  A + correction de Biot h_eff = h/(1 + Bi/5), kParticle 0,17 W/m/K

Reglages repris de campagne_v2/D_R1_UaSmall01 et de campagne_maillage/V13_149 (memes commentaires).
Le cas D (A + B + C) et le cas E (deux temperatures, code perdu) ne sont pas refaits.

Usage : python3 creer_cas_particule_L25.py   (depuis campagne_maillage/)
"""
import re
import shutil
from pathlib import Path


def remplace(path, motif, repl, n_attendu=1):
    txt = path.read_text()
    txt2, n = re.subn(motif, repl, txt, flags=re.M)
    assert n == n_attendu, f"{path}: {n} remplacement(s) pour {motif!r}"
    path.write_text(txt2)


def copie(nom):
    dst = Path(nom)
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree("L25_149", dst)
    return dst


def lisezmoi(cas, texte):
    (cas / "LISEZMOI.txt").write_text(
        f"{cas.name} (12/12/2026, reecriture ECM sur maille convergee, §5.4) : copie de L25_149 "
        f"(maille 2,5 mm, poreScale, 149 kg/m2h, couvercle, etat a 60 s, arret T1 + 420 s).\n"
        f"A LANCER AVEC LES SOURCES v1.3 (ref v1.3).\n"
        f"Changement : {texte}\n"
        f"Genere par campagne_maillage/creer_cas_particule_L25.py.\n")


def retrecissement(cas):
    cf = cas / "constant" / "fluidZone"
    h = cf / "heatTransferProperties"
    remplace(h, r"^heatTransferModel constCONV;", "heatTransferModel shrinkingSphereCONV;")
    remplace(h, r"^(\s*)SAV\s+545\.5;.*$",
             r"\g<1>d0   0.00682;   // article 2 : diametre initial (d_sv Kim 2016) ; SAV = 6(1-0,38)/d0 = 545,5 au depart")
    s = cf / "specieTransferProperties"
    remplace(s, r"^specieTransferModel constST;", "specieTransferModel shrinkingSphereST;")
    remplace(s, r"^(\s*)SAV\s+545\.5;.*$", r"\g<1>d0   0.00682;   // article 2")
    remplace(cas / "system" / "controlDict", r"^(ergunDp\s+0\.00682;.*\n)",
             r"\g<1>ergunLocalDp    yes;   // v1.3 : diametre d'Ergun local (article 2, cas A)\n")


def wakao(cas):
    cf = cas / "constant" / "fluidZone"
    remplace(cf / "heatTransferProperties", r"^(\s*)h\s+44\.7;.*$",
             r"\g<1>hModel  WakaoKaguei;   // article 2 : Nu = 2 + 1,1 Re^0,6 Pr^(1/3) local (h constant 44,7 en v1.1)")
    remplace(cf / "specieTransferProperties", r"^(\s*)h\s+0\.0748;.*$",
             r"\g<1>hModel  WakaoFunazkri;   // article 2 : Sh = 2 + 1,1 Re^0,6 Sc^(1/3) local (h_m constant 0,0748 en v1.1)\n"
             r"\g<1>Dref    1.8e-5;          // O2-N2 a 273 K (Incropera Table A.8, comme le h_m de la v1.1) ; D varie en T^1,75 dans le modele\n"
             r"\g<1>Tref    273;")


def biot(cas):
    remplace(cas / "constant" / "fluidZone" / "heatTransferProperties", r"^(\s*d0\s+0\.00682;.*\n)",
             "    biotCorrection yes;   // article 2, chantier 2 (02/11) : h_eff = h/(1+Bi/5), Bi = h(d/2)/kParticle\n"
             "    kParticle 0.17;       // [W/m/K] bois (note article2_02 : Bi = 44,7 x 0,00341/0,17 = 0,9)\n"
             r"\g<1>")


if __name__ == "__main__":
    nr = copie("L25_149nr")
    remplace(nr / "system" / "controlDict", r"^(endTime\s+)9000;", r"\g<1>61;")
    lisezmoi(nr, "aucun ; endTime 61 (1 s simulee). A lancer deux fois, avec ref v1.3 et avec les sources "
             "de campagne-v4 : les champs a 61 s doivent etre identiques.")

    a = copie("L25_149pA")
    retrecissement(a)
    lisezmoi(a, "cas A : retrecissement a nombre constant (shrinkingSphereCONV/ST, h constants), ergunLocalDp yes.")

    b = copie("L25_149pB")
    retrecissement(b)
    wakao(b)
    lisezmoi(b, "cas B : A + h et h_m locaux de Wakao (WakaoKaguei, WakaoFunazkri, Dref 1,8e-5 a 273 K).")

    c = copie("L25_149pC")
    retrecissement(c)
    biot(c)
    lisezmoi(c, "cas C : A + correction de Biot (biotCorrection yes, kParticle 0,17).")
    print("4 cas crees.")
