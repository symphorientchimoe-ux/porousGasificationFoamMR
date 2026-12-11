#!/usr/bin/env python3
"""Cree les cas de la reecriture ECM sur la maille convergee (2,5 mm, poreScale) qui remplacent
des calculs de 5 mm perdus (campagne_ecm, archives expirees, station du bureau perdue).

  L25_149g_wgs     L25_149 + gaz a l'eau scinde (WGSf Jones-Lindstedt, WGSr Wang)      <- G298wgsS (5 mm)
  L25_149g_wgstar  L25_149 + gaz a l'eau scinde + craquage du goudron (Boroson 1989)  <- G149wgstarS (5 mm)
  L25_149w_iso     L25_149 + refractaire isolant (k 0,15 ; rho 600 ; cp 1000)         <- W149iso (5 mm)
  L25_298w_iso     L25_298 + refractaire isolant                                     <- W298iso (5 mm)
  L25_149m05       L25_149 + frequence de melange du pore x0,5 (dp de laminarEDM x2)   <- P5_m05 (5 mm)
  L25_149m2        L25_149 + frequence de melange du pore x2 (dp de laminarEDM /2)    <- P5_m2 (5 mm)
  L25_298rb        L25_298 + reactionBalance on (bilan carbone par processus, comme L25_149rb)

Les cas tires de L25_298 recoivent aussi les sorties coupes et bilanPostes de L25_149 (sorties seulement,
le calcul est inchange) : L25_298 ne les avait pas.

Reactions et proprietes copiees mot pour mot des cas de campagne_ecm (memes commentaires).
Le reste est identique au cas de base : etat a 60 s, ARRET 3 420 (T1 + 420 s), sondes, coupes, bilanPostes.

Usage : python3 creer_cas_ecm_L25.py   (depuis campagne_maillage/)
"""
import re
import shutil
from pathlib import Path

ANCRE_CHIMIE = "// reformage a la vapeur (C6H6O + 5 H2O = 6 CO + 8 H2) dont la cinetique n'est pas sourcee.\n"

WGS = """    WGSf
    {
        // 11/11/2026 : WGS scinde en deux reactions irreversibles (comme Islas et al., arXiv 2207.13149, tab. 3).
        // La forme reversibleArrhenius s'emballait sous laminarEDM (branche inverse non bornee : Tg 3500 K des 60.13 s).
        type     irreversibleArrhenius;
        reaction "CO + H2O = CO2 + H2";
        A        2.75e9;     // Jones & Lindstedt 1988, kmol/m3/s (Islas et al. tab. 3)
        beta     0;
        Ta       10067;
    }
    WGSr
    {
        type     irreversibleArrhenius;
        reaction "CO2 + H2 = CO + H2O";
        A        6.46e10;    // Wang et al. via Islas et al. tab. 3 ; kf/kr = Kp de notre thermo (1.44 a 1000 K, 0.39 a 1500 K)
        beta     0;
        Ta       13590;
    }
"""

TAR = """    TARcracking
    {
        type     irreversibleBoundedArrhenius;
        reaction "C6H5OH + 5H2O = 6CO + 8H2";
        A        5.2e7;      // Boroson et al. 1989 : k = 9.55e4 exp(-11231/T) 1/s, rendu proportionnel a [H2O] (normalise a x_H2O = 0.15, 1000 K, 1 atm : 9.55e4/1.83e-3) pour rester realisable ; A VERIFIER SUR LE PDF
        beta     0;
        Ta       11231;      // E = 93.37 kJ/mol
    }
"""

EDM_WGS = (
    "        WGSf         { fuel CO; s 1e-12; products (CO2 H2); }   // 11/11/2026 : WGS scinde (sens direct)\n"
    "        WGSr         { fuel H2; s 1e-12; products (CO H2O); }   // 11/11/2026 : WGS scinde (sens inverse)\n"
)
EDM_TAR = "        TARcracking  { fuel C6H5OH; s 1e-12; products (CO H2); }   // article ECM 10/11/2026 : s ~ 0 (pas d'O2)\n"

ISOLANT = [
    (r"^(\s*rho\s+)2050;.*$", r"\g<1>600;   // [kg/m3] brique isolante, valeur typique, HYPOTHESE (article ECM, 09/11/2026)"),
    (r"^(\s*Cv\s+)960;.*$", r"\g<1>1000;   // [J/kg/K] brique isolante, valeur typique, HYPOTHESE (article ECM)"),
    (r"^(\s*kappa\s+)1\.0;.*$", r"\g<1>0.15;   // [W/m/K] brique isolante, valeur typique, HYPOTHESE (article ECM)"),
]


def remplace(path, motif, repl, n_attendu=1):
    txt = path.read_text()
    txt2, n = re.subn(motif, repl, txt, flags=re.M)
    assert n == n_attendu, f"{path}: {n} remplacement(s) pour {motif!r}"
    path.write_text(txt2)


def copie(base, nom):
    dst = Path(nom)
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(base, dst)
    return dst


def lisezmoi(cas, base, texte, ancien):
    (cas / "LISEZMOI.txt").write_text(
        f"{cas.name} (12/12/2026, reecriture ECM sur maille convergee) : copie exacte de {base} "
        f"(maille 2,5 mm, poreScale, couvercle, etat a 60 s, arret T1 + 420 s),\n"
        f"UN SEUL changement : {texte}\n"
        f"Remplace {ancien} (maille 5 mm, ancien melange EDM ; archives perdues).\n"
        f"Genere par campagne_maillage/creer_cas_ecm_L25.py.\n")


def gaz(nom, avec_craquage):
    cas = copie("L25_149", nom)
    cp = cas / "constant" / "fluidZone" / "chemistryProperties"
    txt = cp.read_text()
    assert txt.count(ANCRE_CHIMIE) == 1
    cp.write_text(txt.replace(ANCRE_CHIMIE, ANCRE_CHIMIE + WGS + (TAR if avec_craquage else "")))
    cb = cas / "constant" / "fluidZone" / "combustionProperties"
    ajout = EDM_WGS + (EDM_TAR if avec_craquage else "")
    remplace(cb, r"^(\s*TARoxidation\s*\{.*\n)", lambda m: m.group(1) + ajout)
    if avec_craquage:
        lisezmoi(cas, "L25_149", "gaz a l'eau scinde (WGSf Jones-Lindstedt, WGSr Wang) et craquage du goudron "
                 "(Boroson 1989, proportionnel a [H2O]) dans fluidZone/chemistryProperties et combustionProperties.",
                 "G149wgstarS")
    else:
        lisezmoi(cas, "L25_149", "gaz a l'eau scinde (WGSf Jones-Lindstedt, WGSr Wang) dans "
                 "fluidZone/chemistryProperties et combustionProperties.", "G298wgsS (a 298) ; nouveau a 149")


def paroi(base, nom, ancien):
    cas = copie(base, nom)
    tp = cas / "constant" / "solidZone" / "thermophysicalProperties"
    for motif, repl in ISOLANT:
        remplace(tp, motif, repl)
    lisezmoi(cas, base, "refractaire isolant dans solidZone/thermophysicalProperties : kappa 1,0 -> 0,15 W/m/K, "
             "rho 2050 -> 600 kg/m3, Cv 960 -> 1000 J/kg/K (valeurs typiques, HYPOTHESE).", ancien)


def sorties_298(cas):
    """Ajoute coupes et bilanPostes (sorties seules) comme dans L25_149."""
    for f in ("coupes", "bilanPostes"):
        shutil.copy(Path("L25_149") / "system" / f, cas / "system" / f)
    remplace(cas / "system" / "controlDict", r'^(\s*#include "sondesAxe".*\n)',
             lambda m: m.group(1) + '    #include "coupes"\n    #include "bilanPostes"\n')


def melange(nom, dp, texte):
    cas = copie("L25_149", nom)
    remplace(cas / "constant" / "fluidZone" / "combustionProperties",
             r"^(\s*dp\s+)6\.82e-3;.*$",
             lambda m: m.group(1) + f"{dp};     // 12/12/2026 : sensibilite du melange de pore, {texte}")
    lisezmoi(cas, "L25_149", f"dp de laminarEDM 6,82e-3 -> {dp} m, soit {texte}. Ce dp ne sert qu'au "
             "melange (pas a la physique du lit).", "P5_m05 / P5_m2")


def bilan_298():
    cas = copie("L25_298", "L25_298rb")
    remplace(cas / "constant" / "fluidZone" / "pyrolysisProperties",
             r"^(\s*ashDensity\s+2162;.*\n)",
             lambda m: m.group(1) + "    reactionBalance     on;    // 2026-12-12 L25_298rb : bilan par espece des "
             "reactions du solide (postProcessing/bilanReactions), resultats inchanges\n"
             "    reactionBalanceInterval 1;   // [s] simulees\n")
    sorties_298(cas)
    lisezmoi(cas, "L25_298", "reactionBalance on dans fluidZone/pyrolysisProperties (bilan carbone par processus, "
             "comme L25_149rb) ; sorties coupes et bilanPostes ajoutees. Doit reproduire L25_298 : T5 605,8 s, T1 2744,0 s.",
             "rien (nouveau) ; complete L25_149rb")


if __name__ == "__main__":
    gaz("L25_149g_wgs", False)
    gaz("L25_149g_wgstar", True)
    paroi("L25_149", "L25_149w_iso", "W149iso")
    paroi("L25_298", "L25_298w_iso", "W298iso")
    sorties_298(Path("L25_298w_iso"))
    melange("L25_149m05", "13.64e-3", "frequence x0,5 (terme convectif ; terme visqueux x0,25)")
    melange("L25_149m2", "3.41e-3", "frequence x2 (terme convectif ; terme visqueux x4)")
    bilan_298()
    print("7 cas crees.")
