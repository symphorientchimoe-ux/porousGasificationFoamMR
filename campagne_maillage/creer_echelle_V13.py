#!/usr/bin/env python3
"""Echelle d'ingredients v1.3 (17/12/2026, prochain article, hors ECM) : cas de sensibilite a partir de V13j_149.

Base : V13j_149 (v1.3 : CRECK + melange de pore + retrecissement A + Biot C, chaleur de pyrolyse coherente,
sans facteur regle ; etat a 65 s). Un seul changement par cas. Arret a T4 + 60 s (ARRET « 6 60 ») :
on ne mesure que l'intervalle T5 -> T4 (V13j : 736 s ; Kim : 880 s), car la v1.3 ne calcule que 7-9 s/h.

  V13j_t05   transferts gaz-solide x0,5 (h chaleur 44,7 -> 22,35 W/m2/K, h matiere 0,0748 -> 0,0374 m/s, CONVvol a 65 s idem)
  V13j_m05   frequence du melange de pore x0,5 (dp de laminarEDM 6,82e-3 -> 13,64e-3 m ; dp ne sert qu'au melange)

Plan : 01_COMBUSTION/PLAN_ECHELLE_INGREDIENTS_v13_2026-12-17.md.
Usage : python3 creer_echelle_V13.py   (depuis campagne_maillage/)
"""
import shutil
from pathlib import Path
from creer_sensibilite_L25 import remplace, facteur_ligne, transforme_champ, NUM

BASE = Path("V13j_149")


def copie(nom):
    dst = Path(nom)
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(BASE, dst)
    (dst / "ARRET").write_text("6 60\n")
    return dst


def lisezmoi(cas, texte):
    (cas / "LISEZMOI.txt").write_text(
        f"{cas.name} (17/12/2026, echelle d'ingredients v1.3, prochain article) : copie exacte de V13j_149 "
        f"(v1.3, CRECK + melange de pore + A + C, chaleur coherente 231 kJ/kg, 149 kg/m2h, couvercle, etat a 65 s),\n"
        f"UN SEUL changement : {texte}\n"
        f"Arret a T4 + 60 s (ARRET « 6 60 ») : intervalle T5 -> T4 seulement. Reference V13j_149 : T5 746,1 s, T4 1482 s "
        f"(736 s) ; Kim 2016 : 880 s.\nGenere par campagne_maillage/creer_echelle_V13.py.\n")


def main():
    cas = copie("V13j_t05")
    cf = cas / "constant" / "fluidZone"
    remplace(cf / "heatTransferProperties", *facteur_ligne("h", 0.5))
    remplace(cf / "specieTransferProperties", *facteur_ligne("h", 0.5))
    for d in sorted(cas.glob("processor*/65/fluidZone")):
        transforme_champ(d / "CONVvol", lambda x: x * 0.5)
    lisezmoi(cas, "coefficients de transfert gaz-solide x0,5 : h chaleur (44,7 W/m2/K) et h matiere (0,0748 m/s), "
                  "champ CONVvol de l'etat a 65 s idem. Analogue v1.1 : L25_149s_t05 (front -4 %).")

    cas = copie("V13j_m05")
    remplace(cas / "constant" / "fluidZone" / "combustionProperties",
             rf"^(\s*dp\s+)({NUM})(\s*;)", lambda m: m.group(1) + "13.64e-3" + m.group(3))
    lisezmoi(cas, "dp de laminarEDM 6,82e-3 -> 13,64e-3 m, soit frequence de melange x0,5 (terme convectif ; terme "
                  "visqueux x0,25). Ce dp ne sert qu'au melange. Analogue v1.1 : L25_149m05 (front -7 %).")
    print("2 cas crees : V13j_t05, V13j_m05")


if __name__ == "__main__":
    main()
