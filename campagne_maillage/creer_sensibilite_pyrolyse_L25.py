#!/usr/bin/env python3
"""Cree les 4 sensibilites de devolatilisation et de retrait (evaluations du 28/12/2026) a partir de L25_149rb
(2,5 mm, poreScale, 149 kg/m2h, couvercle, etat a 60 s, reactionBalance on). Un seul changement par cas.

  L25_149p_hr   chaleur de pyrolyse +4,2e5 -> -3,83e5 J/kg (valeur qui boucle le PCS sec de Kim)
  L25_149p_yc25 rendement en char 20 -> 25 (haut de la plage 15-25), repartition qui boucle C, H, O (note du cas)
  L25_149p_dvm  devolatilisation ralentie : A x exp(-2,9), borne basse de Di Blasi et Branca 2001 (= S_dvm a 5 mm)
  L25_149p_sa10 coefficient de retrait shrinkA 0,8 -> 1,0 (= S_sa10 a 5 mm)

L'etat a 60 s, commun a toutes les sensibilites, a ete calcule avec les valeurs de reference.
Usage : python3 creer_sensibilite_pyrolyse_L25.py   (depuis campagne_maillage/)"""
import shutil
from pathlib import Path

BASE = Path("L25_149rb")
CH, PY = "constant/fluidZone/chemistryProperties", "constant/fluidZone/pyrolysisProperties"
REAC = "    100 fuel = 20 char + 10.13 CO + 19.24 CO2 + 0.94 H2 + 1.67 CH4 + 25.17 H2O + 22.85 C6H5OH\n"
YC25 = "    100 fuel = 25 char + 9.09 CO + 17.34 CO2 + 0.94 H2 + 1.57 CH4 + 28.38 H2O + 17.68 C6H5OH\n"
CAS = {
    "L25_149p_hr": (CH, "\n    (4.4e9 16982 300 4.2e5 1.0)", "\n    (4.4e9 16982 300 -3.83e5 1.0)", "chaleur de pyrolyse +4,2e5 -> -3,83e5 J/kg (exothermique, boucle le PCS sec de Kim)"),
    "L25_149p_yc25": (CH, REAC, YC25, "rendement en char 20 -> 25 kg/100 kg, repartition des volatils bouclant C, H, O"),
    "L25_149p_dvm": (CH, "\n    (4.4e9 16982 300 4.2e5 1.0)", "\n    (242102080 16982 300 4.2e5 1.0)", "facteur pre-exponentiel de la devolatilisation x exp(-2,9)"),
    "L25_149p_sa10": (PY, "\n    shrinkA          0.8;", "\n    shrinkA          1.0;", "coefficient de retrait shrinkA 0,8 -> 1,0"),
}
for nom, (f, a, b, texte) in CAS.items():
    d = Path(nom)
    assert not d.exists(), f"{nom} existe deja"
    shutil.copytree(BASE, d)
    s = (d / f).read_text()
    assert s.count(a) == 1, (nom, s.count(a))
    (d / f).write_text(s.replace(a, b))
    (d / "LISEZMOI.txt").write_text(f"{nom} (29/12/2026, evaluations ECM du 28/12) : copie exacte de L25_149rb (149 kg/m2h, couvercle, 2,5 mm,\n"
        f"melange de pore, etat a 60 s, bilans, arret T1 + 420 s). UN SEUL changement : {texte}.\n"
        "Reference L25_149rb : T5 796,0 s ; T1 3978,5 s ; IFS 3,77 mm/min ; BR 139,4 kg/m2h ; BR/IR 0,83.\n"
        "Genere par campagne_maillage/creer_sensibilite_pyrolyse_L25.py.\n")
assert abs(sum((25, 9.09, 17.34, .94, 1.57, 28.38, 17.68)) - 100) < 1e-9
print(len(CAS), "cas crees")
