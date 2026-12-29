#!/usr/bin/env python3
"""Passage a l'etape 2 (60 s) : pose le couvercle sur le patch 'lid', allumeur a 1000 K, endTime 2400.
Lance par lancer_cas.sh dans le dossier du cas quand l'etape 1 est terminee."""
import re
from pathlib import Path

ZG = {"C6H5OH", "CH4", "CO", "CO2", "Df", "H2", "H2O", "N2", "O2", "T", "Ts", "p", "porosityF", "porosityF0",
      "Yash", "Yash0", "Ychar", "Ychar0", "Yfuel", "Yfuel0", "Ymoisture", "Ymoisture0", "Yrefractory", "Yrefractory0"}
MARSHAK = ("type            MarshakRadiation;\n        T               T;\n        emissivityMode  lookup;\n"
           "        emissivity      uniform 0.67;\n        value           uniform 0;")
procs = sorted(Path(".").glob("processor*"))
assert procs
for p in procs:
    t = max((x for x in p.iterdir() if re.fullmatch(r"[0-9.]+", x.name)), key=lambda x: float(x.name))
    assert 59.9 < float(t.name) < 60.5, t
    vus = set()
    for f in (t / "fluidZone").iterdir():
        if f.name in ("phi", "qr", "surfFrad"):   # recalcules au redemarrage (absents de l'etat a 60 s des cas de reference)
            f.unlink(); continue
        s = f.read_text(encoding="latin1")
        bc = "type            zeroGradient;" if f.name in ZG else "type            noSlip;" if f.name == "U" else MARSHAK if f.name == "G" else None
        if bc is None:
            continue
        i = s.index("boundaryField")
        m = re.search(r"\n    lid\s*\n    \{.*?\n    \}", s[i:], re.S)
        assert m, f
        f.write_text(s[:i + m.start()] + "\n    lid\n    {\n        " + bc + "\n    }" + s[i + m.end():], encoding="latin1")
        vus.add(f.name)
    assert {"U", "G", "T", "p", "O2", "porosityF"} <= vus, vus
    u = t / "uniform" / "time"
    if u.exists():
        u.unlink()                                # repart avec deltaT de controlDict (1e-4), comme les cas de reference


def regle(f, cle, v):
    s = Path(f).read_text(encoding="latin1")
    s, n = re.subn(rf"(?m)^(\s*{cle}\s+)[^;]+;", rf"\g<1>{v};", s, count=1)
    assert n == 1, (f, cle)
    Path(f).write_text(s, encoding="latin1")


regle("constant/fluidZone/pyrolysisProperties", "igniterTemperature", 1000)
regle("system/controlDict", "endTime", 2400)
regle("system/controlDict", "writeInterval", 60)
regle("system/controlDict", "deltaT", "1e-4")
print("etape 2 : couvercle pose, allumeur 1000 K, endTime 2400")
