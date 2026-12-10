#!/usr/bin/env python3
"""Cas de validation Pham et al. 2018 (Fuel Process. Technol. 178:226-235, doi 10.1016/j.fuproc.2018.05.029) :
pyrolyse oxydante de granulés de pin en lit fixe, air 0,022 kg/m2/s entrant par le HAUT, front qui MONTE depuis une
couche de charbon allumée sur la grille. Données : 01_COMBUSTION/validation_Pham2018/donnees_Pham2018.md.

Physique : celle de campagne_maillage/V13j_149 (v1.3 : CRECK 2502 + mélange de pore + rétrécissement + Biot,
chaleur de pyrolyse cohérente avec les Cp du solveur), sans réglage. Champs initiaux : ceux du tutoriel
kimReactor149 (0.orig), conditions aux limites reprises de l'état V13j_149 à 65 s.
Orientation réelle (z vers le haut, gravité -z) : la grille est en bas, l'affaissement (volPyrolysis::collapseBed)
tasse vers le bas, comme dans l'expérience.

Usage : python3 construire_pham.py [variante ...]     (défaut : toutes)
Puis, dans le conteneur OpenFOAM 8 : bash preparer.sh <cas>  (maillage, régions, champs initiaux, découpage).
"""
import math, os, re, shutil, sys

ICI = os.path.dirname(os.path.abspath(__file__))
DEPOT = os.path.dirname(ICI)
V13 = os.path.join(DEPOT, 'campagne_maillage', 'V13j_149')
V13ETAT = os.path.join(V13, 'processor0', '65')
TUTO = os.path.join(DEPOT, 'tutorials', 'kimReactor149', '0.orig')

# --- Géométrie (m) -------------------------------------------------------------------------------------------
R = 0.10            # rayon intérieur (diamètre 20 cm, sect. 2.1)
RL = 0.40           # rayon extérieur de la laine : 30 cm de laine réfractaire (sect. 2.1)
Z_GR0, Z_GR1 = 0.0875, 0.10     # bande « grille » (pertes de charge), comme V13
Z_CH = 0.20         # sommet de la couche de charbon : 10 cm sur la grille (sect. 2.3)
Z_LIT = 0.90        # sommet du lit initial : ~80 cm au-dessus de la grille (sect. 2.3)
Z_HAUT = 1.10       # entrée d'air : 20 cm d'espace libre au-dessus du lit (HYPOTHÈSE, non donné)
DZ = 0.010          # maille de base ; le lit est raffiné ensuite (refineMesh) -> 5 mm (P5)
TAN = math.tan(math.radians(2.5))

# --- Débit et granulés ---------------------------------------------------------------------------------------
G_AIR = 0.022                                   # kg/m2/s (sect. 2.3, Table 2)
MDOT = G_AIR * math.pi * R**2 * 5 / 360         # coin de 5 degrés
D_SV = 6 * (math.pi * 0.003**2 * 0.02) / (2 * math.pi * 0.003 * 0.02 + 2 * math.pi * 0.003**2)   # cylindre 6 x 20 mm
RHO_LIT = 657.0                                 # kg/m3 (Table 1)
HUM, CEND = 0.070, 0.0028                       # humidité (wb), cendres (db) (Table 1)
Y_ASH = CEND * (1 - HUM)
Y_ORG = 1 - HUM - Y_ASH
RHO_S = 1 / (HUM / 1000 + Y_ORG / 1220 + Y_ASH / 2162)    # masse volumique du solide (mélange harmonique du solveur)
EPS_LIT = 1 - RHO_LIT / RHO_S
EPS_CH = 0.45       # couche de charbon de départ : HYPOTHÈSE (non donnée ; vrac ~170 kg/m3 avec rho CHAR 305)

# Composition organique (fractions de la matière organique sèche)
VARIANTES = {
    # Ranzi et al. 2008, trois mélanges de référence (RM1 0,6 CELL + 0,4 HCE ; RM2 0,8 LIGO + 0,2 LIGC ;
    # RM3 0,8 LIGH + 0,2 LIGC) ajustés sur C 54,80 / H 5,65 % daf (Table 1) : caract.py
    'PH5_ranzi': {'CELL': 0.1992, 'GMSW': 0.1328, 'LIGO': 0.4807, 'LIGC': 0.1336, 'LIGH': 0.0537},
    # composition V13 du bois de Kim (normalisée), pour isoler l'effet de la composition
    'PH5_kim':   {'CELL': 0.4516, 'GMSW': 0.2453, 'LIGC': 0.0402, 'LIGO': 0.2629},
}

ENTETE = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Version:  8
\\*---------------------------------------------------------------------------*/
FoamFile {{ version 2.0; format ascii; class {cls}; {loc}object {obj}; }}
"""

def entete(obj, cls='dictionary', loc=''):
    return ENTETE.format(cls=cls, obj=obj, loc=f'location "{loc}"; ' if loc else '')

def ecrire(chemin, texte):
    os.makedirs(os.path.dirname(chemin), exist_ok=True)
    open(chemin, 'w').write(texte)

# --- blockMesh -----------------------------------------------------------------------------------------------
def block_mesh():
    zs = [0.0, Z_GR0, Z_GR1, Z_LIT, Z_HAUT]
    noms = ['plenum', 'plenum', 'biomass_bed', 'gas_zone']
    nz = [9, 5, round((Z_LIT - Z_GR1) / DZ), round((Z_HAUT - Z_LIT) / DZ)]
    v = []
    for z in zs:
        v += [(0, 0, z), (R, -R * TAN, z), (R, R * TAN, z), (RL, -RL * TAN, z), (RL, RL * TAN, z)]
    blocs = []
    for k in range(4):
        a, b = 5 * k, 5 * (k + 1)
        blocs.append(f'    hex ({a} {a+1} {a+2} {a} {b} {b+1} {b+2} {b}) {noms[k]} (10 1 {nz[k]}) simpleGrading (1 1 1)')
        blocs.append(f'    hex ({a+1} {a+3} {a+4} {a+2} {b+1} {b+3} {b+4} {b+2}) refractory (15 1 {nz[k]}) simpleGrading (6 1 1)')
    t = 4 * 5
    back = ' '.join(f'({5*k} {5*k+1} {5*k+6} {5*k+5}) ({5*k+1} {5*k+3} {5*k+8} {5*k+6})' for k in range(4))
    front = ' '.join(f'({5*k} {5*k+2} {5*k+7} {5*k+5}) ({5*k+2} {5*k+4} {5*k+9} {5*k+7})' for k in range(4))
    outer = ' '.join(f'({5*k+3} {5*k+4} {5*k+9} {5*k+8})' for k in range(4))
    return entete('blockMeshDict') + f"""// Pham et al. 2018 : réacteur de 20 cm de diamètre, 30 cm de laine réfractaire, coin axisymétrique de 5 degrés.
// z = 0 : sortie des produits sous la grille ; grille {Z_GR0}-{Z_GR1} m ; charbon {Z_GR1}-{Z_CH} m ; granulés {Z_CH}-{Z_LIT} m ;
// espace libre {Z_LIT}-{Z_HAUT} m ; entrée d'air en haut. Laine : 15 mailles radiales resserrées vers l'intérieur.
convertToMeters 1;
vertices
(
""" + '\n'.join(f'    ({x:.10g} {y:.10g} {z:.10g})' for x, y, z in v) + """
);
blocks
(
""" + '\n'.join(blocs) + f"""
);
edges ( );
boundary
(
    inlet       {{ type patch; faces ( ({t} {t+1} {t+2} {t}) ); }}   // sommet : entrée d'air (Pham : air par le haut)
    outlet      {{ type patch; faces ( (0 1 2 0) ); }}   // fond : sortie des produits sous la grille
    outerWall   {{ type wall;  faces ( {outer} ); }}   // face externe de la laine
    solidBottom {{ type wall;  faces ( (1 3 4 2) ); }}
    solidTop    {{ type wall;  faces ( ({t+1} {t+3} {t+4} {t+2}) ); }}
    back        {{ type wedge; faces ( {back} ); }}
    front       {{ type wedge; faces ( {front} ); }}
);
mergePatchPairs ( );
"""

def topo_fluide():
    return entete('topoSetDict') + f"""// Exécuté après splitMeshRegions (topoSet -region fluidZone).
actions
(
    {{ name igniterZone; type cellSet; action new; source boxToCell; sourceInfo {{ box (-0.001 -0.02 {Z_CH-0.010:.4f}) ({R+0.001} 0.02 {Z_CH:.4f}); }} }}   // surface du charbon allumée (sect. 2.3)
    {{ name plenum;      type cellSet; action new; source boxToCell; sourceInfo {{ box (-0.001 -0.02 -0.001) ({R+0.001} 0.02 {Z_GR1}); }} }}
    {{ name biomass_bed; type cellSet; action new; source boxToCell; sourceInfo {{ box (-0.001 -0.02 {Z_GR1}) ({R+0.001} 0.02 {Z_LIT}); }} }}
    {{ name charcoal;    type cellSet; action new; source boxToCell; sourceInfo {{ box (-0.001 -0.02 {Z_GR1}) ({R+0.001} 0.02 {Z_CH}); }} }}
    {{ name gas_zone;    type cellSet; action new; source boxToCell; sourceInfo {{ box (-0.001 -0.02 {Z_LIT}) ({R+0.001} 0.02 {Z_HAUT+0.001}); }} }}
);
"""

def topo_grille():
    return entete('topoSetDict') + f"""actions
(
    {{ name grate; type cellSet;     action new; source boxToCell;     sourceInfo {{ box (-0.001 -0.02 {Z_GR0}) ({R+0.001} 0.02 {Z_GR1}); }} }}
    {{ name grate; type cellZoneSet; action new; source setToCellZone; sourceInfo {{ set grate; }} }}
);
"""

def topo_raff():
    return entete('topoSetDict') + f"""actions
(
    {{ name c0; type cellSet; action new; source boxToCell; sourceInfo {{ box (-1 -1 {Z_GR1}) (1 1 {Z_LIT}); }} }}
);
"""

def set_fields(compo):
    lignes = []
    for k, f in compo.items():
        lignes.append(f'            volScalarFieldValue Y{k:<9s} {f * Y_ORG:.6f}')
    especes = sorted(set(k for c in VARIANTES.values() for k in c))
    defaut = '\n'.join(f'    volScalarFieldValue Y{k:<9s} 0' for k in especes + ['CHAR'])
    return entete('setFieldsDict') + f"""// Granulés de pin (Table 1) : humidité {HUM} (wb), cendres {CEND} (db) -> Yash {Y_ASH:.5f}, organique {Y_ORG:.5f}.
// Porosité du lit = 1 - rho_lit/rho_solide = 1 - {RHO_LIT:.0f}/{RHO_S:.1f} = {EPS_LIT:.4f}
//   (rho_solide = mélange harmonique du solveur : eau 1000, organique 1220, cendres 2162 kg/m3).
// Couche de charbon de départ (sect. 2.3) : CHAR, porosité {EPS_CH} (HYPOTHÈSE), cendres 1,5 % (Table 4, char produit).
defaultFieldValues
(
    volScalarFieldValue Ts          300
    volScalarFieldValue porosityF   1
    volScalarFieldValue porosityF0  1
    volScalarFieldValue Ymoisture   0
    volScalarFieldValue Yash        0
{defaut}
);
regions
(
    zoneToCell
    {{
        name    biomass_bed;
        fieldValues
        (
            volScalarFieldValue porosityF   {EPS_LIT:.5f}
            volScalarFieldValue porosityF0  {EPS_LIT:.5f}
            volScalarFieldValue Ymoisture   {HUM:.5f}
            volScalarFieldValue Yash        {Y_ASH:.5f}
{chr(10).join(lignes)}
        );
    }}
    cellToCell
    {{
        set     charcoal;
        fieldValues
        (
            volScalarFieldValue porosityF   {EPS_CH}
            volScalarFieldValue porosityF0  {EPS_CH}
            volScalarFieldValue Ymoisture   0
            volScalarFieldValue Yash        0.015
            volScalarFieldValue YCHAR       0.985
{chr(10).join(re.sub(r'[0-9.]+$', '0', l) for l in lignes)}
        );
    }}
);
"""

# --- champs initiaux : 0.orig du tutoriel, conditions aux limites de l'état V13j_149 ----------------------------
PATCHS = ('inlet', 'outlet', 'back', 'front', 'fluidZone_to_solidZone', 'solidZone_to_fluidZone', 'outerWall',
          'solidBottom', 'solidTop')

def bc_v13(region, champ, interne):
    """bloc boundaryField du champ dans l'état V13j_149 (patchs utiles, valeurs non uniformes -> uniformes)"""
    f = os.path.join(V13ETAT, region, champ)
    if not os.path.isfile(f):
        return None
    s = open(f, errors='ignore').read()
    b = s[s.find('boundaryField'):]
    out = []
    for m in re.finditer(r'\n    (\w+)\n    \{(.*?)\n    \}', b, re.S):
        p, corps = m.group(1), m.group(2)
        if p not in PATCHS:
            continue
        corps = re.sub(r'nonuniform List<(\w+)>\s*\n?\s*\d+\s*\n?\s*\((?:[^()]|\([^()]*\))*\)', lambda x: f'uniform {interne}', corps, flags=re.S)
        corps = re.sub(r'nonuniform List<\w+>\s*0\(\)', f'uniform {interne}', corps)
        zero = '(0 0 0)' if interne.startswith('(') and len(interne.split()) == 3 else '0'
        corps = re.sub(r'(\n\s*(?:valueFraction|refGradient|gradient)\s+)uniform\s+[^;]+;', rf'\g<1>uniform {zero};', corps)
        corps = re.sub(r'(\n\s*value\s+)uniform\s+\(-?0 -?0 [0-9.e+-]+\);', r'\g<1>uniform (0 0 0);', corps)
        out.append(f'    {p}\n    {{{corps}\n    }}')
    return 'boundaryField\n{\n' + '\n'.join(out) + '\n}\n'

def champ_interne(texte):
    return re.search(r'internalField\s+uniform\s+([^;]+);', texte).group(1).strip()

def champs_initiaux(cas):
    for region in ('fluidZone', 'solidZone'):
        src = os.path.join(TUTO, region)
        dst = os.path.join(cas, '0.orig', region)
        os.makedirs(dst, exist_ok=True)
        noms = sorted(os.listdir(src))
        if region == 'fluidZone':
            noms = [n for n in noms if n not in ('Yfuel', 'Ychar')]   # espèces v1.1, remplacées par CRECK
            nouveaux = sorted(set(k for c in VARIANTES.values() for k in c)) + ['CHAR']
        else:
            nouveaux = []
        for n in noms:
            t = open(os.path.join(src, n)).read()
            if n != 'cellToRegion':
                bc = bc_v13(region, n, champ_interne(t))
                if bc:
                    t = t[:t.find('boundaryField')] + bc
            if region == 'solidZone' and n == 'T':
                t = re.sub(r'(outerWall\s*\{[^}]*?)thicknessLayers\s+List<scalar>\s*1\([^)]*\);\s*kappaLayers\s+List<scalar>\s*1\([^)]*\);',
                           r'\1thicknessLayers List<scalar> 0(); kappaLayers List<scalar> 0();', t, flags=re.S)
            open(os.path.join(dst, n), 'w').write(t)
        if region == 'fluidZone':   # espèces gazeuses de V13 absentes du tutoriel (C2H4) : gabarit CO
            for g_ in ('C2H4',):
                t = open(os.path.join(dst, 'CO')).read()
                t = re.sub(r'(object\s+)CO;', rf'\g<1>{g_};', t)
                open(os.path.join(dst, g_), 'w').write(t)
        for k in nouveaux:
            t = open(os.path.join(dst, 'Yash')).read().replace('object      Yash', f'object      Y{k}').replace('object Yash', f'object Y{k}')
            t = re.sub(r'(object\s+)Yash;', rf'\1Y{k};', t)
            open(os.path.join(dst, f'Y{k}'), 'w').write(t)

# --- construction d'un cas -----------------------------------------------------------------------------------
def remplacer(chemin, motif, rempl, n=1):
    s = open(chemin).read()
    s2, k = re.subn(motif, rempl, s, count=n, flags=re.M)
    if k == 0:
        raise SystemExit(f'motif introuvable dans {chemin} : {motif}')
    open(chemin, 'w').write(s2)

def construire(nom):
    cas = os.path.join(ICI, nom)
    if os.path.exists(cas):
        shutil.rmtree(cas)
    os.makedirs(cas)
    # constant : physique de V13j_149 sans maillage ni état
    for r in ('constant', 'system'):
        shutil.copytree(os.path.join(V13, r), os.path.join(cas, r),
                        ignore=shutil.ignore_patterns('polyMesh', 'cellToRegion', '*.hrCRECK', 'blockMeshDict*', 'bilanPostes', 'coupes'))
    C = os.path.join(cas, 'constant'); S = os.path.join(cas, 'system')
    ecrire(os.path.join(S, 'blockMeshDict'), block_mesh())
    ecrire(os.path.join(S, 'fluidZone', 'topoSetDict'), topo_fluide())
    ecrire(os.path.join(S, 'fluidZone', 'topoSetDict.grate'), topo_grille())
    ecrire(os.path.join(S, 'fluidZone', 'topoSetDict.refineZ'), topo_raff())
    ecrire(os.path.join(S, 'solidZone', 'topoSetDict.refineZ'), topo_raff())
    for r_ in ('fluidZone', 'solidZone'):   # refineMesh -region lit system/<région>/refineMeshDict
        shutil.copy(os.path.join(S, 'refineMeshDict'), os.path.join(S, r_, 'refineMeshDict'))
    for f in ('topoSetDict.lid', 'createPatchDict'):
        p = os.path.join(S, 'fluidZone', f)
        if os.path.exists(p):
            os.remove(p)
    ecrire(os.path.join(S, 'fluidZone', 'setFieldsDict'), set_fields(VARIANTES[nom]))
    # controlDict : sondes aux cotes des thermocouples (tous les 10 cm), bilan et coupes retirés
    cd = os.path.join(S, 'controlDict')
    s = open(cd).read()
    s = re.sub(r'\n\s*#include "bilanPostes"', '', s)
    s = re.sub(r'\n\s*#include "coupes"', '', s)
    sondes = '\n'.join(f'            (0.002 0 {Z_GR1 + h:.4f})   // {100*h:.0f} cm au-dessus de la grille' for h in
                       (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70))
    s = re.sub(r'(probesKim_fluid\s*\{.*?probeLocations\s*\().*?(\n\s*\);)', lambda m: m.group(1) + '\n' + sondes + m.group(2), s, flags=re.S)
    s = re.sub(r'(fields\s*\(T Ts O2 CO CO2 H2 CH4 H2O C6H5OH U p porosityF Ymoisture )Yfuel Ychar( Yash\);)', r'\1YCHAR\2', s)
    s = re.sub(r'(probesKim_solid\s*\{.*?probeLocations\s*\().*?(\n\s*\);)',
               lambda m: m.group(1) + '\n' + '\n'.join(f'            ({r_:.3f} 0 {Z_GR1 + 0.35:.3f})' for r_ in (0.105, 0.15, 0.25, 0.39)) + m.group(2), s, flags=re.S)
    s = re.sub(r'^(ergunDp\s+)[0-9.e-]+;.*$', rf'\g<1>{D_SV:.5f};   // [m] d_sv du cylindre 6 x 20 mm (Pham 2018 sect. 2.2)', s, flags=re.M)
    s = re.sub(r'^(endTime\s+)[0-9.e+]+;', r'\g<1>9000;', s, flags=re.M)
    s = re.sub(r'^(writeInterval\s+)[0-9.e+]+;', r'\g<1>60;', s, flags=re.M)
    s = re.sub(r'^(startFrom\s+)\w+;', r'\1latestTime;', s, flags=re.M)
    s = re.sub(r'^(application\s+)\S+;.*$', r'\1porousGasificationFoamMR;', s, flags=re.M)
    open(cd, 'w').write(s)
    for f in ('sondesNominales', 'sondesAxe'):
        p = os.path.join(S, f)
        t = open(p).read()
        t = re.sub(r'(probeLocations\s*\().*?(\n\s*\);)', lambda m: m.group(1) + '\n' + '\n'.join(
            f'        (0.002 0 {Z_GR1 + h:.3f})' for h in (0.15, 0.25, 0.35, 0.45, 0.55)) + m.group(2), t, flags=re.S)
        open(p, 'w').write(t)
    # granulés de Pham : diamètre équivalent, coefficients d'échange recalculés (même méthode que V13, G = 0,022)
    Re = G_AIR * D_SV / 3.698e-5
    h = (2 + 1.1 * Re**0.6 * 0.709**(1 / 3)) * 0.0573 / D_SV
    Sc = 3.698e-5 / (0.4354 * 9.03e-5)
    hm = (2 + 1.1 * Re**0.6 * Sc**(1 / 3)) * 9.03e-5 / D_SV
    HT = os.path.join(C, 'fluidZone', 'heatTransferProperties')
    remplacer(HT, r'^(\s*h\s+)[0-9.]+;.*$', rf'\g<1>{h:.1f};   // [W/m2/K] Wakao-Kaguei, G 0,022 kg/m2/s, d_sv {1000*D_SV:.2f} mm : Re {Re:.2f} (méthode ci-dessus)')
    remplacer(HT, r'^(\s*d0\s+)[0-9.e-]+;.*$', rf'\g<1>{D_SV:.5f};   // d_sv du cylindre 6 x 20 mm (Pham 2018)')
    ST = os.path.join(C, 'fluidZone', 'specieTransferProperties')
    remplacer(ST, r'^(\s*h\s+)[0-9.]+;.*$', rf'\g<1>{hm:.4f};   // [m/s] Wakao-Funazkri, G 0,022 kg/m2/s, d_sv {1000*D_SV:.2f} mm')
    remplacer(ST, r'^(\s*d0\s+)[0-9.e-]+;.*$', rf'\g<1>{D_SV:.5f};')
    remplacer(os.path.join(C, 'fluidZone', 'combustionProperties'), r'^(\s*dp\s+)[0-9.e-]+;', rf'\g<1>{D_SV:.4e};')
    # allumage : surface du charbon (1 cm) tenue à 1000 K pendant 300 s (Pham : allume-feu + air fort jusqu'à 950 °C)
    PY = os.path.join(C, 'fluidZone', 'pyrolysisProperties')
    remplacer(PY, r'^(\s*igniterTemperature\s+)[0-9.]+;.*$', r'\g<1>1000;   // Pham : surface du charbon allumée, T9 = 950 °C avant la réduction d air (HYPOTHÈSE : 1000 K)')
    remplacer(PY, r'^(\s*igniterDuration\s+)[0-9.]+;.*$', r'\g<1>300;   // HYPOTHÈSE')
    # laine réfractaire (paroi) : HYPOTHÈSE (propriétés non données par Pham)
    TP = os.path.join(C, 'solidZone', 'thermophysicalProperties')
    remplacer(TP, r'^(\s*rho\s+)[0-9.]+;.*$', r'\g<1>128;    // [kg/m3] laine réfractaire, HYPOTHÈSE (non donnée par Pham)')
    remplacer(TP, r'^(\s*Cv\s+)[0-9.]+;.*$', r'\g<1>1000;   // [J/kg/K] HYPOTHÈSE')
    remplacer(TP, r'^(\s*kappa\s+)[0-9.]+;.*$', r'\g<1>0.12;   // [W/m/K] HYPOTHÈSE (laine vers 500 °C) ; NB : reprise directe k 0,1 instable sur V13jF')
    champs_initiaux(cas)
    # débit d'air
    U = os.path.join(cas, '0.orig', 'fluidZone', 'U')
    remplacer(U, r'(massFlowRate\s+constant\s+)[0-9.e+-]+;', rf'\g<1>{MDOT:.6e};')
    for f in ('ARRET', 'LISEZMOI.txt'):
        if os.path.exists(os.path.join(cas, f)):
            os.remove(os.path.join(cas, f))
    # arrêt : 300 s après le passage à 600 °C de la sonde à 55 cm (colonne 12 = 11e sonde)
    ecrire(os.path.join(cas, 'ARRET'), '12 300\n')
    ecrire(os.path.join(cas, 'LISEZMOI.txt'), f"""{nom} : validation sur Pham et al. 2018 (granulés de pin, air 0,022 kg/m2/s par le haut, front montant).
Construit par validation_pham/construire_pham.py ; physique de campagne_maillage/V13j_149 (v1.3) sans réglage.
Composition organique : {VARIANTES[nom]}.
Porosité du lit {EPS_LIT:.4f} ; d_sv {1000*D_SV:.2f} mm ; débit (coin 5°) {MDOT:.4e} kg/s.
Hypothèses (non données par Pham) : espace libre 20 cm, laine rho 128 / cp 1000 / k 0,12, charbon de départ porosité {EPS_CH},
allumage 1000 K sur 1 cm pendant 300 s, acier du tube négligé.
Cibles (pin, zone 25-45 cm) : vitesse du front 0,28 cm/min ; consommation 0,029 kg/m2/s daf ; char 18,6 % daf ; pic ~720 °C ;
épaisseur du front 5,7 cm ; ER 0,14.
Préparation : bash ../preparer.sh {nom} (conteneur OpenFOAM 8).
""")
    print(f'{nom} : eps {EPS_LIT:.4f}, d_sv {D_SV*1000:.2f} mm, h {h:.1f}, hm {hm:.4f}, mdot {MDOT:.4e}')

if __name__ == '__main__':
    for n in (sys.argv[1:] or VARIANTES):
        construire(n)
