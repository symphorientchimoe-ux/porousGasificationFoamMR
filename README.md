# porousGasificationFoamMR

An OpenFOAM-8 solver for the thermochemical conversion of a fixed bed of solid fuel (drying, devolatilisation, char oxidation and gasification, gas-phase combustion) inside a refractory-lined reactor. It is derived from porousGasificationFoam (P.J. Żuk et al., Comput. Phys. Commun. 278 (2022) 108407, https://github.com/btuznik/porousGasificationFoam) and keeps its porous-medium description of the bed.

What this version adds:

- a second mesh region (`solidZone`, the refractory wall) solved by conduction and coupled to the gas region (`fluidZone`) by conjugate temperature and Marshak radiative boundary conditions;
- a laminar eddy-dissipation combustion model, `laminarEDM`, in which the resolved strain rate replaces the turbulent dissipation frequency;
- an optional pore-scale mixing frequency for `laminarEDM`, |U|/(eps dp) + nu/dp², which contains no velocity gradient and makes the computed front speed independent of the mesh;
- an Ergun bed resistance recomputed at every time step from the local porosity (viscous term, and optionally the inertial term);
- an opt-in, mass-conserving bed-collapse remap (Yang's shrinkage law);
- extra time-step criteria (refractory diffusion number, radiative, gas-exchange, velocity-growth and gas heat-release limits);
- corrections that close the global mass and energy balances, described in the accompanying paper.

The physics, the corrections and the validation against the counter-current wood-pellet reactor of Kim et al. (Waste Management 49, 2016) are described in the accompanying article (Computer Physics Communications, submitted).

## Requirements

- OpenFOAM-8 (The OpenFOAM Foundation). Version used for the paper: build 8-a86b07b9dabb.
- A C++ compiler supported by OpenFOAM-8 (tested with GCC on Linux x86-64).
- Python 3 with numpy and matplotlib, only for the post-processing scripts of the test cases.

## Building

```sh
source /path/to/OpenFOAM-8/etc/bashrc
./Allwmake
```

The libraries are installed in `$FOAM_USER_LIBBIN` and the solver in `$FOAM_USER_APPBIN`, the standard OpenFOAM user locations. `./Allwclean` removes the build files.

The libraries keep the names of porousGasificationFoam (`libHGSradiationModels`, `libHGSheterogeneousPyrolysisModels`, `libfieldPorosityModel`, `libHGSsolid`, `libHGSSolidThermo`, `libsolidChemistryModel`). If the original porousGasificationFoam is installed in the same `$FOAM_USER_LIBBIN`, the two will overwrite each other: install them under different user directories (set `WM_PROJECT_USER_DIR`, or `FOAM_USER_LIBBIN` and `FOAM_USER_APPBIN`, before building).

## Directory layout

```
applications/solvers/porousGasificationFoamMR   solver (two regions, laminarEDM, Ergun, time-step control)
src/porousGasificationMedia                     libraries: pyrolysis (volPyrolysis, bed collapse), radiation
                                                (heterogeneous P1), solid thermophysics and chemistry, porosity
tutorials/                                      test cases with reference results (see tutorials/README.md)
COPYING                                         GNU General Public License v3
```

## Running

A case has two regions, `fluidZone` (plenum, bed and freeboard, as in porousGasificationFoam) and `solidZone` (refractory). The region names are fixed. Run in serial with

```sh
porousGasificationFoamMR
```

or in parallel with `decomposePar -allRegions` and `mpirun -np N porousGasificationFoamMR -parallel`.

Note: in a multi-region case, the gas chemistry model reads `reactions` and `odeCoeffs` from the case-level `constant/chemistryProperties`, not from `constant/fluidZone/`. Changes written only in the region directory are silently ignored.

## Options added by this version

Unless stated otherwise, a feature is off, or reproduces the behaviour of porousGasificationFoam, when its keyword is absent.

| Feature | Where | Keyword (default) |
|---|---|---|
| Laminar EDM combustion | `constant/fluidZone/combustionProperties` | `combustionModel laminarEDM<psiReactionThermo>;` coefficients in `laminarEDMCoeffs`: `A` (4), `B` (0.5), `oxidant`, `reactions` (required) |
| Porosity-weighted realizability cap of laminarEDM | `laminarEDMCoeffs` | `porosityWeightedCap` (no) |
| Pore-scale mixing inside the bed | `laminarEDMCoeffs` | `mixing poreScale;` (`strainRate`), with `dp` the particle diameter and `epsBed` (0.99) |
| Output of the solid reaction rates by species | `pyrolysisCoeffs` | `reactionBalance` (false), `reactionBalanceInterval` (1 s) |
| Ergun resistance from the local porosity | cellZone `biomass_bed`; `system/controlDict` | always on if the zone exists; `ergunDp` particle diameter (0.05 m) |
| Inertial Ergun term | `system/controlDict` | `ergunInertialEps` (no); then set `forchheimerCoeff 0` in `constant/fluidZone/porosityProperties` |
| Kinetic energy update after the pressure correction | `system/controlDict` | `updateK` (no) |
| Bed collapse | `constant/fluidZone/pyrolysisProperties`, `pyrolysisCoeffs` | `bedCollapse` (off), `shrinkA` (0.8), `collapseInterval` (20 s), `bedZoneName`, `phiS0Ref`, `phiS0Init`, `collapseMinPhis` (1e-3) |
| Held igniter | `pyrolysisCoeffs` | `igniterCellSet`, `igniterTemperature`, `igniterDuration` |
| Porosity ceiling from the ash | `pyrolysisCoeffs` | `ashDensity` (650 kg/m³) |
| Radiation–solid temperature sub-iterations | `constant/fluidZone/radiationProperties` | `nRadCorrectors` (1, off) |
| Under-relaxation of the wall radiative flux | `radiationProperties` | `qrRelax` (1, off; 0.3 used in the paper) |
| Time-step limits | `system/controlDict` | `maxRa`, `maxGa`, `maxUa` (0.3 each), `UaSmall` velocity floor of the `maxUa` criterion (1e-3 m/s); refractory diffusion number always on |
| Gas heat-release time-step limit | `constant/fluidZone/chemistryProperties` | `gasChemistryTimeStepControl` (false), `gasAlphaTemp` (0.05) |
| Bounded Arrhenius rate (temperature floored above 0 K) | `constant/reactions` | reaction type `irreversibleBoundedArrhenius` |

The defaults and the dictionaries above were checked against the `lookupOrDefault` calls of the source (22/10/2026).

## Test cases

See `tutorials/README.md`. The input files of the runs on the converged 2.5 mm mesh (series L25) are in `campagne_maillage/` (see `campagne_maillage/LISEZMOI.md`, in French); each case folder has its own `LISEZMOI.txt`. The runs L25_149pA, pB and pC (particle-scale models) need the sources of the branch `v1.3` of this repository.

## Citing

If you use this solver, please cite this archive, the accompanying article (S. Kemle Tchimoe et al., submitted to Comput. Phys. Commun.) and the original porousGasificationFoam paper: P.J. Żuk, B. Tużnik, T. Rymarz, K. Kwiatkowski, M. Dudyński, F.C.C. Galeazzo, G.C. Krieger Filho, OpenFOAM solver for thermal and chemical conversion in porous media, Comput. Phys. Commun. 278 (2022) 108407, https://doi.org/10.1016/j.cpc.2022.108407.

## Licence

GNU General Public License v3 or later (see `COPYING`), as OpenFOAM and porousGasificationFoam.
