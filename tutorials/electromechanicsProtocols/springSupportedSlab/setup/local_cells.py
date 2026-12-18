"""Generate paired Guccione slab cases with a common local T-World stimulus."""

import argparse
import shutil
from pathlib import Path

SLAB = Path(__file__).resolve().parents[1]
HEART = SLAB.parents[1] / "idealizedHeart/electroMechHeart/eikonal"


def prepare(target, feedback, batched):
    target.mkdir(parents=True)
    for folder in ("0/solid", "constant", "system"):
        shutil.copytree(
            SLAB / folder,
            target / folder,
            ignore=shutil.ignore_patterns("polyMesh", "*.withDefaultValues"),
        )
    shutil.copy2(SLAB / "Allrun", target)
    (target / "0/electro").mkdir()
    for path in (
        "0/electro/activationTime",
        "system/electro/fvSchemes",
        "system/electro/fvSolution",
    ):
        shutil.copy2(HEART / path, target / path)

    def edit(path, old, new):
        f = target / path
        s = f.read_text()
        if old not in s:
            raise ValueError(f"Cannot locate {old!r} in {f}")
        f.write_text(s.replace(old, new))

    edit("system/blockMeshDict", "(40 6 14)", "(20 3 7)")
    edit("system/caseParameters", "1e-05;", "5e-05;")
    edit("system/controlDict", "writePrecision  6;", "writePrecision  12;")
    f = target / "system/controlDict"
    s = f.read_text()
    f.write_text(s[: s.index("    CaiProbes")] + s[s.index("    Vmprobes") :])
    for name, fields in [("Taprobes", "Ta F"), ("Vmprobes", "activationTime localCai")]:
        f = target / "system" / name
        s = f.read_text().split("writeControl")[0]
        f.write_text(
            s
            + f"""writeControl    timeStep;
writeInterval   5;
fields ({fields});
probeLocations
(
    (0.0005 0.0015 0.0035)
    (0.0105 0.0015 0.0035)
    (0.0195 0.0015 0.0035)
);
"""
        )
    f = target / "constant/electro/myocardiumProperties"
    s = f.read_text().replace("monodomain;", "eikonal;")
    f.write_text(s.split("solutionAlgorithm")[0] + """
c0 [0 0 -0.5 0 0 0 0] 29.7;
eikonalAdvectionDiffusionApproach true;
stimulusLocationMin (0 0 0);
stimulusLocationMax (1.5e-3 3e-3 7e-3);
""")
    # Local cells start from explicitly matched endocardial states.
    tension = target / "constant/activeTensionProperties"
    if batched:
        edit("constant/activeTensionProperties", "LandNiedererTWorld;",
             "LandNiedererTWorldBatched;")
    with tension.open("a") as out:
        out.write("""
troponinFeedback """ + ("yes" if feedback else "no") + """;
initialStates
{
    Ca_TRPN 0.0319778784167468;
    TmBlocked 0.992378492940848;
    XW 0.00285370717430549;
    XS 0.00191507884532543;
}
""")
    f = target / "constant/electro/ionicProperties"
    f.write_text(f.read_text().split("ionicModel", 1)[0] + f"""
ionicModel {"TWorldcompactBatched" if batched else "TWorld"};
tissue endocardialCells;
sex neutral;
singleCellStimulus
{{
    stim_start 0; stim_duration 1; stim_amplitude 60;
    stim_period_S1 1000; nstim1 1; stim_period_S2 0; nstim2 0;
}}
ODESolver {{ solver RKF45; absTol 1e-8; relTol 1e-6; }}
""")
    with (target / "constant/electroMechanicalProperties").open("a") as out:
        out.write(f"""
activeTensionSignal localCells;
localCells
{{
    batchSize {8 if batched else 1};
}}
""")
    f = target / "constant/solid/mechanicalProperties"
    s = f.read_text()
    f.write_text(
        s[: s.index("            type            neoHookeanElastic")]
        + """            type            GuccioneElastic;
            k               k [1 -1 -2 0 0 0 0] 2000;
            cf              8;
            ct              2;
            cfs             4;
            uniformFibreField no;
            bulkModulus     bulkModulus [1 -1 -2 0 0 0 0] 5e5;
"""
        + s[s.index("        }\n    }") :]
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    for backend in ("scalar", "batched"):
        for mode in ("off", "on"):
            prepare(args.destination / backend / mode, mode == "on", backend == "batched")
