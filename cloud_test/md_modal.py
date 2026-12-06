"""
md_modal.py -- run the OpenMM dynamics on an on-demand cloud GPU.

Deploy once:

    modal deploy md_modal.py

The system is built where the notebook runs: adding OXT, the ASH variant on
Asp103, solvation, the restraint force. None of that needs a GPU and all of it
is the point of Day 6, so it stays in the notebook. What comes here is only the
part that needs the card -- minimisation, equilibration and production.

The System and Integrator arrive as OpenMM XML, which is portable, rather than
as a checkpoint, which is tied to the machine that wrote it.
"""

import modal

# The openmm wheel on PyPI registers only the Reference and CPU platforms --
# it ships no CUDA plugin at all, so a pip install can never use the GPU.
# conda-forge's build is the one that carries it.
image = (
    modal.Image.micromamba(python_version="3.11")
    .micromamba_install(
        "openmm", "cuda-version=12.6",
        channels=["conda-forge"],
    )
)

app = modal.App("enzyme-workshop-md")


@app.function(
    image=image,
    gpu="A100",          # 5 ns of a solvated system; A10G works but roughly doubles the wait
    timeout=7200,
    scaledown_window=60,
)
def simulate(
    system_xml: str,
    integrator_xml: str,
    topology_pdb: bytes,
    equil_ps: int = 100,
    prod_ns: float = 5.0,
    save_ps: int = 10,
    minimise: bool = True,
) -> dict[str, bytes]:
    """
    Minimise, equilibrate, then run production. Returns every file written.

    Minimisation happens here because on a GPU it takes seconds, where the
    same thing on the notebook's CPU takes minutes. The energy trace comes
    back in _md_log.txt.

    system_xml      the System the notebook built, serialised
    integrator_xml  the Integrator it built, serialised
    topology_pdb    topology and starting positions
    equil_ps        equilibration length, picoseconds
    prod_ns         production length, nanoseconds
    save_ps         one frame every this many picoseconds
    minimise        minimise here first; False if the caller already did
    """
    import tempfile
    import time
    from pathlib import Path

    import openmm
    import openmm.app as app_mm
    from openmm import unit

    work = Path(tempfile.mkdtemp())
    (work / "topology.pdb").write_bytes(topology_pdb)
    pdb = app_mm.PDBFile(str(work / "topology.pdb"))

    system = openmm.XmlSerializer.deserialize(system_xml)
    integrator = openmm.XmlSerializer.deserialize(integrator_xml)

    names = [openmm.Platform.getPlatform(i).getName()
             for i in range(openmm.Platform.getNumPlatforms())]
    if "CUDA" not in names:
        # Falling back to CPU would run for hours and look like a hang, so say
        # what happened instead.
        raise RuntimeError(
            f"No CUDA platform in this image; only {names}. "
            "openmm must come from conda-forge, not pip."
        )

    simulation = app_mm.Simulation(
        pdb.topology, system, integrator,
        openmm.Platform.getPlatformByName("CUDA"),
    )
    simulation.context.setPositions(pdb.positions)

    log = [f"platform: {simulation.context.getPlatform().getName()}"]

    # Minimise here: on the GPU this is seconds, against minutes on a CPU.
    # The trace comes back in _md_log.txt so the notebook can still show the
    # energy coming down, just after the fact rather than live.
    class _Trace(openmm.MinimizationReporter):
        def __init__(self):
            super().__init__()      # without this the reporter is never called
            self.t0 = time.time()

        def report(self, iteration, x, grad, args):
            if iteration % 100 == 0:
                log.append(f"  minimise {iteration:5d}  "
                           f"{args['system energy']:14.1f} kJ/mol  "
                           f"{time.time() - self.t0:5.1f} s")
            return False

    if minimise:
        before = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        t0 = time.time()
        simulation.minimizeEnergy(reporter=_Trace())
        after = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        log.append(f"minimisation: {before} -> {after} in {time.time() - t0:.0f} s")
    else:
        log.append("minimisation skipped; positions arrived minimised")

    dt_ps = integrator.getStepSize().value_in_unit(unit.picoseconds)

    # --- equilibration, with the restraint the notebook put in the System ---
    simulation.context.setVelocitiesToTemperature(300 * unit.kelvin)
    simulation.reporters.append(
        app_mm.StateDataReporter(str(work / "equilibration.csv"), 250, time=True,
                                 potentialEnergy=True, temperature=True,
                                 density=True, speed=True)
    )
    t0 = time.time()
    simulation.step(int(equil_ps / dt_ps))
    log.append(f"equilibration: {equil_ps} ps in {time.time() - t0:.0f} s")

    # Springs off. k is a global parameter of the restraint force, so this
    # releases it without rebuilding the System.
    try:
        simulation.context.setParameter("k", 0)
        log.append("restraints released (k = 0)")
    except Exception:
        log.append("no restraint parameter 'k' found; nothing to release")
    simulation.reporters.clear()

    # --- production ---
    state = simulation.context.getState(getPositions=True)
    app_mm.PDBFile.writeFile(simulation.topology, state.getPositions(),
                             str(work / "system.pdb"))

    every = max(1, int(save_ps / dt_ps))
    simulation.reporters.append(app_mm.DCDReporter(str(work / "trajectory.dcd"), every))
    simulation.reporters.append(
        app_mm.StateDataReporter(str(work / "production.csv"), every, time=True,
                                 potentialEnergy=True, temperature=True,
                                 density=True, speed=True)
    )
    t0 = time.time()
    simulation.step(int(prod_ns * 1000 / dt_ps))
    log.append(f"production: {prod_ns} ns in {(time.time() - t0) / 60:.1f} min")
    simulation.reporters.clear()

    results = {f.name: f.read_bytes() for f in sorted(work.glob("*"))
               if f.is_file() and f.name != "topology.pdb"}
    results["_md_log.txt"] = "\n".join(log).encode()
    return results
