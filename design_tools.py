"""The Day 8 toolbox: one function per tool, each one setting its own tool up.

Every tool is called the same way:

    run_something(input_file, output_folder)

``input_file`` is the structure to work on. ``output_folder`` is a new folder
inside ``WORK``, and its name is the tag the results are recorded under, which
is how the table in the notebook and the whole of Day 9 find them again.

Each tool returns the file it made, so the output of one is the input of the
next. Nothing is imported or started until you call a tool, so importing this
module is cheap and the tools cannot interfere with each other.
"""
from pathlib import Path
import csv

INPUT = Path("Input_Files")
WORK  = Path("Day8_Campaign_initial_design")
WORK.mkdir(exist_ok=True)

TRAJECTORIES = WORK / "trajectories"    # run_openmm writes one file per run here, for Day 9
TRAJECTORIES.mkdir(exist_ok=True)

BACKBONES = sorted((INPUT / "Backbones").glob("*.pdb"))
MOTIF = {}      # file name -> the catalytic positions in that file
log   = {}      # tag -> everything the tools recorded about that design


def motif_of(input_file):
    """The catalytic positions of a structure, inherited from whatever it was made from."""
    name = Path(input_file).name
    if name not in MOTIF:
        raise KeyError(f"no motif known for {name}. Run show_backbones() first, "
                       f"or say which positions to hold with catalytic=[...]")
    return MOTIF[name]


def show_backbones():
    """Print what is in each backbone you were given, and work out its motif."""
    from Bio.PDB import PDBParser

    for bb in BACKBONES:
        model   = PDBParser(QUIET=True).get_structure("bb", bb)[0]
        protein = [r for r in model.get_residues() if r.id[0] == " "]
        hetero  = [r for r in model.get_residues() if r.id[0] != " "]
        MOTIF[bb.name] = [r.id[1] for r in protein if r.get_resname() != "GLY"]

        print(f"{bb.name}")
        print(f"  {len(protein)} residues, other molecules present: {[r.get_resname() for r in hetero]}")
        print(f"  motif at {MOTIF[bb.name]}, which is "
              f"{[r.get_resname() for r in protein if r.id[1] in MOTIF[bb.name]]}")
        if not MOTIF[bb.name]:
            print("  NO MOTIF FOUND, every residue is glycine. Ask an instructor before designing.")


def show_log():
    """Print every design you have made so far, and what each tool said about it."""
    cols = ["tag", "source", "method", "mpnn_confidence", "rosetta_score", "binding_energy",
            "plddt", "iptm", "ptm"]

    print(f"{len(log)} designs so far\n")
    print("  ".join(f"{c:>15}" for c in cols))
    for entry in log.values():
        print("  ".join(f"{str(entry.get(c, '')):>15}" for c in cols))


def hand_over(tags, structures, note):
    """Collect the designs you want simulated, with a table of everything you made."""
    hand = WORK / "handover"
    hand.mkdir(exist_ok=True)

    for tag, pdb in zip(tags, structures):
        target = hand / f"{tag}.pdb"
        target.write_bytes(Path(pdb).read_bytes())
        print("copied", target.name)

    cols = ["tag", "source", "method", "simulated", "sequence", "mpnn_confidence",
            "rosetta_score", "binding_energy", "plddt", "iptm", "ptm"]
    with open(hand / "designs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols + ["handed_over"], extrasaction="ignore")
        w.writeheader()
        for entry in log.values():
            w.writerow({**entry, "handed_over": entry["tag"] in tags})

    (hand / "note.txt").write_text(note)

    print(f"\n{len(log)} designs listed in {hand / 'designs.csv'}")
    print(f"{len(tags)} structures handed over")
    print(f"\nDownload the whole {hand.name} folder and send it where the instructors asked.")


def run_rfdiffusion3(input_file, output_folder, length="120-160", n_backbones=8):
    """Build backbones around the KSI theozyme. Returns the best one of the batch."""
    import subprocess, time, os, json, gzip, shutil
    from Bio.PDB import MMCIFParser, PDBParser, PDBIO

    CONDA    = os.environ.get("CONDA_EXE", "conda")
    RFD3_ENV = "rfd3"                              # conda environment holding the rfd3 command
    THEOZYME = {"A16": "OH,CZ,CE1,CE2,CD1,CD2,CG,CB",      # held from CB out, as on Day 7
                "A40": "OD1,OD2,CG,CB", "A103": "OD1,OD2,CG,CB"}

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    tag = out.name

    # RFdiffusion3 wants a PDB, and reads the paths inside the spec relative to the
    # folder the spec sits in, so this one has to be absolute
    parser = MMCIFParser(QUIET=True) if str(input_file).endswith(".cif") else PDBParser(QUIET=True)
    io = PDBIO(); io.set_structure(parser.get_structure("theozyme", input_file))
    theozyme_pdb = out / "theozyme.pdb"; io.save(str(theozyme_pdb))

    spec = {tag: {"input": str(theozyme_pdb.resolve()), "ligand": "EQU",
                  "unindex": ",".join(THEOZYME), "length": length,
                  "select_fixed_atoms": {**THEOZYME, "EQU": "ALL"},   # ALL pins the ligand; "" would unfix it
                  "select_buried":  {"EQU": "O1"},
                  "select_exposed": {"EQU": "O26"}}}
    spec_file = out / "spec.json"
    spec_file.write_text(json.dumps(spec, indent=4))

    cmd = (f"{CONDA} run -n {RFD3_ENV} --no-capture-output rfd3 design "
           f"out_dir={out / 'rfd3'} inputs={spec_file} diffusion_batch_size={n_backbones} "
           f"n_batches=1 skip_existing=False prevalidate_inputs=True")

    t0  = time.time()
    run = subprocess.run(cmd.split(), capture_output=True, text=True)
    print(f"finished in {time.time()-t0:.0f} s")

    if run.returncode != 0:
        print(run.stderr[-2000:])
        return None

    # ---- keep the backbone that reproduced the theozyme best ----
    best = None
    for cif in sorted((out / "rfd3").rglob("*.cif.gz")):
        report = json.loads(Path(str(cif).replace(".cif.gz", ".json")).read_text())
        rmsd   = report["metrics"].get("insertion_rmsd", 99)    # missing counts as bad
        breaks = report["metrics"].get("n_chainbreaks", 99)
        print(f"  {cif.name}  insertion {rmsd:.2f}, breaks {breaks}")
        if breaks == 0 and (best is None or rmsd < best[0]):
            best = (rmsd, cif, report["diffused_index_map"])

    if best is None:
        print("no usable backbone in this batch, run it again")
        return None

    rmsd, cif, index_map = best
    unzipped = out / f"{tag}.cif"
    with gzip.open(cif, "rb") as f_in, open(unzipped, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)

    # convert to PDB, as on Day 7, so every other tool can read it
    structure = MMCIFParser(QUIET=True).get_structure("bb", unzipped)
    for chain, letter in zip(structure[0], "ABCDEFGH"):     # PDB chain names are a single letter
        chain.id = letter
    backbone = out / f"{tag}.pdb"
    io = PDBIO(); io.set_structure(structure); io.save(str(backbone))

    motif = sorted(int("".join(c for c in str(p) if c.isdigit()))   # "A57" or 57, either way
                   for p in index_map.values())
    BACKBONES.append(backbone)
    MOTIF[backbone.name] = motif
    log.setdefault(tag, {"tag": tag}).update(
        {"source": Path(input_file).name, "method": f"RFdiffusion3 length {length}",
         "insertion_rmsd": round(rmsd, 2)})

    print(f"\nkept {backbone.name}, insertion {rmsd:.2f}, motif at {motif}")
    return backbone


def run_ligandmpnn(input_file, output_folder, n_sequences=8, temperature=0.1, catalytic=None):
    """Design sequences onto a backbone. Returns the packed structure of the most confident one."""
    import subprocess, sys, time
    from Bio.PDB import PDBParser

    MPNN_DIR    = Path("/u/bunzela/bin/LigandMPNN")     # the folder holding run.py, as on Day 5
    MPNN_PARAMS = MPNN_DIR / "model_params"             # the trained weights

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    tag = out.name
    catalytic = motif_of(input_file) if catalytic is None else catalytic

    model = PDBParser(QUIET=True).get_structure("s", input_file)[0]
    prot  = [r for r in model.get_residues() if r.id[0] == " "]
    chain = prot[0].get_parent().id
    open_positions = [r.id[1] for r in prot if r.id[1] not in catalytic]

    # both checkpoints are named in full, for the reason given on Day 5
    cmd = [sys.executable, str(MPNN_DIR / "run.py"), "--model_type", "ligand_mpnn",
           "--checkpoint_ligand_mpnn", str(MPNN_PARAMS / "ligandmpnn_v_32_010_25.pt"),
           "--checkpoint_path_sc",     str(MPNN_PARAMS / "ligandmpnn_sc_v_32_002_16.pt"),
           "--pdb_path", str(input_file), "--out_folder", str(out),
           "--batch_size", str(n_sequences), "--number_of_batches", "1",
           "--temperature", str(temperature), "--seed", "37",
           "--pack_side_chains", "1", "--number_of_packs_per_design", "1",
           "--redesigned_residues", " ".join(f"{chain}{i}" for i in open_positions)]

    t0  = time.time()
    run = subprocess.run(cmd, capture_output=True, text=True)
    print(f"finished in {time.time()-t0:.0f} s")

    if run.returncode != 0:
        print(run.stderr[-2000:])
        return None

    # ---- keep the most confident sequence ----
    designs = []
    for block in (out / "seqs" / f"{Path(input_file).stem}.fa").read_text().split(">")[1:]:
        head, body = block.split("\n", 1)
        fields = dict(p.split("=", 1) for p in head.split(", ") if "=" in p)
        if "id" in fields:                      # the input sequence has no id, skip it
            designs.append((float(fields["overall_confidence"]), fields["id"], "".join(body.split())))

    conf, number, seq = max(designs)
    packed = sorted((out / "packed").glob(f"*_{number}_*.pdb"))
    structure = packed[0] if packed else None

    if structure:
        MOTIF[structure.name] = catalytic       # same numbering, so the motif carries over
    log.setdefault(tag, {"tag": tag}).update(
        {"source": Path(input_file).name, "method": f"LigandMPNN T={temperature}",
         "sequence": seq, "mpnn_confidence": round(conf, 4)})

    print(f"{len(designs)} sequences, best confidence {conf:.3f}")
    print(f"packed structure {structure}")
    return structure


def run_fastdesign(input_file, output_folder, cycles=1, catalytic=None):
    """Design a sequence with Rosetta FastDesign. Returns the designed structure."""
    import time
    import pyrosetta
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.core.select.residue_selector import ResidueIndexSelector, OrResidueSelector
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        OperateOnResidueSubset, PreventRepackingRLT, IncludeCurrent)
    from pyrosetta.rosetta.protocols.denovo_design.movers import FastDesign

    # Rosetta starts here rather than once for the whole notebook, as on Days 3 and 4
    pyrosetta.init(f"-extra_res_fa {INPUT / 'Parameters' / 'EQU.params'} "
                   f"{INPUT / 'Parameters' / 'ASH.params'} "
                   "-ex1 -ex2aro -use_input_sc -gen_potential -mute all")
    scorefxn = pyrosetta.create_score_function("ref2015")
    movemap  = MoveMap(); movemap.set_bb(True); movemap.set_chi(True); movemap.set_jump(True)

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    tag = out.name
    catalytic = motif_of(input_file) if catalytic is None else catalytic

    pose = pyrosetta.pose_from_pdb(str(input_file))
    LIG  = pose.total_residue()                 # the ligand is the last residue
    fixed = OrResidueSelector(ResidueIndexSelector(",".join(map(str, catalytic))),
                              ResidueIndexSelector(str(LIG)))

    tf = TaskFactory()
    tf.push_back(IncludeCurrent())
    tf.push_back(OperateOnResidueSubset(PreventRepackingRLT(), fixed))
    # everything that is not the motif or the ligand is open to design

    fd = FastDesign(scorefxn, cycles)
    fd.set_task_factory(tf)
    fd.set_movemap(movemap)

    t0 = time.time()
    fd.apply(pose)
    print(f"finished in {time.time()-t0:.0f} s")

    designed = out / f"{tag}.pdb"
    pose.dump_pdb(str(designed))
    binding = scorefxn(pose) - scorefxn(pose.split_by_chain(1)) - scorefxn(pose.split_by_chain(2))

    MOTIF[designed.name] = catalytic            # same numbering, so the motif carries over
    log.setdefault(tag, {"tag": tag}).update(
        {"source": Path(input_file).name, "method": f"Rosetta FastDesign x{cycles}",
         "sequence": pose.sequence()[:LIG-1], "rosetta_score": round(scorefxn(pose), 1),
         "binding_energy": round(binding, 1)})

    print(f"score {scorefxn(pose):.1f} REU, binding {binding:.1f} REU, written to {designed}")
    return designed


def run_fastrelax(input_file, output_folder, cycles=1):
    """Settle a structure into the Rosetta force field without changing its sequence."""
    import time
    import pyrosetta
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.protocols.relax import FastRelax

    pyrosetta.init(f"-extra_res_fa {INPUT / 'Parameters' / 'EQU.params'} "
                   f"{INPUT / 'Parameters' / 'ASH.params'} "
                   "-ex1 -ex2aro -use_input_sc -gen_potential -mute all")
    scorefxn = pyrosetta.create_score_function("ref2015")
    movemap  = MoveMap(); movemap.set_bb(True); movemap.set_chi(True); movemap.set_jump(True)

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    tag = out.name

    def energies(p):
        return scorefxn(p), scorefxn(p) - scorefxn(p.split_by_chain(1)) - scorefxn(p.split_by_chain(2))

    pose = pyrosetta.pose_from_pdb(str(input_file))
    before_total, before_binding = energies(pose)

    relax = FastRelax(scorefxn, cycles)
    relax.set_movemap(movemap)

    t0 = time.time()
    relax.apply(pose)
    print(f"finished in {time.time()-t0:.0f} s")

    after_total, after_binding = energies(pose)
    relaxed = out / f"{tag}.pdb"
    pose.dump_pdb(str(relaxed))

    if Path(input_file).name in MOTIF:          # relax changes no numbering
        MOTIF[relaxed.name] = MOTIF[Path(input_file).name]
    log.setdefault(tag, {"tag": tag}).update(
        {"source": Path(input_file).name, "method": f"Rosetta FastRelax x{cycles}",
         "rosetta_score": round(after_total, 1), "binding_energy": round(after_binding, 1)})

    print(f"  total   {before_total:9.1f} -> {after_total:9.1f} REU")
    print(f"  binding {before_binding:9.1f} -> {after_binding:9.1f} REU")
    print(f"  written to {relaxed}")
    return relaxed


def run_boltz2(input_file, output_folder, diffusion_samples=1):
    """Fold the sequence of a structure back up with Boltz-2. Returns the predicted structure."""
    import subprocess, time, os, json
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.SeqUtils import seq1

    CONDA     = os.environ.get("CONDA_EXE", "conda")
    BOLTZ_ENV = "boltz"

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    tag = out.name

    # read the sequence out of the structure, longest chain, protein residues only
    parser = MMCIFParser(QUIET=True) if str(input_file).endswith(".cif") else PDBParser(QUIET=True)
    chain  = max(parser.get_structure("s", input_file)[0], key=len)
    sequence = "".join(seq1(r.get_resname()) for r in chain if r.id[0] == " ")

    name = f"pred_{tag}"
    yaml = out / f"{name}.yaml"
    yaml.write_text(f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {sequence}
  - ligand:
      id: X
      ccd: EQU
""")

    cmd = (f"{CONDA} run -n {BOLTZ_ENV} --no-capture-output boltz predict {yaml} "
           f"--out_dir {out} --use_msa_server --diffusion_samples {diffusion_samples} --no_kernels")

    t0 = time.time()
    subprocess.run(cmd.split())
    print(f"finished in {time.time()-t0:.0f} s")

    prediction = out / f"boltz_results_{name}" / "predictions" / name
    conf = json.loads((prediction / f"confidence_{name}_model_0.json").read_text())

    log.setdefault(tag, {"tag": tag}).update(
        {"plddt": round(conf["complex_plddt"], 3),
         "iptm":  round(conf["iptm"], 3),
         "ptm":   round(conf["ptm"], 3)})

    print(f"pLDDT {conf['complex_plddt']:.3f}   ipTM {conf['iptm']:.3f}   pTM {conf['ptm']:.3f}")
    return prediction / f"{name}_model_0.cif"


def run_openmm(input_file, output_folder, ash_residue=None, prod_ns=5, heat_ps=100, save_ps=10):
    """Simulate a design in water, as on Day 6. Returns the water-free trajectory."""
    import time
    import numpy as np
    import openmm
    import openmm.app as app
    from openmm import unit
    import mdtraj as mdt
    from Bio.PDB import MMCIFParser, PDBParser, PDBIO
    from Bio.PDB.Atom import Atom

    # the force field, as on Day 6
    PARAMS = INPUT / "Parameters"
    app.Topology.loadBondDefinitions(str(PARAMS / "EQU_residue.xml"))
    app.Modeller.loadHydrogenDefinitions(str(PARAMS / "EQU_residue.xml"))
    forcefield = app.ForceField("amber14-all.xml", "amber14/tip3p.xml", str(PARAMS / "EQU.xml"))

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    tag = out.name

    # ---- build the model, as in Day 6 section 1 ----
    parser = MMCIFParser(QUIET=True) if str(input_file).endswith(".cif") else PDBParser(QUIET=True)
    structure = parser.get_structure(tag, input_file)
    chain = max(structure[0], key=len)                  # the protein chain, not the ligand

    last = list(chain)[-1]                              # OXT, which Boltz-2 leaves off
    if not last.has_id("OXT"):
        C, O, CA = last["C"].coord, last["O"].coord, last["CA"].coord
        direction = (C - CA) / np.linalg.norm(C - CA) + (C - O) / np.linalg.norm(C - O)
        last.add(Atom("OXT", C + 1.25 * direction / np.linalg.norm(direction), 0.0, 1.0, " ", " OXT", 0, "O"))

    io = PDBIO(); io.set_structure(structure); io.save(str(out / "start.pdb"))

    pdb = app.PDBFile(str(out / "start.pdb"))
    modeller = app.Modeller(pdb.topology, pdb.positions)

    variants = [None] * modeller.topology.getNumResidues()
    if ash_residue:
        variants[ash_residue - 1] = "ASH"               # Python counts from 0
    modeller.addHydrogens(forcefield, pH=7.0, variants=variants)
    modeller.addSolvent(forcefield, model="tip3p", padding=1.0*unit.nanometer, ionicStrength=0.15*unit.molar)
    app.PDBFile.writeFile(modeller.topology, modeller.positions, str(out / "solvated.pdb"))
    print(f"{modeller.topology.getNumAtoms()} atoms in the box")

    # ---- minimize, heat and run, as in Day 6 section 2 ----
    system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.PME,
                                     nonbondedCutoff=1.0*unit.nanometer,
                                     constraints=app.HBonds, hydrogenMass=1.5*unit.amu)
    system.addForce(openmm.MonteCarloBarostat(1*unit.bar, 300*unit.kelvin))

    integrator = openmm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.004*unit.picoseconds)
    simulation = app.Simulation(modeller.topology, system, integrator)
    simulation.context.setPositions(modeller.positions)
    print("Running on:", simulation.context.getPlatform().getName())

    simulation.minimizeEnergy()

    simulation.context.setVelocitiesToTemperature(10*unit.kelvin)
    simulation.reporters.append(app.StateDataReporter(str(out / "heating.csv"), 250, time=True,
                                potentialEnergy=True, temperature=True, density=True, speed=True))
    t0 = time.time()
    simulation.step(int(heat_ps / 0.004))               # 4 fs per step
    print(f"heating finished in {time.time()-t0:.0f} s")
    simulation.reporters.clear()

    state = simulation.context.getState(getPositions=True)
    app.PDBFile.writeFile(simulation.topology, state.getPositions(), str(out / "system.pdb"))

    every = int(save_ps / 0.004)
    simulation.reporters.append(app.DCDReporter(str(out / "trajectory.dcd"), every))
    simulation.reporters.append(app.StateDataReporter(str(out / "production.csv"), every, time=True,
                                potentialEnergy=True, temperature=True, density=True, speed=True))
    t0 = time.time()
    simulation.step(int(prod_ns * 1000 / 0.004))
    print(f"production finished in {(time.time()-t0)/60:.0f} min")
    simulation.reporters.clear()

    # one water-free file holding every frame, which Day 9 and PyMOL both open directly
    frames = mdt.load(str(out / "trajectory.dcd"), top=str(out / "system.pdb"))
    trajectory = TRAJECTORIES / f"{tag}.pdb"
    frames.atom_slice(frames.topology.select("protein or resname EQU")).save_pdb(str(trajectory))

    log.setdefault(tag, {"tag": tag}).update({"simulated": f"OpenMM {prod_ns} ns"})
    print(f"trajectory in {trajectory}, ready for Day 9")
    return trajectory
