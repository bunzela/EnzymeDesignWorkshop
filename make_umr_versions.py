"""
Build the Uni Marburg (UMR) solutions notebooks from the MPI ones.

    python make_umr_versions.py

The two cohorts do the same workshop. The MPI students run everything on an
MPCDF cluster, where the heavy tools sit in conda environments and the session
itself has a GPU. The Marburg students work on a Jupyter server without one, so
every step that needs a GPU is handed to an on-demand cloud GPU through the
helpers in workshop.py. Those are the differences, and they are listed below,
one entry per cell that changes.

Every UMR notebook also gets the SHELL line in its first code cell. The Marburg
Jupyter sets SHELL to /bin/rssh, which does not exist inside the kernel, so any
! command fails until it is pointed at bash. The cluster does not need it, so
the MPI notebooks do not carry it.

Each entry names the cell by a piece of text that occurs in exactly one cell of
the MPI notebook, then either replaces pieces of that cell, replaces it whole,
or deletes it. If a locator stops matching exactly once, the script stops, so a
UMR notebook can never quietly drift away from its MPI original.

Days 1, 3 and 9 need no GPU at all: their UMR version is a copy plus that line.
"""

import ast
import json
import sys
from pathlib import Path

# --------------------------------------------------------------------------
# helpers shared by several days
# --------------------------------------------------------------------------

RUN_BOLTZ_NOTE = (
    "`run_boltz` starts the Boltz-2 structure prediction. It takes a .yaml file "
    "as input and writes the output to the output folder."
)

# --------------------------------------------------------------------------
# Day 1 - no GPU anywhere, only the wording of where the files live
# --------------------------------------------------------------------------

DAY1 = [
    ("PyMOL runs on this computer while the file you made in 1.6", "edit", [
        ("sits on the cluster", "sits on the Jupyter server"),
    ]),
]

# --------------------------------------------------------------------------
# Day 3 - no GPU. The Marburg students run the shared environment, which already
# has PyRosetta and which they cannot write to, so the install cell is dropped.
# --------------------------------------------------------------------------

DAY3 = [
    ("## -1. Install missing packages", "delete", None),
    ("PyRosetta is not part of the cluster setup", "delete", None),
    ("importlib.util.find_spec(\"pyrosetta\")", "delete", None),
]

# --------------------------------------------------------------------------
# Day 4 - the core is PyRosetta on the CPU and needs nothing. Extra E.2 predicts
# the designs with Boltz-2, which is the one step that wants a GPU.
# --------------------------------------------------------------------------

DAY4 = [
    # the helper comes from workshop.py, as on Day 2
    ("# Initiate PyRosetta, exactly as on Day 3", "edit", [
        ("import subprocess, time, os, json, warnings\n",
         "import subprocess, time, os, json, warnings\nfrom workshop import run_boltz\n"),
    ]),
    # E.2: the cluster runs the boltz command, Marburg hands it to the cloud GPU
    ("boltz predict", "replace_whole_code", '''for k in best5:
    run_boltz(yaml=WORK / f"design_{k+1}.yaml", output_folder=WORK / f"out_design_{k+1}")
    print(f"design {k+1} predicted")'''),
]

# --------------------------------------------------------------------------
# Day 5 - LigandMPNN and Boltz-2
# --------------------------------------------------------------------------

DAY5 = [
    # imports: the helpers replace the cluster paths
    ("START_CIF = INPUT / \"Structures\" / \"ksi_holo_model_0.cif\"", "edit", [
        ("import subprocess, sys, time, os, json, warnings\n",
         "import subprocess, sys, time, os, json, warnings\nfrom workshop import run_boltz, run_mpnn\n"),
        ("""
# Where LigandMPNN lives on the cluster. One shared clone, read by everyone.
MPNN_DIR    = Path("/u/bunzela/bin/LigandMPNN")    # the folder holding run.py
MPNN_PARAMS = MPNN_DIR / "model_params"            # the trained weights

print("start structure :", START_CIF, "   exists:", START_CIF.exists())
print("LigandMPNN      :", MPNN_DIR / "run.py", "   exists:", (MPNN_DIR / "run.py").exists())
print("weights         :", MPNN_PARAMS, "   exists:", MPNN_PARAMS.is_dir())""",
         """
print("start structure :", START_CIF, "   exists:", START_CIF.exists())"""),
    ]),
    ("The two paths at the bottom point at the shared LigandMPNN clone on the cluster:", "whole",
     "Run the next cell as is. Nothing to change here."),
    # the design run
    ("MPNN_OUT    = WORK / \"mpnn_out\"", "edit", [
        ("""# run.py defaults its weights to ./model_params, which would be looked for in this
# folder rather than next to the program, so both checkpoints are named in full.
cmd = [sys.executable, str(MPNN_DIR / "run.py"), "--model_type", "ligand_mpnn",
       "--checkpoint_ligand_mpnn", str(MPNN_PARAMS / "ligandmpnn_v_32_010_25.pt"),
       "--checkpoint_path_sc",     str(MPNN_PARAMS / "ligandmpnn_sc_v_32_002_16.pt"),
       "--pdb_path", str(MPNN_PDB), "--out_folder", str(MPNN_OUT),
       "--batch_size", str(N_SEQ), "--number_of_batches", "1",
       "--temperature", str(TEMPERATURE), "--seed", "37",
       "--pack_side_chains", "1", "--number_of_packs_per_design", "1",
       "--redesigned_residues", redesign_spec]

t0  = time.time()
run = subprocess.run(cmd, capture_output=True, text=True)
print(f"finished in {time.time()-t0:.0f} s")

if run.returncode != 0:                            # the run failed, so show why
    print(run.stderr[-2000:])""",
         """run_mpnn(pdb=MPNN_PDB, output_folder=MPNN_OUT,
         batch_size=N_SEQ, temperature=TEMPERATURE,
         redesigned_residues=redesign_spec)"""),
    ]),
    # folding the designs back up with Boltz-2
    ("N_PREDICT = 10", "edit", [
        ("""    out_dir = WORK / f"out_{name}"
    out_dir.mkdir(exist_ok=True, parents=True)
    cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output "
           f"boltz predict {yaml} --use_msa_server --out_dir {out_dir} --diffusion_samples 1")

    t0 = time.time()
    subprocess.run(cmd.split(), capture_output=True, text=True)
    conf_file""",
         """    out_dir = WORK / f"out_{name}"

    t0 = time.time()
    run_boltz(yaml=yaml, output_folder=out_dir)
    conf_file"""),
    ]),
    # extra task: three temperatures
    ("# Sample the same protein at three temperatures", "edit", [
        ("""    cmd = [sys.executable, str(MPNN_DIR / "run.py"), "--model_type", "ligand_mpnn",
           "--checkpoint_ligand_mpnn", str(MPNN_PARAMS / "ligandmpnn_v_32_010_25.pt"),
           "--pdb_path", str(MPNN_PDB), "--out_folder", str(out),
           "--batch_size", "30", "--number_of_batches", "1",
           "--temperature", str(temp), "--seed", "37",
           "--redesigned_residues", redesign_spec]
    subprocess.run(cmd, capture_output=True, text=True)""",
         """    run_mpnn(pdb=MPNN_PDB, output_folder=out,
             batch_size=30, temperature=temp,
             redesigned_residues=redesign_spec)"""),
    ]),
]

# --------------------------------------------------------------------------
# Day 6 - molecular dynamics
#
# One call does minimisation, equilibration and production on the cloud GPU,
# and brings back exactly the files the later cells read: equilibration.csv,
# production.csv, system.pdb and trajectory.dcd. Section 4 onwards is
# untouched. The questions all survive; they are asked of the log rather than
# of a run the students watch.
# --------------------------------------------------------------------------

DAY6_RUN_CELL = '''EQUIL_PS = 100              # length of the equilibration in ps
PROD_NS  = 5                # length of the production run in ns
SAVE_PS  = 10               # one frame every 10 ps

run_min_md(system, integrator, modeller.topology, modeller.positions, output_folder=RUN,
           equil_ps=EQUIL_PS, prod_ns=PROD_NS, save_ps=SAVE_PS)

print((RUN / "_md_log.txt").read_text())'''

DAY6 = [
    ("from pathlib import Path\nfrom Bio.PDB import MMCIFParser, PDBIO\nfrom Bio.PDB.Atom import Atom", "edit", [
        ("import time, warnings\n", "import time, warnings\nfrom workshop import run_min_md\n"),
    ]),
    ("## 2. Minimize and equilibrate", "whole", "## 2. Minimize, equilibrate and run"),
    ("A freshly built system is not ready to move.", "edit", [
        ("- **Equilibrate** runs 100 ps with the springs on, at 300 K and 1 bar, and then switches the springs off.",
         "- **Equilibrate** runs 100 ps with the springs on, at 300 K and 1 bar, and then switches the springs off.\n\n"
         "All three need a GPU, and so does the production run of section 3, so they all happen together in one go."),
    ]),
    # build the system, but do not start a simulation here
    ("system = forcefield.createSystem(modeller.topology", "edit", [
        ("""integrator = openmm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.004*unit.picoseconds)
simulation = app.Simulation(modeller.topology, system, integrator)
simulation.context.setPositions(modeller.positions)
print("Running on:", simulation.context.getPlatform().getName())""",
         """integrator = openmm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.004*unit.picoseconds)
print("system built:", system.getNumParticles(), "particles")"""),
    ]),
    ("Check that the cell prints CUDA.", "whole",
     "`run_min_md` minimizes the system, equilibrates it and runs the production dynamics on a cloud GPU. "
     "It takes the system you just built and writes the output to the output folder: `equilibration.csv` and "
     "`production.csv` from the reporters, `system.pdb` with the atoms, `trajectory.dcd` with the frames, "
     "and `_md_log.txt` with what happened.\n\n"
     "This is the long cell of the day. Five nanoseconds take a few minutes on the card."),
    # the single run replaces the local minimisation
    ("energy_before = simulation.context.getState(getEnergy=True).getPotentialEnergy()", "replace_whole_code", DAY6_RUN_CELL),
    ("How much did minimization lower the energy?", "edit", [
        ("How much did minimization lower the energy?", "How much did minimization lower the energy? The log printed above tells you."),
    ]),
    ("### 2.2 Equilibrate", "whole", "### 2.2 How the equilibration went"),
    ("The next cell gives every atom a random velocity that matches 300 K", "whole",
     "During the equilibration every atom was given a random velocity matching 300 K, the springs were held on for 100 ps, "
     "and temperature and density were recorded every picosecond. At the end the springs were switched off. "
     "The next cells read that record back."),
    # the equilibration run itself happened on the GPU
    ("EQUIL_PS = 100                                          # length of the equilibration in ps", "delete", None),
    ("## 3. Run it", "whole", "## 3. The production run"),
    ("Everything so far was preparation.", "whole",
     "Everything before it was preparation. The production run is the part you analyze: the springs were off, "
     "and one frame was saved every 10 ps. Its own record is in `production.csv`, which holds the same five columns "
     "as the equilibration, so you can work out how fast the card ran."),
    ("# TODO: how long will the production run take?", "replace_whole_code",
     '''# TODO: how long did the production run take?
prod_time, prod_energy, prod_temperature, prod_density, prod_speed = np.loadtxt(RUN / "production.csv", delimiter=",", unpack=True)

minutes = PROD_NS / prod_speed[-1] * 24 * 60     # hint: PROD_NS / prod_speed[-1] * 24 * 60

print(f"{PROD_NS} ns at {prod_speed[-1]:.0f} ns/day take about {minutes:.0f} minutes")'''),
    ("SAVE_PS = 10                                            # one frame every 10 ps", "delete", None),
]

# --------------------------------------------------------------------------
# Day 7 - RFdiffusion3, LigandMPNN, Boltz-2
# --------------------------------------------------------------------------

DAY7 = [
    ("# Boltz-2 writes mmCIF and RFdiffusion3 wants a PDB", "edit", [
        ("import subprocess, time, os, json, gzip, shutil, warnings\n",
         "import subprocess, time, os, json, gzip, shutil, warnings\nfrom workshop import run_boltz, run_mpnn, run_rfd3\n"),
        ("""
# Where the tools live on the cluster. An instructor confirms these.
RFD3_ENV = "RFD3_env"                       # conda environment holding the rfd3 command
MPNN_ENV = "ligandmpnn"
MPNN_DIR = Path("/opt/LigandMPNN")

print("start structure:", START_PDB, "  exists:", START_PDB.exists())""",
         """
print("start structure:", START_PDB, "  exists:", START_PDB.exists())"""),
    ]),
    ("The three settings at the bottom say where RFdiffusion3", "whole", "Run this as is."),
    # generate the backbones
    ("OUT_DIR = WORK / \"rfd3_out\"", "edit", [
        ("""cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n {RFD3_ENV} --no-capture-output "
       f"rfd3 design out_dir={OUT_DIR} inputs={spec_file} "
       f"diffusion_batch_size={N_DESIGNS} n_batches=1 "
       f"skip_existing=False prevalidate_inputs=True")

t0  = time.time()
res = subprocess.run(cmd.split(), capture_output=True, text=True)
print(f"finished in {time.time()-t0:.0f} s")
if res.returncode != 0:
    print(res.stderr[-3000:])""",
         """run_rfd3(spec=spec_file, output_folder=OUT_DIR, n_designs=N_DESIGNS)"""),
    ]),
    ("One command. The settings are passed as `key=value` pairs", "whole",
     "`run_rfd3` starts RFdiffusion3. It takes the specification you just wrote as input, "
     "generates `n_designs` backbones in one batch, and writes the output to the output folder.\n\n"
     "It is quick, a minute or two for a batch of eight on a GPU, which is worth pausing on. "
     "Inventing eight folds from scratch takes less time than yesterday's thirty sequences took to fold back up. "
     "Generation is cheap; finding out whether the thing is any good is what costs."),
    # put a sequence on the chosen backbone
    ("CHOSEN = keep[0]", "edit", [
        ("""out = WORK / "mpnn_out"
cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n {MPNN_ENV} --no-capture-output "
       f"python {MPNN_DIR / 'run.py'} --model_type ligand_mpnn "
       f"--pdb_path {cif} --out_folder {out} "
       f"--batch_size 8 --number_of_batches 1 --temperature 0.1 --seed 37 "
       f"--pack_side_chains 1 --number_of_packs_per_design 1").split()
cmd += ["--fixed_residues", " ".join(f"A{i}" for i in motif_new)]

t0  = time.time()
res = subprocess.run(cmd, capture_output=True, text=True)
print(f"finished in {time.time()-t0:.0f} s")
if res.returncode != 0:
    print(res.stderr[-2000:])""",
         """out = WORK / "mpnn_out"
run_mpnn(pdb=cif, output_folder=out,
         batch_size=8, temperature=0.1,
         fixed_residues=" ".join(f"A{i}" for i in motif_new))"""),
    ]),
    # fold the sequence back up
    ("name = f\"selfconsist_{CHOSEN['name']}\"", "edit", [
        ("""out_dir = WORK / f"out_{name}"
out_dir.mkdir(exist_ok=True, parents=True)
cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output "
       f"boltz predict {yaml} --use_msa_server --out_dir {out_dir} --diffusion_samples 1")

t0 = time.time()
subprocess.run(cmd.split(), capture_output=True, text=True)
print(f"finished in {time.time()-t0:.0f} s")""",
         """out_dir = WORK / f"out_{name}"

run_boltz(yaml=yaml, output_folder=out_dir)"""),
    ]),
    # extra task: a different length range
    ("# Same theozyme, a different length range.", "edit", [
        ("""alt_out = WORK / "rfd3_out_alt"
cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n {RFD3_ENV} --no-capture-output "
       f"rfd3 design out_dir={alt_out} inputs={alt_file} "
       f"diffusion_batch_size={N_DESIGNS} n_batches=1 skip_existing=False")
subprocess.run(cmd.split(), capture_output=True, text=True)""",
         """alt_out = WORK / "rfd3_out_alt"
run_rfd3(spec=alt_file, output_folder=alt_out, n_designs=N_DESIGNS)"""),
    ]),
]

# --------------------------------------------------------------------------
# Day 8 - the toolbox for the campaign
# --------------------------------------------------------------------------

DAY8 = [
    ("BACKBONES = sorted((INPUT / \"Backbones\").glob(\"*.pdb\"))", "edit", [
        ("import subprocess, time, os, json, csv, warnings\n",
         "import subprocess, time, os, json, csv, warnings\nfrom workshop import run_boltz, run_mpnn\n"),
        ("""
# LigandMPNN, as on Day 5. An instructor confirms these.
MPNN_ENV = "ligandmpnn"
MPNN_DIR = Path("/opt/LigandMPNN")

BACKBONES""",
         """
BACKBONES"""),
    ]),
    ("It loads everything the toolbox needs", "whole",
     "Run this as is. It loads everything the toolbox needs, which is Rosetta in this kernel and "
     "LigandMPNN and Boltz-2 as separate programs, and it creates the empty log that section 4 fills.\n\n"
     "Nothing here fixes the catalytic positions, because those depend on the backbone and section 1 works them out."),
    ("TAG    = \"mpnn_1\"", "edit", [
        ("""cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n {MPNN_ENV} --no-capture-output "
       f"python {MPNN_DIR / 'run.py'} --model_type ligand_mpnn "
       f"--pdb_path {SOURCE} --out_folder {out} "
       f"--batch_size {N_SEQ} --number_of_batches 1 "
       f"--temperature {TEMP} --seed 37 "
       f"--pack_side_chains 1 --number_of_packs_per_design 1").split()
cmd += ["--redesigned_residues", " ".join(f"{chain}{i}" for i in openp)]

t0  = time.time()
res = subprocess.run(cmd, capture_output=True, text=True)
print(f"finished in {time.time()-t0:.0f} s")
if res.returncode != 0:
    print(res.stderr[-2000:])""",
         """run_mpnn(pdb=SOURCE, output_folder=out,
         batch_size=N_SEQ, temperature=TEMP,
         redesigned_residues=" ".join(f"{chain}{i}" for i in openp))"""),
    ]),
    ("PREDICT = \"mpnn_1\"", "edit", [
        ("""out_dir = WORK / f"out_{name}"
out_dir.mkdir(exist_ok=True, parents=True)
cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output "
       f"boltz predict {yaml} --use_msa_server --out_dir {out_dir} --diffusion_samples 1")

t0 = time.time()
subprocess.run(cmd.split(), capture_output=True, text=True)
print(f"finished in {time.time()-t0:.0f} s")""",
         """out_dir = WORK / f"out_{name}"

run_boltz(yaml=yaml, output_folder=out_dir)"""),
    ]),
    ("We need the GPUs this evening for your designs.", "edit", [
        ("We need the GPUs this evening for your designs.", "We need the GPU time this evening for your designs."),
    ]),
]

BUILDS = [
    ("Day1_Introduction_to_Python_and_PyMOL", DAY1),
    ("Day3_Physics_based_structure_analysis", DAY3),
    ("Day4_Physics_based_sequence_design", DAY4),
    ("Day5_Deep_learning_sequence_design", DAY5),
    ("Day6_Enzyme_dynamics", DAY6),
    ("Day7_De_novo_backbone_design", DAY7),
    ("Day8_Campaign_initial_design", DAY8),
    ("Day9_Campaign_analysis", []),
]


SHELL_LINE = 'os.environ["SHELL"] = "/bin/bash"'


def add_shell_line(cell):
    """Point SHELL at bash, in the style the cell already uses."""
    lines = "".join(cell["source"]).splitlines()
    if any(SHELL_LINE in l for l in lines):
        sys.exit("the MPI notebook already sets SHELL; it should not")
    mpl = next((n for n, l in enumerate(lines) if 'os.environ["MPLBACKEND"]' in l), None)
    if mpl is not None:                       # sits with the other environment lines
        lines.insert(mpl, SHELL_LINE)
    else:                                     # no os yet: import it, as Day 1 does
        block = lines[:next((n for n, l in enumerate(lines) if not l.strip()), len(lines))]
        last_import = max(n for n, l in enumerate(block)
                          if l.startswith(("import ", "from ")))
        lines[last_import + 1:last_import + 1] = ["import os", SHELL_LINE]
    cell["source"] = ("\n".join(lines)).splitlines(keepends=True)


def build(stem, ops):
    src = f"{stem}_MPI_solutions.ipynb"
    dst = f"{stem}_UMR_solutions.ipynb"
    raw = Path(src).read_text()
    nb = json.loads(raw)
    for locator, kind, payload in ops:
        hits = [c for c in nb["cells"] if locator in "".join(c["source"])]
        if len(hits) != 1:
            sys.exit(f"{src}: {len(hits)} cells contain {locator!r}, expected exactly 1")
        cell = hits[0]
        if kind == "delete":
            nb["cells"].remove(cell)
            continue
        if kind == "whole":
            s = payload
        elif kind == "replace_whole_code":
            s = payload
        else:
            s = "".join(cell["source"])
            for old, new in payload:
                if s.count(old) != 1:
                    sys.exit(f"{src}: in the cell with {locator!r}, the text to replace is not there exactly once")
                s = s.replace(old, new)
        if cell["cell_type"] == "code":
            ast.parse(s)
        cell["source"] = s.splitlines(keepends=True)
    add_shell_line(next(c for c in nb["cells"] if c["cell_type"] == "code"))
    # the UMR notebooks must not keep any cluster-only machinery
    for c in nb["cells"]:
        if c["cell_type"] != "code":
            continue
        s = "".join(c["source"])
        for bad in ("CONDA_EXE", "MPNN_ENV", "MPNN_DIR", "RFD3_ENV", "/opt/"):
            if bad in s:
                sys.exit(f"{dst}: {bad} is still in a code cell:\n{s[:300]}")
    Path(dst).write_text(json.dumps(nb, indent=1, ensure_ascii=False) + ("\n" if raw.endswith("\n") else ""))
    print(f"{dst}: {len(ops)} cells changed")


if __name__ == "__main__":
    for stem, ops in BUILDS:
        build(stem, ops)
