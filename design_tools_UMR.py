"""The Day 8 toolbox for Marburg: one function per tool, and one table that remembers everything.

Every tool is called the same way:

    run_something(input_file, output_folder)

``input_file`` is the structure to work on (its path, or its ``index`` in DESIGNS),
``output_folder`` a new folder to write into. Each tool prints what it measured,
adds its results to the table ``DESIGNS`` and returns the file it made.

DESIGNS has one row per structure a tool produced. A structure that goes through
several tools gets one row per tool, and ``parent_index`` says which row it came
from, so the table is the family tree of everything you made. It is saved to
``designs.csv`` after every run, so a restart of the kernel loses nothing.

Nothing heavy is imported or started until you call a tool.
"""
import os
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd

INPUT = Path("Input_Files")                         # parameter files
WORK  = Path("Day8_Campaign_initial_design")
WORK.mkdir(exist_ok=True)
DAY7  = Path("Day7_De_novo_backbone_design") / "rfd3_out"   # what you made yesterday
DESIGNS_FILE = WORK / "designs.csv"

# ---------------------------------------------------------------- the table

TEXT  = ["tool", "file", "sequence", "motif", "settings", "timestamp", "notes"]
FLOAT = ["time_s", "insertion_rmsd", "n_chainbreaks", "ligand_clashes", "non_loop_fraction",
         "mpnn_confidence", "total_score", "binding", "plddt", "ptm", "iptm",
         "ca_rmsd_to_parent", "d_tyr_O1", "d_asp_O1"]
COLUMNS = ["index", "parent_index", "tool", "file", "sequence", "motif", "settings", "time_s",
           "timestamp", "insertion_rmsd", "n_chainbreaks", "ligand_clashes", "non_loop_fraction",
           "mpnn_confidence", "total_score", "binding", "plddt", "ptm", "iptm",
           "ca_rmsd_to_parent", "d_tyr_O1", "d_asp_O1", "notes"]


def _empty():
    kinds = {c: "int64" for c in ("index", "parent_index")}
    kinds.update({c: "float64" for c in FLOAT})
    kinds.update({c: "object" for c in TEXT})
    return pd.DataFrame({c: pd.Series(dtype=kinds[c]) for c in COLUMNS})


def _read():
    if not DESIGNS_FILE.exists():
        return _empty()
    df = pd.read_csv(DESIGNS_FILE, keep_default_na=False, na_values=[""])
    for c in COLUMNS:
        if c not in df:
            df[c] = np.nan
    for c in TEXT:
        df[c] = df[c].astype(object).where(df[c].notna(), "")
    return df[COLUMNS].astype({**{c: "int64" for c in ("index", "parent_index")},
                               **{c: "float64" for c in FLOAT}})


DESIGNS = _read()       # picks up where you stopped, if designs.csv is already there


def _save():
    """Write designs.csv so that it is always either the old table or the new one, never half of one."""
    tmp = DESIGNS_FILE.with_name(DESIGNS_FILE.name + ".tmp")
    DESIGNS.to_csv(tmp, index=False)
    with open(tmp, "rb") as f:
        os.fsync(f.fileno())
    os.replace(tmp, DESIGNS_FILE)       # one atomic step


def _next_index():
    return int(DESIGNS["index"].max()) + 1 if len(DESIGNS) else 1


def _record(index, parent_index, tool, file, motif, structure=True, **fields):
    """Add one row and save. The sequence and the oxyanion hole are read from the file."""
    if structure and file:
        fields.setdefault("sequence", _sequence(file))
        fields.update({k: v for k, v in _geometry(file, motif).items() if k not in fields})
    row = {c: np.nan for c in COLUMNS}
    row.update({c: "" for c in TEXT})
    row.update(fields)
    row.update(index=index, parent_index=parent_index, tool=tool, file=str(file) if file else "",
               motif=" ".join(map(str, motif)) if motif else "",
               timestamp=time.strftime("%Y-%m-%d %H:%M:%S"))
    DESIGNS.loc[len(DESIGNS)] = [row[c] for c in COLUMNS]
    _save()


def _lookup(structure):
    """The row a structure belongs to: (index, path, motif), with -1 and None if it is not in the table."""
    if isinstance(structure, (int, np.integer)):
        row = DESIGNS[DESIGNS["index"] == structure]
        if row.empty:
            raise KeyError(f"no design with index {structure}")
        structure = row.iloc[-1]["file"]
    path = Path(structure)
    for _, row in DESIGNS.iloc[::-1].iterrows():
        if row["file"] and Path(row["file"]).resolve() == path.resolve():
            return int(row["index"]), path, [int(x) for x in row["motif"].split()]
    return -1, path, None


def _motif(path, motif, catalytic):
    if catalytic is not None:
        return list(catalytic)
    if motif is None:
        raise KeyError(f"{path.name} is not in DESIGNS, so its catalytic residues are not known. "
                       f"Say which positions to hold with catalytic=[...]")
    return motif


def _tag(parent, path):
    return f"{parent:04d}" if parent >= 0 else path.stem


# ---------------------------------------------------------------- reading structures

def _parse(file):
    from Bio.PDB import MMCIFParser, PDBParser
    parser = MMCIFParser(QUIET=True) if str(file).endswith(".cif") else PDBParser(QUIET=True)
    return parser.get_structure("s", str(file))[0]


def _sequence(file):
    from Bio.SeqUtils import seq1
    chain = max(_parse(file), key=len)              # the protein, not the ligand
    return "".join(seq1(r.get_resname()) for r in chain if r.id[0] == " ")


def _geometry(file, motif):
    """Distance from O1 of equilenin to the Tyr OH and to the closest Asp oxygen of the motif."""
    out = {"d_tyr_O1": np.nan, "d_asp_O1": np.nan}
    try:
        model = _parse(file)
        o1 = next(a for a in model.get_atoms()
                  if a.get_parent().get_resname() == "EQU" and a.get_name() == "O1")
        chain = max(model, key=len)
        res = [r for r in chain if r.id[0] == " " and r.id[1] in (motif or [])]
        tyr = [r["OH"] - o1 for r in res if r.get_resname() == "TYR" and "OH" in r]
        asp = [a - o1 for r in res if r.get_resname() in ("ASP", "ASH")
               for a in r if a.get_name() in ("OD1", "OD2")]
        if tyr: out["d_tyr_O1"] = round(float(min(tyr)), 2)
        if asp: out["d_asp_O1"] = round(float(min(asp)), 2)
    except Exception:
        pass
    return out


# ---------------------------------------------------------------- 1. backbones

def load_backbones(output_folder, source=DAY7):
    """Copy wild-type KSI (design 0) and yesterday's backbones into output_folder and add one row for each.

    They come from the rfd3_out folder of Day 7, and nowhere else. The catalytic residues
    come out of the ``diffused_index_map`` in each score file. Reading it twice adds nothing
    twice. Returns the new rows.
    """
    import gzip, json
    from Bio.PDB import MMCIFParser, PDBIO

    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)
    source = Path(source)

    cifs = sorted(source.rglob("*.cif.gz")) if source.exists() else []
    if not cifs:
        raise FileNotFoundError(
            f"No backbones found in {source}.\n"
            f"Go back to Day 7, run RFdiffusion3 there (the cell that writes rfd3_out) "
            f"and come back when it has finished.")

    # the wild type first, as design 0, so everything can be compared with it
    if not (DESIGNS["index"] == 0).any():
        wt = INPUT / "Structures" / "ksi_holo_model_0.cif"          # Boltz-2 model of KSI with equilenin
        pdb = out / "0000_ksi_wt.pdb"
        structure = MMCIFParser(QUIET=True).get_structure("wt", str(wt))
        for chain, letter in zip(structure[0], "ABCDEFGH"):
            chain.id = letter
        io = PDBIO(); io.set_structure(structure); io.save(str(pdb))
        _record(0, -1, "wildtype", pdb, [16, 40, 103], settings=f"source={wt}")   # Tyr16, Asp40, Asp103
        print(f"wild-type KSI added as design 0, from {wt}")

    print(f"loading the backbones you made yesterday, from {source}")

    done = set(DESIGNS["settings"])
    new = []
    for src in cifs:
        mark = f"source={src}"
        if mark in done:
            continue
        index = _next_index()
        name = src.name.replace(".cif.gz", "")
        pdb = out / f"{index:04d}_{name}.pdb"

        with gzip.open(src, "rt") as handle:
            structure = MMCIFParser(QUIET=True).get_structure("bb", handle)
        for chain, letter in zip(structure[0], "ABCDEFGH"):     # PDB chain names are one letter
            chain.id = letter
        io = PDBIO(); io.set_structure(structure); io.save(str(pdb))

        report = json.loads(Path(str(src).replace(".cif.gz", ".json")).read_text())
        motif = sorted(int("".join(c for c in str(p) if c.isdigit()))     # "A57" or 57, either way
                       for p in report["diffused_index_map"].values())
        m = report["metrics"]
        _record(index, -1, "backbone", pdb, motif, settings=mark,
                insertion_rmsd=m.get("insertion_rmsd", np.nan),
                n_chainbreaks=m.get("n_chainbreaks", np.nan),
                ligand_clashes=m.get("n_clashing.ligand_clashes", np.nan),
                non_loop_fraction=m.get("non_loop_fraction", np.nan))
        new.append(index)

    print(f"{len(new)} backbones added, {len(DESIGNS[DESIGNS.tool == 'backbone'])} in total")
    return DESIGNS[DESIGNS["index"].isin(new)]


# ---------------------------------------------------------------- 2. LigandMPNN

def run_ligandmpnn(input_file, output_folder, n_sequences=8, temperature=0.1, catalytic=None):
    """Design sequences onto a backbone. One row per sequence; returns the most confident one's structure."""
    from workshop import run_mpnn

    parent, path, motif = _lookup(input_file)
    catalytic = _motif(path, motif, catalytic)
    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)

    chain = max(_parse(path), key=len).id
    t0 = time.time()
    run_mpnn(pdb=path, output_folder=out, batch_size=n_sequences, temperature=temperature,
             fixed_residues=" ".join(f"{chain}{i}" for i in catalytic))
    seconds = time.time() - t0

    designs = []
    for block in (out / "seqs" / f"{path.stem}.fa").read_text().split(">")[1:]:
        head, body = block.split("\n", 1)
        fields = dict(p.split("=", 1) for p in head.split(", ") if "=" in p)
        if "id" in fields:                          # the input sequence has no id, skip it
            designs.append((int(fields["id"]), float(fields["overall_confidence"]), "".join(body.split())))

    best, best_conf = None, -1
    for number, conf, seq in sorted(designs):
        packed = sorted((out / "packed").glob(f"*_{number}_*.pdb"))
        index = _next_index()
        file = None
        if packed:
            file = out / f"{index:04d}_ligandmpnn_{_tag(parent, path)}.pdb"
            shutil.copy(packed[0], file)
        _record(index, parent, "ligandmpnn", file, catalytic, structure=bool(file), sequence=seq,
                mpnn_confidence=round(conf, 4), time_s=round(seconds / len(designs), 1),
                settings=f"n_sequences={n_sequences}, temperature={temperature}")
        if file and conf > best_conf:
            best, best_conf = file, conf

    print(f"{len(designs)} sequences added, best confidence {best_conf:.3f}")
    print(f"most confident structure: {best}")
    return best


# ---------------------------------------------------------------- 3. Rosetta

_ROSETTA = {}


def _rosetta():
    """Start Rosetta once, the first time a Rosetta tool is called."""
    if not _ROSETTA:
        import pyrosetta
        from pyrosetta.rosetta.core.kinematics import MoveMap
        pyrosetta.init(f"-extra_res_fa {INPUT / 'Parameters' / 'EQU.params'} "
                       f"{INPUT / 'Parameters' / 'ASH.params'} "
                       "-ex1 -ex2aro -use_input_sc -gen_potential -mute all")
        movemap = MoveMap(); movemap.set_bb(True); movemap.set_chi(True); movemap.set_jump(True)
        _ROSETTA.update(pyrosetta=pyrosetta, movemap=movemap,
                        scorefxn=pyrosetta.create_score_function("ref2015"))
    return _ROSETTA["pyrosetta"], _ROSETTA["scorefxn"], _ROSETTA["movemap"]


def _energies(pose, scorefxn):
    total = scorefxn(pose)
    return total, total - scorefxn(pose.split_by_chain(1)) - scorefxn(pose.split_by_chain(2))


def run_fastdesign(input_file, output_folder, cycles=1, catalytic=None):
    """Design a sequence with Rosetta FastDesign. Returns the designed structure."""
    pyrosetta, scorefxn, movemap = _rosetta()
    from pyrosetta.rosetta.core.select.residue_selector import ResidueIndexSelector, OrResidueSelector
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        OperateOnResidueSubset, PreventRepackingRLT, IncludeCurrent)
    from pyrosetta.rosetta.protocols.denovo_design.movers import FastDesign

    parent, path, motif = _lookup(input_file)
    catalytic = _motif(path, motif, catalytic)
    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)

    pose = pyrosetta.pose_from_pdb(str(path))
    LIG  = pose.total_residue()                     # the ligand is the last residue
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
    seconds = time.time() - t0

    index = _next_index()
    designed = out / f"{index:04d}_fastdesign_{_tag(parent, path)}.pdb"
    pose.dump_pdb(str(designed))
    total, binding = _energies(pose, scorefxn)

    _record(index, parent, "fastdesign", designed, catalytic, time_s=round(seconds, 1),
            total_score=round(total, 1), binding=round(binding, 1), settings=f"cycles={cycles}")
    print(f"design {index}: score {total:.1f} REU, binding {binding:.1f} REU, "
          f"finished in {seconds:.0f} s, written to {designed}")
    return designed


def run_score(input_file, catalytic=None):
    """Score a structure with Rosetta, as on Day 3. Adds a row, writes no new structure."""
    pyrosetta, scorefxn, _ = _rosetta()

    parent, path, motif = _lookup(input_file)
    pose = pyrosetta.pose_from_pdb(str(path))
    total, binding = _energies(pose, scorefxn)

    index = _next_index()
    _record(index, parent, "score", path, catalytic or motif,
            total_score=round(total, 1), binding=round(binding, 1))
    print(f"design {index} (scoring of {path.name}): total {total:.1f} REU, binding {binding:.1f} REU")
    return total, binding


# ---------------------------------------------------------------- 4. Boltz-2

def run_boltz2(input_file, output_folder):
    """Fold the sequence of a structure back up with Boltz-2. Returns the predicted structure."""
    import json
    from Bio.PDB import Superimposer
    from workshop import run_boltz

    parent, path, motif = _lookup(input_file)
    out = Path(output_folder); out.mkdir(parents=True, exist_ok=True)

    sequence = _sequence(path)
    name = f"pred_{out.name}"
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

    t0 = time.time()
    run_boltz(yaml=yaml, output_folder=out)
    seconds = time.time() - t0

    prediction = out / f"boltz_results_{name}" / "predictions" / name
    conf = json.loads((prediction / f"confidence_{name}_model_0.json").read_text())

    index = _next_index()
    model = out / f"{index:04d}_boltz2_{_tag(parent, path)}.cif"
    shutil.copy(prediction / f"{name}_model_0.cif", model)

    # how far the prediction is from the structure it was designed as, on the C-alpha atoms
    rmsd = np.nan
    a = [r["CA"] for r in max(_parse(path), key=len) if r.id[0] == " " and "CA" in r]
    b = [r["CA"] for r in max(_parse(model), key=len) if r.id[0] == " " and "CA" in r]
    if len(a) == len(b):
        sup = Superimposer(); sup.set_atoms(a, b); rmsd = round(float(sup.rms), 2)

    _record(index, parent, "boltz2", model, motif, time_s=round(seconds, 1),
            plddt=round(conf["complex_plddt"], 3), ptm=round(conf["ptm"], 3),
            iptm=round(conf["iptm"], 3), ca_rmsd_to_parent=rmsd)
    print(f"design {index}: pLDDT {conf['complex_plddt']:.3f}   ipTM {conf['iptm']:.3f}   "
          f"pTM {conf['ptm']:.3f}   C-alpha RMSD to the design {rmsd} A")
    return model
