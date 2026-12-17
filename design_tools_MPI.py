"""The Day 8 toolbox for the cluster: one function per tool, and one table that remembers everything.

Every tool is called the same way:

    DESIGNS = run_something(file, motif, folder)

``file``    the structure to work on, from the ``file`` column of DESIGNS
``motif``   its catalytic residues, from the ``motif`` column of DESIGNS
``folder``  a name for a new folder inside Day8_Campaign_initial_design

So a call reads straight out of the table:

    DESIGNS = run_ligandmpnn(DESIGNS.loc[3, "file"], DESIGNS.loc[3, "motif"], "mpnn_1")

Every tool prints what it measured, adds its results to DESIGNS and returns the whole table,
so you always work on the newest version of it.

DESIGNS has one row per structure a tool produced, numbered by its index. A structure that
goes through several tools gets one row per tool, and ``parent_index`` says which row it came
from, so the table is the family tree of everything you made. It is saved to ``designs.csv``
after every run, so a restart of the kernel loses nothing.

Nothing heavy is imported or started until you call a tool.
"""
import os
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd

INPUT = Path("Input_Files")                         # parameter files

# Where the tools live on the cluster. An instructor confirms these.
MPNN_DIR    = Path("/u/bunzela/bin/LigandMPNN")     # the folder holding run.py, as on Day 5
MPNN_PARAMS = MPNN_DIR / "model_params"             # the trained weights
BOLTZ_ENV   = "boltz"                               # conda environment holding the boltz command
WORK  = Path("Day8_Campaign_initial_design")
WORK.mkdir(exist_ok=True)
DAY7  = Path("Day7_De_novo_backbone_design") / "rfd3_out"   # what you made yesterday
DESIGNS_FILE = WORK / "designs.csv"

METHODS = ("wildtype", "rfdiffusion3", "ligandmpnn", "rosettadesign", "rosettarelax",
           "rosettaminimize", "boltz2", "md")
BANNER  = 114       # every banner is this wide, so the output lines up. It fits the longest
                    # line we make, RosettaMinimize on the longest file name, with three = to spare

# ---------------------------------------------------------------- the table

TEXT  = ["tool", "file", "sequence", "motif", "settings", "timestamp", "notes"]
FLOAT = ["time_s", "insertion_rmsd", "n_chainbreaks", "ligand_clashes", "non_loop_fraction",
         "mpnn_confidence", "total_score", "binding", "plddt", "ptm", "iptm",
         "ca_rmsd_to_parent", "d_tyr_O1", "d_asp_O1", "d_base_C", "oxyanion_hbonds"]
COLUMNS = ["parent_index", "tool", "file", "sequence", "motif", "settings", "time_s",
           "timestamp", "insertion_rmsd", "n_chainbreaks", "ligand_clashes", "non_loop_fraction",
           "mpnn_confidence", "total_score", "binding", "plddt", "ptm", "iptm",
           "ca_rmsd_to_parent", "d_tyr_O1", "d_asp_O1", "d_base_C", "oxyanion_hbonds", "notes"]


def _empty():
    kinds = {"parent_index": "int64"}
    kinds.update({c: "float64" for c in FLOAT})
    kinds.update({c: "object" for c in TEXT})
    df = pd.DataFrame({c: pd.Series(dtype=kinds[c]) for c in COLUMNS})
    df.index = pd.Index([], dtype="int64", name="index")
    return df


def _read():
    if not DESIGNS_FILE.exists():
        return _empty()
    df = pd.read_csv(DESIGNS_FILE, index_col="index", keep_default_na=False, na_values=[""])
    for c in COLUMNS:
        if c not in df:
            df[c] = np.nan
    for c in TEXT:
        df[c] = df[c].astype(object).where(df[c].notna(), "")
    return df[COLUMNS].astype({"parent_index": "int64", **{c: "float64" for c in FLOAT}})


DESIGNS = _read()       # picks up where you stopped, if designs.csv is already there


def _save():
    """Write designs.csv so that it is always either the old table or the new one, never half of one."""
    tmp = DESIGNS_FILE.with_name(DESIGNS_FILE.name + ".tmp")
    DESIGNS.to_csv(tmp, index_label="index")
    with open(tmp, "rb") as f:
        os.fsync(f.fileno())
    os.replace(tmp, DESIGNS_FILE)       # one atomic step


def _next_index():
    return int(DESIGNS.index.max()) + 1 if len(DESIGNS) else 1


def _record(index, parent_index, tool, file, motif, structure=True, **fields):
    """Add one row and save. The sequence and the oxyanion hole are read from the file."""
    if structure and file:
        fields.setdefault("sequence", _sequence(file))
        fields.update({k: v for k, v in _geometry(file, motif).items() if k not in fields})
    row = {c: np.nan for c in COLUMNS}
    row.update({c: "" for c in TEXT})
    row.update(fields)
    row.update(parent_index=parent_index, tool=tool, file=str(file) if file else "",
               motif=" ".join(map(str, motif)) if motif else "",
               timestamp=time.strftime("%Y-%m-%d %H:%M:%S"))
    DESIGNS.loc[index] = [row[c] for c in COLUMNS]
    _save()


# ---------------------------------------------------------------- what a call gives us

def _structure(file):
    """The file to work on, as a path."""
    path = Path(file)
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist. Take a file name from the `file` "
                                f"column of DESIGNS, as in DESIGNS.loc[3, 'file'].")
    return path


def _motif(motif):
    """The catalytic residues, from the table as "40 112 115" or written out as [40, 112, 115]."""
    if isinstance(motif, str):
        motif = motif.split()
    if motif is None:
        raise ValueError("say which residues are catalytic, as in DESIGNS.loc[3, 'motif']")
    return sorted(int(i) for i in motif)


def _parent(path):
    """The index of the row that made this file, or -1 if no tool here made it."""
    for index, row in DESIGNS.iloc[::-1].iterrows():
        if row["file"] and Path(row["file"]).resolve() == path.resolve():
            return int(index)
    return -1


def _folder(name):
    """A new folder for the results, inside Day8_Campaign_initial_design.

    It has to be new: a folder that exists already holds a run you have done, and nothing
    here is allowed to write over it.
    """
    out = Path(name)
    if not out.is_absolute() and out.parts[:1] != WORK.parts[:1]:
        out = WORK / out
    if out.exists():
        raise FileExistsError(f"{out} exists already, so this step was not run. "
                              f"Give a new folder name, or delete that folder yourself.")
    out.mkdir(parents=True)
    return out


def _span(numbers):
    """Residue numbers as one short string, with runs written as 20-45."""
    runs, numbers = [], sorted(set(int(n) for n in numbers))
    for n in numbers:
        if runs and n == runs[-1][1] + 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return " ".join(str(a) if a == b else f"{a}-{b}" for a, b in runs)


def _short(path):
    """The last folder and the file name, which is all you need to tell designs apart."""
    path = Path(path)
    return f"{path.parent.name}/{path.name}" if path.parent.name else path.name


def _banner(what):
    """Say which tool is starting and what it was given, in a line you cannot miss."""
    line = f"=== Running {what} "
    print("=" * BANNER, line.ljust(BANNER, "="), "=" * BANNER, sep="\n")


def _name(path):
    """The name a design keeps all along its lineage: the file name without its index and its method."""
    import re
    stem = re.sub(r"^\d{4}_", "", Path(path).stem)
    for method in METHODS:
        if stem.endswith("_" + method):
            return stem[:-len(method) - 1]
    return stem


def _file(folder, index, parent_path, method, suffix):
    """folder / index_name_method.suffix, directly in the folder."""
    return Path(folder) / f"{index:04d}_{_name(parent_path)}_{method}{suffix}"


# ---------------------------------------------------------------- reading structures

def _parse(file):
    from Bio.PDB import MMCIFParser, PDBParser
    parser = MMCIFParser(QUIET=True) if str(file).endswith(".cif") else PDBParser(QUIET=True)
    return parser.get_structure("s", str(file))[0]


def _sequence(file):
    from Bio.SeqUtils import seq1
    chain = max(_parse(file), key=len)              # the protein, not the ligand
    return "".join(seq1(r.get_resname()) for r in chain if r.id[0] == " ")


def _models(file):
    """Every model in the file: one for a structure, many for a trajectory."""
    from Bio.PDB import MMCIFParser, PDBParser
    parser = MMCIFParser(QUIET=True) if str(file).endswith(".cif") else PDBParser(QUIET=True)
    return list(parser.get_structure("s", str(file)))


def _catalytic(model, motif):
    """The ligand and the motif residues: equilenin, the tyrosine, the oxyanion hole aspartate
    and the base aspartate. Any of the three residues can come back as None.

    An aspartate can rotate, so each one counts by whichever of OD1 and OD2 is nearer O1. The
    protonated aspartate is the oxyanion hole donor and says so by its name; a structure without
    protons, such as a Boltz-2 prediction, has no ASH, so there the nearer one is taken.
    """
    equ = next(r for r in model.get_residues() if r.get_resname() == "EQU")
    o1 = equ["O1"]
    res = [r for r in max(model, key=len) if r.id[0] == " " and r.id[1] in (motif or [])]

    tyr = next((r for r in res if r.get_resname() == "TYR" and "OH" in r), None)
    asp = sorted(((min(a - o1 for a in r if a.get_name() in ("OD1", "OD2")), r)
                  for r in res if r.get_resname() in ("ASP", "ASH")
                  and any(a.get_name() in ("OD1", "OD2") for a in r)),
                 key=lambda pair: pair[0])
    ash = [pair for pair in asp if pair[1].get_resname() == "ASH"]
    donor = (ash[0] if len(ash) == 1 else asp[0])[1] if asp else None
    base = next((pair[1] for pair in reversed(asp) if pair[1] is not donor), None)
    return equ, tyr, donor, base


def _distances(model, motif):
    """The three catalytic distances in one structure, in Angstrom.

    The two oxyanion hole donors go to O1 of equilenin, the base goes to the nearest carbon
    of the ligand.
    """
    out = {"d_tyr_O1": np.nan, "d_asp_O1": np.nan, "d_base_C": np.nan}
    equ, tyr, donor, base = _catalytic(model, motif)
    o1 = equ["O1"]
    carbons = [a for a in equ if (a.element or a.get_name()[0]).upper() == "C"]

    if tyr:
        out["d_tyr_O1"] = float(tyr["OH"] - o1)
    if donor:
        out["d_asp_O1"] = float(min(a - o1 for a in donor if a.get_name() in ("OD1", "OD2")))
    if base and carbons:
        out["d_base_C"] = float(min(a - c for a in base if a.get_name() in ("OD1", "OD2")
                                    for c in carbons))
    return out


def _geometry(file, motif):
    """The three catalytic distances, and how many oxyanion hole hydrogen bonds they make.

    A hydrogen bond is counted when a donor sits closer than 3.5 A to O1, which in 1OH0 both
    of them do, at about 2.5 A. A trajectory is averaged over its second half, because the
    first half is still settling in.
    """
    out = {"d_tyr_O1": np.nan, "d_asp_O1": np.nan, "d_base_C": np.nan, "oxyanion_hbonds": np.nan}
    try:
        models = _models(file)
        frames = [_distances(m, motif) for m in models[len(models) // 2:]]   # the second half
        for key in ("d_tyr_O1", "d_asp_O1", "d_base_C"):
            values = [f[key] for f in frames if f[key] == f[key]]
            if values:
                out[key] = round(sum(values) / len(values), 2)

        found = [d for d in (out["d_tyr_O1"], out["d_asp_O1"]) if d == d]
        if found:
            out["oxyanion_hbonds"] = sum(d < 3.5 for d in found)
    except Exception:
        pass
    return out


def _as_pdb(file, folder):
    """Rosetta and LigandMPNN read PDB. A CIF is converted once into folder; a PDB is used as it is."""
    from Bio.PDB import MMCIFParser, PDBIO
    file = Path(file)
    if file.suffix == ".pdb":
        return file
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    pdb = folder / f"{file.stem}.pdb"
    if not pdb.exists():
        structure = MMCIFParser(QUIET=True).get_structure("s", str(file))
        for chain, letter in zip(structure[0], "ABCDEFGH"):     # PDB chain names are one letter
            chain.id = letter
        io = PDBIO(); io.set_structure(structure); io.save(str(pdb))
    return pdb


# ---------------------------------------------------------------- 1. backbones

def load_backbones(folder="backbones", source=DAY7, max_insertion=0.5, max_breaks=0):
    """Copy wild-type KSI (design 0) and yesterday's surviving backbones into folder as CIF files
    and add one row for each. Returns DESIGNS.

    Survivors are the backbones that reproduced the theozyme (insertion RMSD below max_insertion)
    and have a clean chain (at most max_breaks chain breaks), as on Day 7. They come from the
    rfd3_out folder of Day 7, and nowhere else. The catalytic residues come out of the
    ``diffused_index_map`` in each score file. Once the table holds them, calling it again does nothing.
    """
    import gzip, json

    if len(DESIGNS[DESIGNS["tool"].isin(["wildtype", "rfdiffusion3"])]):    # once is enough
        print("already loaded, nothing to do")
        return DESIGNS

    out = _folder(folder)
    source = Path(source)
    _banner(f"load_backbones from {_short(source)}")

    cifs = sorted(source.rglob("*.cif.gz")) if source.exists() else []
    if not cifs:
        raise FileNotFoundError(
            f"No backbones found in {source}.\n"
            f"Go back to Day 7, run RFdiffusion3 there (the cell that writes rfd3_out) "
            f"and come back when it has finished.")

    # the wild type first, as design 0, so everything can be compared with it
    wt = INPUT / "Structures" / "ksi_holo_model_0.cif"       # Boltz-2 model of KSI with equilenin
    cif = out / "0000_ksi_wildtype.cif"
    shutil.copy(wt, cif)
    _record(0, -1, "wildtype", cif, [16, 40, 103], settings=f"source={wt}")   # Tyr16, Asp40, Asp103
    print("wild-type KSI added as design 0")

    reports = {src: json.loads(Path(str(src).replace(".cif.gz", ".json")).read_text()) for src in cifs}
    # a metric RFdiffusion3 could not compute is left out of the file, so missing counts as bad
    survivors = [src for src in cifs
                 if reports[src]["metrics"].get("insertion_rmsd", 99) < max_insertion
                 and reports[src]["metrics"].get("n_chainbreaks", 99) <= max_breaks]
    print(f"{len(survivors)} of {len(cifs)} backbones survive: insertion RMSD below "
          f"{max_insertion} A, at most {max_breaks} chain breaks")
    if not survivors:
        raise RuntimeError("No backbone survived. Go back to Day 7 and generate more, "
                           "or call load_backbones with a looser max_insertion.")

    for src in survivors:
        index = _next_index()
        cif = out / f"{index:04d}_{src.name.replace('.cif.gz', '')}_rfdiffusion3.cif"
        with gzip.open(src, "rb") as f_in, open(cif, "wb") as f_out:      # unzip
            shutil.copyfileobj(f_in, f_out)

        report = reports[src]
        motif = sorted(int("".join(c for c in str(p) if c.isdigit()))     # "A57" or 57, either way
                       for p in report["diffused_index_map"].values())
        m = report["metrics"]
        _record(index, -1, "rfdiffusion3", cif, motif, settings=f"source={src}",
                insertion_rmsd=m.get("insertion_rmsd", np.nan),
                n_chainbreaks=m.get("n_chainbreaks", np.nan),
                ligand_clashes=m.get("n_clashing.ligand_clashes", np.nan),
                non_loop_fraction=m.get("non_loop_fraction", np.nan))

    print(f"added as designs 1 to {_next_index() - 1}")
    return DESIGNS


# ---------------------------------------------------------------- 2. LigandMPNN

def run_ligandmpnn(file, motif, folder, n_sequences=8, temperature=0.1):
    """Design sequences onto a structure, holding the motif. One design per sequence. Returns DESIGNS."""
    import subprocess, sys

    path = _structure(file)
    motif = _motif(motif)
    parent = _parent(path)
    out = _folder(folder)
    _banner(f"LigandMPNN based on design {_short(path)}")

    pdb = _as_pdb(path, WORK / "converted")           # LigandMPNN reads PDB
    chain = max(_parse(pdb), key=len).id
    # both checkpoints are named in full, for the reason given on Day 5
    cmd = [sys.executable, str(MPNN_DIR / "run.py"), "--model_type", "ligand_mpnn",
           "--checkpoint_ligand_mpnn", str(MPNN_PARAMS / "ligandmpnn_v_32_010_25.pt"),
           "--checkpoint_path_sc",     str(MPNN_PARAMS / "ligandmpnn_sc_v_32_002_16.pt"),
           "--pdb_path", str(pdb), "--out_folder", str(out),
           "--batch_size", str(n_sequences), "--number_of_batches", "1",
           "--temperature", str(temperature), "--seed", "37",
           "--pack_side_chains", "1", "--number_of_packs_per_design", "1"]
    if motif:                                       # an empty motif holds nothing
        cmd += ["--fixed_residues", " ".join(f"{chain}{i}" for i in motif)]

    t0 = time.time()
    run = subprocess.run(cmd, capture_output=True, text=True)
    seconds = time.time() - t0
    if run.returncode != 0:
        print(run.stderr[-2000:])
        raise RuntimeError("LigandMPNN failed, see the output above")

    designs = []
    for block in (out / "seqs" / f"{pdb.stem}.fa").read_text().split(">")[1:]:
        head, body = block.split("\n", 1)
        fields = dict(p.split("=", 1) for p in head.split(", ") if "=" in p)
        if "id" in fields:                          # the input sequence has no id, skip it
            designs.append((int(fields["id"]), float(fields["overall_confidence"]), "".join(body.split())))
    if not designs:
        raise RuntimeError(f"LigandMPNN wrote no sequences into {out / 'seqs'}. "
                           f"Look at the output above for what went wrong.")

    made = []
    for number, conf, seq in sorted(designs):
        # anchored to this structure's own name, or a name holding _0_ would match
        packed = sorted((out / "packed").glob(f"{pdb.stem}*_{number}_*.pdb"))
        index = _next_index()
        new = None
        if packed:
            new = _file(out, index, path, "ligandmpnn", ".pdb")
            shutil.copy(packed[0], new)
        _record(index, parent, "ligandmpnn", new, motif, structure=bool(new), sequence=seq,
                mpnn_confidence=round(conf, 4), time_s=round(seconds / len(designs), 1),
                settings=f"n_sequences={n_sequences}, temperature={temperature}")
        made.append(index)

    if not any(DESIGNS.loc[i, "file"] for i in made):
        raise RuntimeError(f"LigandMPNN wrote sequences but no packed structures into "
                           f"{out / 'packed'}, so there is nothing to design on next.")

    best = DESIGNS.loc[made, "mpnn_confidence"].idxmax()
    print(f"designs {made[0]} to {made[-1]} added, in {seconds:.0f} s")
    print(f"most confident: design {best}, written to {_short(DESIGNS.loc[best, 'file'])}")
    return DESIGNS


# ---------------------------------------------------------------- 3. Rosetta

_ROSETTA = {}


def _rosetta():
    """Start Rosetta once, the first time a Rosetta tool is called."""
    if not _ROSETTA:
        import contextlib, io

        # PyRosetta prints a licence box and a version line of its own, some of it on import
        notice = io.StringIO()
        try:
            with contextlib.redirect_stdout(notice), contextlib.redirect_stderr(notice):
                import pyrosetta
                from pyrosetta.rosetta.core.kinematics import MoveMap
                pyrosetta.init(f"-extra_res_fa {INPUT / 'Parameters' / 'EQU.params'} "
                               f"{INPUT / 'Parameters' / 'ASH.params'} "
                               "-use_input_sc -gen_potential -mute all")
        except Exception:                           # something went wrong, so show what it said
            print(notice.getvalue()[-2000:])
            raise

        movemap = MoveMap(); movemap.set_bb(True); movemap.set_chi(True); movemap.set_jump(True)
        _ROSETTA.update(pyrosetta=pyrosetta, movemap=movemap,
                        scorefxn=pyrosetta.create_score_function("ref2015"))
    return _ROSETTA["pyrosetta"], _ROSETTA["scorefxn"], _ROSETTA["movemap"]


def _pose_numbers(pose, residues):
    """PDB residue numbers to Rosetta pose numbers, which differ when a structure does not start at 1."""
    info = pose.pdb_info()
    if info is None:
        return [int(i) for i in residues]
    numbers = []
    for i in residues:
        hits = [n for n in range(1, pose.total_residue() + 1) if info.number(n) == int(i)]
        if not hits:
            raise ValueError(f"residue {i} is not in this structure, so it cannot be held fixed. "
                             f"Use the residue numbers you see in PyMOL.")
        numbers.append(hits[0])
    return numbers


def _pdb_numbers(pose, poses):
    """Rosetta pose numbers back to the PDB residue numbers a student sees."""
    info = pose.pdb_info()
    return [int(info.number(i)) if info else int(i) for i in poses]


def _energies(pose, scorefxn):
    total = scorefxn(pose)
    return total, total - scorefxn(pose.split_by_chain(1)) - scorefxn(pose.split_by_chain(2))


def run_rosettadesign(file, motif, folder, shell=8.0):
    """Design the pocket around equilenin with Rosetta FastDesign. Returns DESIGNS.

    Only the residues within `shell` Angstrom of the ligand are designed, as on Day 4. The
    motif and the ligand are held as they are, and the rest of the protein may repack but
    cannot change its sequence. That is what keeps a run to minutes: opening every position
    in the protein is many times slower and rarely better. shell=None designs the lot.

    The positions it designed go into the `settings` column.
    """
    pyrosetta, scorefxn, movemap = _rosetta()
    from pyrosetta.rosetta.core.select.residue_selector import (
        ResidueIndexSelector, NeighborhoodResidueSelector,
        NotResidueSelector, AndResidueSelector, OrResidueSelector)
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        OperateOnResidueSubset, RestrictToRepackingRLT, PreventRepackingRLT, IncludeCurrent)
    from pyrosetta.rosetta.protocols.denovo_design.movers import FastDesign

    path = _structure(file)
    motif = _motif(motif)
    parent = _parent(path)
    out = _folder(folder)
    _banner(f"RosettaDesign based on design {_short(path)}")

    pose = pyrosetta.pose_from_pdb(str(_as_pdb(path, WORK / "converted")))   # Rosetta reads PDB
    LIG  = pose.total_residue()                     # the ligand is the last residue
    ligand = ResidueIndexSelector(str(LIG))
    fixed  = ligand                                 # the ligand always stays
    if motif:
        held = _pose_numbers(pose, motif)
        fixed = OrResidueSelector(ResidueIndexSelector(",".join(map(str, held))), ligand)

    if shell is None:                               # the whole protein is open to design
        pocket = NotResidueSelector(fixed)
    else:
        pocket = AndResidueSelector(NeighborhoodResidueSelector(ligand, shell, False),
                                    NotResidueSelector(fixed))
    designed = _pdb_numbers(pose, [i for i, on in enumerate(pocket.apply(pose), 1) if on])

    tf = TaskFactory()
    tf.push_back(IncludeCurrent())                                          # keep the current side chains
    tf.push_back(OperateOnResidueSubset(PreventRepackingRLT(), fixed))      # motif and ligand frozen
    tf.push_back(OperateOnResidueSubset(RestrictToRepackingRLT(),           # the rest repacks only
                                        NotResidueSelector(OrResidueSelector(pocket, fixed))))

    fd = FastDesign(scorefxn, 1)                    # one cycle is enough for a session
    fd.set_task_factory(tf)
    fd.set_movemap(movemap)

    t0 = time.time()
    fd.apply(pose)
    seconds = time.time() - t0

    index = _next_index()
    new = _file(out, index, path, "rosettadesign", ".pdb")
    pose.dump_pdb(str(new))
    total, binding = _energies(pose, scorefxn)

    _record(index, parent, "rosettadesign", new, motif, time_s=round(seconds, 1),
            total_score=round(total, 1), binding=round(binding, 1),
            settings=f"shell={shell}, designed={_span(designed)}")
    print(f"design {index}: {len(designed)} positions designed, score {total:.1f} REU, "
          f"binding {binding:.1f} REU, in {seconds:.0f} s")
    print(f"written to {_short(new)}")
    return DESIGNS


def run_rosettarelax(file, motif):
    """Settle a structure into the Rosetta force field with FastRelax, as on Day 3. Returns DESIGNS.

    Rosetta has never seen a Boltz-2 prediction, so scoring one as it comes mostly measures
    that. Relaxing settles it first. The sequence does not change.

    The relaxed structure is written beside the one it came from.
    """
    pyrosetta, scorefxn, movemap = _rosetta()
    from pyrosetta.rosetta.protocols.relax import FastRelax

    path = _structure(file)
    motif = _motif(motif)
    parent = _parent(path)
    _banner(f"RosettaRelax based on design {_short(path)}")

    pose = pyrosetta.pose_from_pdb(str(_as_pdb(path, WORK / "converted")))   # Rosetta reads PDB
    was_total, was_binding = _energies(pose, scorefxn)

    t0 = time.time()
    relax = FastRelax(scorefxn, 1)
    relax.set_movemap(movemap)
    relax.apply(pose)
    seconds = time.time() - t0
    total, binding = _energies(pose, scorefxn)

    index = _next_index()
    scored = _file(path.parent, index, path, "rosettarelax", ".pdb")
    pose.dump_pdb(str(scored))

    _record(index, parent, "rosettarelax", scored, motif, time_s=round(seconds, 1),
            total_score=round(total, 1), binding=round(binding, 1))
    print(f"design {index}: total {was_total:.1f} -> {total:.1f} REU, "
          f"binding {was_binding:.1f} -> {binding:.1f} REU, in {seconds:.0f} s")
    print(f"written to {_short(scored)}")
    return DESIGNS


def run_rosettaminimize(file, motif):
    """Minimize a structure in the Rosetta force field and score it, as on Day 7. Returns DESIGNS.

    Minimizing only slides the atoms downhill: no side chain is repacked and the sequence does
    not change, so it is far quicker than a relax. Use it to take the worst of a clash out
    before scoring; use run_rosettarelax when you want the structure properly settled.

    The minimized structure is written beside the one it came from.
    """
    pyrosetta, scorefxn, movemap = _rosetta()
    from pyrosetta.rosetta.protocols.minimization_packing import MinMover

    path = _structure(file)
    motif = _motif(motif)
    parent = _parent(path)
    _banner(f"RosettaMinimize based on design {_short(path)}")

    pose = pyrosetta.pose_from_pdb(str(_as_pdb(path, WORK / "converted")))   # Rosetta reads PDB
    was_total, was_binding = _energies(pose, scorefxn)

    t0 = time.time()
    MinMover(movemap, scorefxn, "lbfgs_armijo_nonmonotone", 0.001, True).apply(pose)
    seconds = time.time() - t0
    total, binding = _energies(pose, scorefxn)

    index = _next_index()
    minimized = _file(path.parent, index, path, "rosettaminimize", ".pdb")
    pose.dump_pdb(str(minimized))

    _record(index, parent, "rosettaminimize", minimized, motif, time_s=round(seconds, 1),
            total_score=round(total, 1), binding=round(binding, 1))
    print(f"design {index}: total {was_total:.1f} -> {total:.1f} REU, "
          f"binding {was_binding:.1f} -> {binding:.1f} REU, in {seconds:.0f} s")
    print(f"written to {_short(minimized)}")
    return DESIGNS


# ---------------------------------------------------------------- 4. Boltz-2

def run_boltz2(file, motif, folder):
    """Fold the sequence of a structure back up with Boltz-2. Returns DESIGNS."""
    import json, subprocess
    from Bio.PDB import Superimposer

    path = _structure(file)
    motif = _motif(motif)
    parent = _parent(path)
    out = _folder(folder)
    _banner(f"Boltz-2 based on design {_short(path)}")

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

    cmd = (f"{os.environ.get('CONDA_EXE', 'conda')} run -n {BOLTZ_ENV} --no-capture-output "
           f"boltz predict {yaml} --out_dir {out} --use_msa_server "
           f"--diffusion_samples 1 --no_kernels")

    t0 = time.time()
    run = subprocess.run(cmd.split(), capture_output=True, text=True)
    seconds = time.time() - t0
    if run.returncode != 0:
        print(run.stderr[-2000:])
        raise RuntimeError("Boltz-2 failed, see the output above")

    prediction = out / f"boltz_results_{name}" / "predictions" / name
    conf = json.loads((prediction / f"confidence_{name}_model_0.json").read_text())

    index = _next_index()
    model = _file(out, index, path, "boltz2", ".cif")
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
    print(f"design {index}: pLDDT {conf['complex_plddt']:.3f}, ipTM {conf['iptm']:.3f}, "
          f"pTM {conf['ptm']:.3f}, C-alpha RMSD to the design {rmsd} A, in {seconds:.0f} s")
    print(f"written to {_short(model)}")
    return DESIGNS


# ---------------------------------------------------------------- 5. OpenMM

def run_md(file, motif, folder, prod_ns=1.0, heat_ps=100, save_ps=10):
    """Simulate a design in water on a cloud GPU, as on Day 6. Returns DESIGNS.

    One nanosecond is a fifth of the wild-type run you did on Day 6, which is enough to see
    whether the active site holds together and short enough to run during the session. The
    long runs are the ones we do overnight, so hand those designs over rather than starting
    them here.

    The distances recorded for the trajectory are averaged over its second half, because the
    first half is still settling in.
    """
    import openmm
    import openmm.app as app
    from openmm import unit
    import mdtraj as mdt
    from Bio.PDB import PDBIO
    from Bio.PDB.Atom import Atom

    path = _structure(file)
    motif = _motif(motif)
    parent = _parent(path)
    out = _folder(folder)
    _banner(f"OpenMM based on design {_short(path)}")

    # the force field, as on Day 6
    PARAMS = INPUT / "Parameters"
    app.Topology.loadBondDefinitions(str(PARAMS / "EQU_residue.xml"))       # equilenin's bonds
    app.Modeller.loadHydrogenDefinitions(str(PARAMS / "EQU_residue.xml"))   # and where its hydrogens go
    forcefield = app.ForceField("amber14-all.xml", "amber14/tip3p.xml", str(PARAMS / "EQU.xml"))

    model = _models(path)[0]
    chain = max(model, key=len)
    last = [r for r in chain if r.id[0] == " "][-1]
    if not last.has_id("OXT"):              # Boltz-2 leaves OXT off and AMBER wants it
        C, O, CA = last["C"].coord, last["O"].coord, last["CA"].coord
        direction = (C - CA) / np.linalg.norm(C - CA) + (C - O) / np.linalg.norm(C - O)
        last.add(Atom("OXT", C + 1.25 * direction / np.linalg.norm(direction),
                      0.0, 1.0, " ", " OXT", 0, "O"))

    io = PDBIO(); io.set_structure(model); io.save(str(out / "start.pdb"))

    pdb = app.PDBFile(str(out / "start.pdb"))
    modeller = app.Modeller(pdb.topology, pdb.positions)

    # addHydrogens decides protonation from the pH and ignores the residue name, so the
    # oxyanion hole aspartate is given its proton explicitly, as on Day 6
    _, _, donor, _ = _catalytic(model, motif)
    variants = [None] * modeller.topology.getNumResidues()
    if donor is not None:
        order = [r for ch in model for r in ch]
        variants[order.index(donor)] = "ASH"
    modeller.addHydrogens(forcefield, pH=7.0, variants=variants)
    modeller.addSolvent(forcefield, model="tip3p", padding=1.0 * unit.nanometer,
                        ionicStrength=0.15 * unit.molar)

    system = forcefield.createSystem(modeller.topology, nonbondedMethod=app.PME,
                                     nonbondedCutoff=1.0 * unit.nanometer,
                                     constraints=app.HBonds, hydrogenMass=1.5 * unit.amu)
    system.addForce(openmm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin))
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond,
                                                 0.004 * unit.picoseconds)

    # minimize, heat and run here, as in Day 6 section 2
    t0 = time.time()
    simulation = app.Simulation(modeller.topology, system, integrator)
    simulation.context.setPositions(modeller.positions)
    print("Running on:", simulation.context.getPlatform().getName())
    simulation.minimizeEnergy()

    simulation.context.setVelocitiesToTemperature(10 * unit.kelvin)
    simulation.step(int(heat_ps / 0.004))                   # 4 fs per step
    state = simulation.context.getState(getPositions=True)
    app.PDBFile.writeFile(simulation.topology, state.getPositions(), str(out / "system.pdb"))

    every = int(save_ps / 0.004)
    simulation.reporters.append(app.DCDReporter(str(out / "trajectory.dcd"), every))
    simulation.reporters.append(app.StateDataReporter(str(out / "production.csv"), every, time=True,
                                potentialEnergy=True, temperature=True, density=True, speed=True))
    simulation.step(int(prod_ns * 1000 / 0.004))
    simulation.reporters.clear()
    seconds = time.time() - t0

    # one water-free file holding every frame, which PyMOL opens directly
    index = _next_index()
    trajectory = _file(out, index, path, "md", ".pdb")
    frames = mdt.load(str(out / "trajectory.dcd"), top=str(out / "system.pdb"))
    # The box wraps whatever leaves it, so the ligand can end up a whole box away from its own
    # protein. Make the molecules whole around the protein first, then drop the water and the
    # ions, then put every frame on top of the first so the thing sits still in PyMOL.
    frames.image_molecules(inplace=True,
                           anchor_molecules=[max(frames.topology.find_molecules(), key=len)])
    frames = frames.atom_slice(frames.topology.select("protein or resname EQU"))
    frames.superpose(frames, 0, atom_indices=frames.topology.select("name CA"))
    frames.save_pdb(str(trajectory))

    _record(index, parent, "md", trajectory, motif, time_s=round(seconds, 1),
            settings=f"prod_ns={prod_ns}, heat_ps={heat_ps}, save_ps={save_ps}")
    row = DESIGNS.loc[index]
    print(f"design {index}: {frames.n_frames} frames over {prod_ns} ns, in {seconds / 60:.0f} min, "
          f"oxyanion hole {row['d_tyr_O1']} and {row['d_asp_O1']} A, base {row['d_base_C']} A")
    print(f"written to {_short(trajectory)}")
    return DESIGNS
