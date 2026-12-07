"""
Helpers for the workshop notebooks.

The Marburg Jupyter has no GPU, so the heavy calculations run on one in the
cloud that exists only for the length of the call. That is all plumbing, and
it lives here rather than in the notebooks:

    from workshop import run_boltz
    run_boltz(yaml=apo_yaml, output_folder=WORK / "out_apo")
"""

import os
import re
import time
from pathlib import Path

BOLTZ_APP = "enzyme-workshop-boltz"
MPNN_APP  = "enzyme-workshop-mpnn"
RFD3_APP  = "enzyme-workshop-rfd3"
MD_APP    = "enzyme-workshop-md"

# One file, owned by Adrian, that every notebook reads its Modal credentials
# from. Nothing is pasted into a notebook and nothing goes near the repository.
# Override with WORKSHOP_TOKEN_FILE if the path ever changes.
TOKEN_FILE = Path(os.environ.get("WORKSHOP_TOKEN_FILE", "/home/bunzelh/modal_token.env"))


def load_token() -> None:
    """Put the shared Modal credentials into the environment, once."""
    if os.environ.get("MODAL_TOKEN_ID") and os.environ.get("MODAL_TOKEN_SECRET"):
        return  # already set, leave it alone

    if not TOKEN_FILE.exists():
        raise RuntimeError(
            f"No Modal credentials.\n"
            f"Expected them in {TOKEN_FILE}, which is not there or not readable.\n"
            f"Ask Adrian, or set MODAL_TOKEN_ID and MODAL_TOKEN_SECRET yourself."
        )

    for line in TOKEN_FILE.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        os.environ.setdefault(key.strip(), value.strip().strip("\"'"))

    missing = [k for k in ("MODAL_TOKEN_ID", "MODAL_TOKEN_SECRET") if not os.environ.get(k)]
    if missing:
        raise RuntimeError(f"{TOKEN_FILE} is missing: {', '.join(missing)}")


def run_boltz(yaml, output_folder):
    """
    Predict a structure with Boltz-2 and write the results into out_dir.

    yaml           the .yaml you just wrote
    output_folder  where the results should land; created if it does not exist

    Returns output_folder, so the next cell can read straight from it.
    """
    load_token()
    import modal

    yaml_path = Path(yaml)
    out_dir = Path(output_folder)
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    files = modal.Function.from_name(BOLTZ_APP, "predict").remote(yaml_path.read_text())

    # On the GPU the YAML is always called input.yaml, so Boltz names everything
    # "input". Give the files the YAML's own name, as on the cluster:
    # boltz_results_input/predictions/input/input_model_0.cif becomes
    # boltz_results_ksi_apo/predictions/ksi_apo/ksi_apo_model_0.cif
    stem = yaml_path.stem
    for rel, blob in files.items():
        rel = "/".join(re.sub(r"(^|_)input(?=_|\.|$)", lambda m: m.group(1) + stem, part)
                       for part in rel.split("/"))
        f = out_dir / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(blob)

    print(f"{yaml_path.name}: {time.time() - t0:.0f} s, {len(files)} files")
    return out_dir


def run_mpnn(
    pdb,
    output_folder,
    batch_size: int = 8,
    temperature: float = 0.1,
    redesigned_residues: str | None = None,
    fixed_residues: str | None = None,
):
    """
    Design sequences onto a structure with LigandMPNN; results go to out_dir.

    pdb                  the .pdb or .cif to design on
    output_folder        where the results should land
    batch_size           how many sequences to sample
    temperature          higher is more adventurous
    redesigned_residues  "A12 A15 A20" -- these are redesigned, the rest kept
    fixed_residues       "A16 A40"     -- these are kept, the rest redesigned

    Give one of the two residue arguments, not both.

    Returns output_folder, so the next cell can read straight from it.
    """
    load_token()
    import modal

    pdb_path = Path(pdb)
    out_dir = Path(output_folder)
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    files = modal.Function.from_name(MPNN_APP, "design").remote(
        pdb_path.read_bytes(),
        pdb_path.name,
        batch_size,
        temperature,
        redesigned_residues,
        fixed_residues,
    )

    for rel, blob in files.items():
        f = out_dir / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(blob)

    print(f"{pdb_path.name}: {time.time() - t0:.0f} s, {len(files)} files")
    return out_dir


def run_rfd3(spec, output_folder, n_designs: int = 8):
    """
    Diffuse new backbones around a theozyme; results go to out_dir.

    spec           the RFD3 .json you just wrote
    output_folder  where the results should land
    n_designs      backbones in one batch

    The "input" in the spec points at a file on this machine, which does not
    exist on the GPU. The structures it names are read and sent along, and the
    spec is rewritten to refer to them by name, so you do not have to think
    about it.

    Returns output_folder, so the next cell can read straight from it.
    """
    load_token()
    import json
    import modal

    spec_path = Path(spec)
    out_dir = Path(output_folder)
    out_dir.mkdir(parents=True, exist_ok=True)

    spec = json.loads(spec_path.read_text())
    structures: dict[str, bytes] = {}
    for entry in spec.values():
        src = entry.get("input")
        if not src:
            continue
        f = Path(src)
        if not f.is_absolute():
            f = (spec_path.parent / f).resolve()
        if not f.exists():
            raise FileNotFoundError(f"the spec points at {src}, which is not there")
        structures[f.name] = f.read_bytes()
        entry["input"] = f.name          # the GPU sees it beside the spec

    t0 = time.time()
    files = modal.Function.from_name(RFD3_APP, "design").remote(
        json.dumps(spec), structures, n_designs
    )

    for rel, blob in files.items():
        f = out_dir / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(blob)

    print(f"{spec_path.name}: {time.time() - t0:.0f} s, {len(files)} files")
    return out_dir


def _send_md(system, integrator, topology, positions, output_folder,
             equil_ps, prod_ns, save_ps, minimise):
    """Ship one simulation to the GPU and bring every file it wrote back."""
    load_token()
    import io as _io

    import modal
    import openmm
    import openmm.app as _app

    out_dir = Path(output_folder)
    out_dir.mkdir(parents=True, exist_ok=True)

    buf = _io.StringIO()
    _app.PDBFile.writeFile(topology, positions, buf)

    t0 = time.time()
    files = modal.Function.from_name(MD_APP, "simulate").remote(
        openmm.XmlSerializer.serialize(system),
        openmm.XmlSerializer.serialize(integrator),
        buf.getvalue().encode(),
        equil_ps,
        prod_ns,
        save_ps,
        minimise,
    )

    for rel, blob in files.items():
        f = out_dir / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(blob)

    print(f"{prod_ns} ns: {time.time() - t0:.0f} s, {len(files)} files")
    return out_dir


def run_md(system, integrator, topology, positions, output_folder,
           equil_ps: int = 100, prod_ns: float = 5.0, save_ps: int = 10):
    """
    Heat and run on a cloud GPU. The positions must already be minimised.

    Use this when the notebook minimised for itself and the students watched
    the energy come down. For the GPU to do that part too, use run_min_md.

    Returns output_folder, so the analysis cells can read straight from it.
    """
    return _send_md(system, integrator, topology, positions, output_folder,
                    equil_ps, prod_ns, save_ps, minimise=False)


def run_min_md(system, integrator, topology, positions, output_folder,
               equil_ps: int = 100, prod_ns: float = 5.0, save_ps: int = 10):
    """
    Minimise, heat and run on a cloud GPU, from the solvated system.

    Minimising on the card takes seconds where the same thing on this machine
    takes minutes. The energy trace comes back in _md_log.txt.

    Returns output_folder, so the analysis cells can read straight from it.
    """
    return _send_md(system, integrator, topology, positions, output_folder,
                    equil_ps, prod_ns, save_ps, minimise=True)
