"""
mpnn_modal.py -- run LigandMPNN on an on-demand cloud GPU.

Same shape as boltz_modal.py. Deploy once:

    modal deploy mpnn_modal.py

LigandMPNN is a git checkout rather than a package, so the repository and its
weights are baked into the image at build time. The build runs once; after that
every call starts from a ready image.
"""

import modal

REPO = "https://github.com/dauparas/LigandMPNN.git"
MPNN_DIR = "/opt/LigandMPNN"

image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "wget")
    .run_commands(
        f"git clone --depth 1 {REPO} {MPNN_DIR}",
        # Use the repo's own requirements. The numpy==1.23.5 pin in there is
        # load-bearing, not incidental: the vendored openfold calls np.int,
        # which numpy removed in 1.24, so anything newer dies on import with
        # "module 'numpy' has no attribute 'int'". torch==2.2.1 is pinned to
        # match. Installing these would be wrong on a machine that already had
        # a working torch, but this image is built from nothing.
        f"pip install -r {MPNN_DIR}/requirements.txt",
        # Not in requirements.txt, and run.py wants it.
        "pip install biopython",
        # get_model_params.sh takes the target directory as its one argument
        f"cd {MPNN_DIR} && bash get_model_params.sh {MPNN_DIR}/model_params",
    )
)

app = modal.App("enzyme-workshop-mpnn")


@app.function(image=image, gpu="A10G", timeout=900, scaledown_window=120)
def design(
    structure: bytes,
    filename: str,
    batch_size: int = 8,
    temperature: float = 0.1,
    redesigned_residues: str | None = None,
    fixed_residues: str | None = None,
) -> dict[str, bytes]:
    """
    Design sequences onto one structure and hand back everything written.

    structure            the .pdb or .cif, as bytes
    filename             its name, so the extension still tells the parser
                         which format it is
    batch_size           how many sequences to sample
    temperature          higher is more adventurous
    redesigned_residues  e.g. "A12 A15 A20" -- these are redesigned, rest fixed
    fixed_residues       e.g. "A16 A40" -- these are kept, rest redesigned

    Pass one of the two residue arguments, not both.
    """
    import subprocess
    import tempfile
    from pathlib import Path

    if redesigned_residues and fixed_residues:
        raise ValueError("pass redesigned_residues or fixed_residues, not both")

    work = Path(tempfile.mkdtemp())
    pdb = work / filename
    pdb.write_bytes(structure)
    out_dir = work / "out"

    cmd = [
        "python", f"{MPNN_DIR}/run.py",
        "--model_type", "ligand_mpnn",
        "--pdb_path", str(pdb),
        "--out_folder", str(out_dir),
        "--batch_size", str(batch_size),
        "--number_of_batches", "1",
        "--temperature", str(temperature),
        "--seed", "37",
        "--pack_side_chains", "1",
        "--number_of_packs_per_design", "1",
        "--checkpoint_ligand_mpnn", f"{MPNN_DIR}/model_params/ligandmpnn_v_32_010_25.pt",
    ]
    # One argument holding spaces, so it goes in whole rather than being split
    if redesigned_residues:
        cmd += ["--redesigned_residues", redesigned_residues]
    if fixed_residues:
        cmd += ["--fixed_residues", fixed_residues]

    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=MPNN_DIR)

    if proc.returncode != 0:
        raise RuntimeError(
            f"LigandMPNN failed (exit {proc.returncode})\n"
            f"--- stderr ---\n{proc.stderr[-4000:]}\n"
            f"--- stdout ---\n{proc.stdout[-2000:]}"
        )

    results: dict[str, bytes] = {}
    if out_dir.exists():
        for f in sorted(out_dir.rglob("*")):
            if f.is_file():
                results[str(f.relative_to(out_dir))] = f.read_bytes()

    if not results:
        raise RuntimeError(f"LigandMPNN wrote no output.\nstdout:\n{proc.stdout[-2000:]}")

    results["_mpnn_stdout.txt"] = proc.stdout.encode()
    return results


@app.local_entrypoint()
def smoke() -> None:
    """`modal run mpnn_modal.py` -- designs onto a tiny structure."""
    import urllib.request

    pdb = urllib.request.urlopen("https://files.rcsb.org/download/1OH0.pdb").read()
    files = design.remote(pdb, "1OH0.pdb", batch_size=2)
    print(f"{len(files)} files returned:")
    for k in sorted(files):
        print(f"  {k:60} {len(files[k]):>9,} bytes")
