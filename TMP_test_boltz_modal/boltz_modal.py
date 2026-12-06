"""
boltz_modal.py -- run Boltz-2 on a GPU that exists only while a prediction runs.

The Marburg Jupyter has everything the workshop needs except a GPU. This sends
one prediction to a GPU in the cloud, waits for it, brings the output files
back, and lets the machine shut itself down. Nobody queues behind anybody, and
there is no box to keep running between sessions.

Deploy once, from a machine with a browser (not the Marburg Jupyter -- the
token step opens one):

    pip install modal
    modal token new
    modal deploy boltz_modal.py
    modal run boltz_modal.py        # smoke test: predicts apo KSI

After that nobody runs this file again; boltz_test_cloud.ipynb calls it.

Cost: a KSI prediction is well under a minute on an A10G, billed by the
second, so a session's worth of predictions is a few cents.
"""

import modal

# Pinned so a student in week two gets the same Boltz as a student in week one.
BOLTZ_VERSION = "2.0.3"

image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(f"boltz=={BOLTZ_VERSION}")
)

# Model weights are ~1 GB and would otherwise be downloaded on every single
# call. The volume keeps them between runs; only the first prediction pays.
cache = modal.Volume.from_name("boltz-cache", create_if_missing=True)

app = modal.App("enzyme-workshop-boltz")


@app.function(
    image=image,
    gpu="A10G",                  # 24 GB, ample for Boltz and cheap
    volumes={"/cache": cache},
    timeout=1800,                # a stuck prediction dies rather than billing
    scaledown_window=120,        # stay warm 2 min, so a rerun skips cold start
)
def predict(
    yaml_text: str,
    extra_files: dict[str, bytes] | None = None,
    diffusion_samples: int = 1,
) -> dict[str, bytes]:
    """
    Run one `boltz predict` and hand back every file it wrote.

    yaml_text   the input YAML, as text rather than a path -- the caller's
                filesystem does not exist here
    extra_files anything the YAML refers to, by the name it refers to
    returns     {relative path: bytes} for everything under the output dir
    """
    import os
    import subprocess
    import tempfile
    from pathlib import Path

    # Keep weights on the volume rather than in the ephemeral container.
    os.environ["BOLTZ_CACHE"] = "/cache/boltz"
    Path("/cache/boltz").mkdir(parents=True, exist_ok=True)

    work = Path(tempfile.mkdtemp())
    yaml_path = work / "input.yaml"
    yaml_path.write_text(yaml_text)

    for name, blob in (extra_files or {}).items():
        target = work / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(blob)

    out_dir = work / "out"

    cmd = [
        "boltz", "predict", str(yaml_path),
        "--use_msa_server",
        "--out_dir", str(out_dir),
        "--diffusion_samples", str(diffusion_samples),
        # Turn off the fast kernels for the triangular updates: they ship only
        # in the [cuda] extra and break on a mismatched CUDA. Plain PyTorch is
        # ~2x slower and numerically identical.
        #
        # The flag is NAMED DIFFERENTLY ACROSS VERSIONS -- it is --no_trifast in
        # 2.0.3 and --no_kernels on the cluster build. That is why BOLTZ_VERSION
        # above is pinned: change the pin and check this flag still exists with
        #     boltz predict --help
        "--no_trifast",
    ]

    proc = subprocess.run(cmd, capture_output=True, text=True)

    # Persist any newly downloaded weights for the next caller.
    cache.commit()

    if proc.returncode != 0:
        # Fail loudly here rather than letting the caller die several cells
        # later on a missing JSON file.
        raise RuntimeError(
            f"boltz predict failed (exit {proc.returncode})\n"
            f"--- stderr ---\n{proc.stderr[-4000:]}\n"
            f"--- stdout ---\n{proc.stdout[-2000:]}"
        )

    results: dict[str, bytes] = {}
    if out_dir.exists():
        for f in sorted(out_dir.rglob("*")):
            if f.is_file():
                results[str(f.relative_to(out_dir))] = f.read_bytes()

    if not results:
        raise RuntimeError(f"boltz wrote no output.\nstdout:\n{proc.stdout[-2000:]}")

    # The log is useful when a prediction looks odd.
    results["_boltz_stdout.txt"] = proc.stdout.encode()
    return results


# The real 131-residue KSI sequence, taken from Input_Files/Structures/
# ksi_apo_model_0.cif. Tyr16, Asp40 and Asp103 are in the expected places.
KSI_SEQUENCE = (
    "MNLPTAQEVQGLMARYIELVDVGDIEAIVQMYADDATVEDPFGQPPIHGREQIAAFYRQG"
    "LGGGKVRACLTGPVRASHNGCGAMPFRVEMVWNGQPCALDVIDVMRFDEHGRIQTMQAYW"
    "SEVNLSVREPQ"
)

APO_YAML = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {KSI_SEQUENCE}
"""


@app.local_entrypoint()
def smoke() -> None:
    """`modal run boltz_modal.py` -- checks the deployment end to end."""
    files = predict.remote(APO_YAML, None, 1)
    print(f"{len(files)} files returned:")
    for k in sorted(files):
        print(f"  {k:60} {len(files[k]):>9,} bytes")
