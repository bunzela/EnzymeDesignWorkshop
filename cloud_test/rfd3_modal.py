"""
rfd3_modal.py -- run RFdiffusion3 on an on-demand cloud GPU.

Deploy once:

    modal deploy rfd3_modal.py

The checkpoints are several GB, so they live in a Modal volume rather than in
the image: the first call downloads them, every later call finds them there.
"""

import modal

CKPT_DIR = "/cache/rfd3"

image = (
    # rc-foundry declares Requires-Python >=3.12; on 3.11 the install fails
    # outright and the image build dies.
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git")
    .run_commands(
        "pip install --upgrade pip",
        "pip install 'rc-foundry[rfd3]'",
    )
)

cache = modal.Volume.from_name("rfd3-cache", create_if_missing=True)

app = modal.App("enzyme-workshop-rfd3")


@app.function(
    image=image,
    gpu="A10G",              # 24 GB; bump to "A100" if a big design runs out
    volumes={"/cache": cache},
    timeout=3600,
    scaledown_window=120,
)
def design(
    spec_json: str,
    structures: dict[str, bytes],
    n_designs: int = 8,
) -> dict[str, bytes]:
    """
    Diffuse backbones around a theozyme and hand back everything written.

    spec_json   the RFD3 input JSON, as text. Its "input" fields name files by
                basename only -- the caller's paths do not exist here.
    structures  {basename: bytes} for every file the spec refers to
    n_designs   backbones in one batch (diffusion_batch_size)
    """
    import os
    import subprocess
    import tempfile
    from pathlib import Path

    # foundry searches this before ~/.foundry/checkpoints
    os.environ["FOUNDRY_CHECKPOINT_DIRS"] = CKPT_DIR
    Path(CKPT_DIR).mkdir(parents=True, exist_ok=True)

    # First call pays for the download; later calls find it on the volume.
    if not any(Path(CKPT_DIR).rglob("*.pt")):
        print("downloading RFD3 checkpoints (first call only) ...", flush=True)
        got = subprocess.run(
            ["foundry", "install", "rfd3", "--checkpoint-dir", CKPT_DIR],
            capture_output=True, text=True,
        )
        if got.returncode != 0:
            raise RuntimeError(f"checkpoint download failed:\n{got.stderr[-3000:]}")
        cache.commit()

    work = Path(tempfile.mkdtemp())
    for name, blob in structures.items():
        (work / name).write_bytes(blob)

    spec_file = work / "spec.json"
    spec_file.write_text(spec_json)
    out_dir = work / "out"

    cmd = [
        "rfd3", "design",
        f"out_dir={out_dir}",
        f"inputs={spec_file}",
        f"diffusion_batch_size={n_designs}",
        "n_batches=1",
        "skip_existing=False",
        "prevalidate_inputs=True",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=work)

    if proc.returncode != 0:
        raise RuntimeError(
            f"RFdiffusion3 failed (exit {proc.returncode})\n"
            f"--- stderr ---\n{proc.stderr[-4000:]}\n"
            f"--- stdout ---\n{proc.stdout[-2000:]}"
        )

    results: dict[str, bytes] = {}
    if out_dir.exists():
        for f in sorted(out_dir.rglob("*")):
            if f.is_file():
                results[str(f.relative_to(out_dir))] = f.read_bytes()

    if not results:
        raise RuntimeError(f"RFdiffusion3 wrote no output.\nstdout:\n{proc.stdout[-2000:]}")

    results["_rfd3_stdout.txt"] = proc.stdout.encode()
    return results
