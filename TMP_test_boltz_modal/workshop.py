"""
Helpers for the workshop notebooks.

The Marburg Jupyter has no GPU, so the heavy calculations run on one in the
cloud that exists only for the length of the call. That is all plumbing, and
it lives here rather than in the notebooks:

    from workshop import run_boltz
    run_boltz(apo_yaml, WORK / "out_apo")
"""

import time
from pathlib import Path

APP = "enzyme-workshop-boltz"


def run_boltz(yaml_path, out_dir, samples: int = 1):
    """
    Predict a structure with Boltz-2 and write the results into out_dir.

    yaml_path  the .yaml you just wrote
    out_dir    where the results should land; created if it does not exist
    samples    how many structures to generate (default 1)

    Returns out_dir, so the next cell can read straight from it.
    """
    import modal

    yaml_path = Path(yaml_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    files = modal.Function.from_name(APP, "predict").remote(
        yaml_path.read_text(), samples
    )

    for rel, blob in files.items():
        f = out_dir / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(blob)

    print(f"{yaml_path.name}: {time.time() - t0:.0f} s, {len(files)} files")
    return out_dir
