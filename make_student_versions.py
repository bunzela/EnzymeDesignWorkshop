"""
Build the student notebooks from the solutions notebooks.

    python make_student_versions.py

Every exercise is a code cell that starts with a "# TODO:" line. For each one,
the tables below say which text of the solution is replaced, and by what. The
script stops if a solution no longer contains that text, so a student version
never silently drifts away from its solutions. After editing a solutions
notebook, run this, look at the diff, and commit both.
"""
import ast
import json
import sys
from pathlib import Path

DAY1 = {
    '# TODO: store the accession and print a sentence with it': [
        (r'''accession = "P07445"                                                # hint: a string, so it needs quotes
print(f"the target enzyme {protein} has the accession {accession}") # hint: put {accession} inside the string''',
         r'''accession = ...         # hint: a string, so it needs quotes
print(f"...")           # hint: put {accession} inside the string'''),
    ],
    '# TODO: print only Asp40, by its position in the list': [
        (r'''print(catalytic_residues[1])       # hint: the first item is 0, so the second is 1''',
         r'''print(catalytic_residues[...])     # hint: the first item is 0, so the second is...'''),
    ],
    '# TODO: how many amino acids are in this sequence?': [
        (r'''length = len(seq)       # hint: len(seq)''',
         r'''length = ...            # hint: len(seq)'''),
    ],
    '# TODO: the first twenty residues': [
        (r'''first_20 = seq[0:20]    # hint: a slice, seq[0:20]''',
         r'''first_20 = ...          # hint: a slice, seq[0:20]'''),
    ],
    '# TODO: count the tyrosines': [
        (r'''n_tyrosine = seq.count("Y")     # hint: seq.count("Y")''',
         r'''n_tyrosine = ...        # hint: seq.count("Y")'''),
    ],
    '# TODO: the residues at positions 16, 40 and 103': [
        (r'''res16  = seq[16 - 1]    # hint: seq[16 - 1]
res40  = seq[40 - 1]
res103 = seq[103 - 1]''',
         r'''res16  = ...            # hint: seq[16 - 1]
res40  = ...
res103 = ...'''),
    ],
    '# TODO: count the aspartates with a loop': [
        (r'''    if letter == "D":       # hint: compare letter with "D" using ==''',
         r'''    if ...:                 # hint: compare letter with "D" using =='''),
    ],
    '# TODO: fetch the crystal structure and write it to a file': [
        (r'''pdb_file.write_text(r.text)     # hint: pdb_file.write_text(r.text)''',
         r'''...                             # hint: pdb_file.write_text(r.text)'''),
    ],
    '# TODO: count protein atoms (labeled ATOM) and everything else (labeled HETATM: ligands and water)': [
        (r'''    if line.startswith("HETATM"):''',
         r'''    if ...:                     # hint: like the ATOM line above'''),
    ],
}

DAY2_MPI = {
    '# TODO: Make yaml file for holo structure prediction': [
        (r'''version: 1
sequences:
  - protein:
      id: A
      sequence: {seq}
''',
         r'''

...

'''),
    ],
    '# TODO: Get confidence metrics for apo structure': [
        (r'''conf_file = Path(WORK / "out_apo" / "boltz_results_ksi_apo" / "predictions" / "ksi_apo" / "confidence_ksi_apo_model_0.json")
conf = json.loads(conf_file.read_text())
print(conf_file.name)
for k, v in conf.items():
    if isinstance(v, (int, float)):
        print(f"{k:22} {v:.3f}")''',
         r'''
...'''),
    ],
    '# TODO: Adjust .yaml for dimer and tetramer': [
        (r'''id: [A, B]              # hint''',
         r'''id: ...                 # hint'''),
        (r'''id: [A, B, C, D]        # hint''',
         r'''id: ...                 # hint'''),
    ],
    '# TODO: Get pTM and ipTM values for monomer, dimer, and tetramer': [
        (r'''for out_name, run_name in [("out_apo", "ksi_apo"), ("out_dimer", "ksi_dimer"), ("out_tetramer", "ksi_tetramer")]:
    conf_file = Path(WORK / out_name / f"boltz_results_{run_name}" / "predictions" / run_name / f"confidence_{run_name}_model_0.json")
    conf      = json.loads(conf_file.read_text())
    print(f"{run_name:14} ptm {conf['ptm']:.3f}   protein_iptm {conf['protein_iptm']:.3f}")''',
         r'''
...'''),
    ],
    '# TODO: make .yaml': [
        (r'''version: 1
sequences:
  - protein:
      id: A
      sequence: {mutant_seq}
  - ligand:
      id: X
      ccd: EQU
''',
         r'''

...

'''),
    ],
    '# TODO: Get pTM and ipTM values for wild-type and mutant': [
        (r'''for out_name, run_name in [("out_holo", "ksi_holo"), ("out_y16f", "ksi_y16f")]:
    conf_file = Path(WORK / out_name / f"boltz_results_{run_name}" / "predictions" / run_name / f"confidence_{run_name}_model_0.json")
    conf      = json.loads(conf_file.read_text())
    print(f"{run_name:12} ptm {conf['ptm']:.3f}   iptm {conf['iptm']:.3f}")''',
         r'''
...'''),
    ],
    '# TODO: Run Boltz-2 with holo_yaml file': [
        (r'''out_dir = Path(WORK / "out_holo")
out_dir.mkdir(exist_ok=True, parents=True)
cmd = f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output boltz predict {holo_yaml} --out_dir {out_dir} \
                                                            --use_msa_server --diffusion_samples 1 --no_kernels"

t0 = time.time()
result = subprocess.run(cmd.split())
print(f"finished in {time.time()-t0:.0f} s")''',
         r'''out_dir = Path(WORK / "out_holo")

...

print(f"finished in {time.time()-t0:.0f} s")'''),
    ],
    '# TODO: Run Boltz-2 for dimer and tetramer': [
        (r'''out_dir = Path(WORK / "out_dimer")
out_dir.mkdir(exist_ok=True, parents=True)
cmd = f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output boltz predict {dimer_yaml} --out_dir {out_dir} \
                                                            --use_msa_server --diffusion_samples 1 --no_kernels"

t0 = time.time()
result = subprocess.run(cmd.split())
print(f"finished in {time.time()-t0:.0f} s")

out_dir = Path(WORK / "out_tetramer")
out_dir.mkdir(exist_ok=True, parents=True)
cmd = f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output boltz predict {tetramer_yaml} --out_dir {out_dir} \
                                                            --use_msa_server --diffusion_samples 1 --no_kernels"

t0 = time.time()
result = subprocess.run(cmd.split())
print(f"finished in {time.time()-t0:.0f} s")''',
         r'''out_dir = Path(WORK / "out_dimer")

...

print(f"finished in {time.time()-t0:.0f} s")

out_dir = Path(WORK / "out_tetramer")

...

print(f"finished in {time.time()-t0:.0f} s")'''),
    ],
    '# TODO: run Boltz-2 prediction': [
        (r'''out_dir = Path(WORK / "out_y16f")
out_dir.mkdir(exist_ok=True, parents=True)
cmd = f"{os.environ.get('CONDA_EXE', 'conda')} run -n boltz --no-capture-output boltz predict {mut_yaml} --out_dir {out_dir} \
                                                            --use_msa_server --diffusion_samples 1 --no_kernels"

t0 = time.time()
result = subprocess.run(cmd.split())
print(f"finished in {time.time()-t0:.0f} s")''',
         r'''out_dir = Path(WORK / "out_y16f")

...

print(f"finished in {time.time()-t0:.0f} s")'''),
    ],
}

DAY2_UMR = {
    '# TODO: Make yaml file for holo structure prediction': [
        (r'''version: 1
sequences:
  - protein:
      id: A
      sequence: {seq}
''',
         r'''

...

'''),
    ],
    '# TODO: Get confidence metrics for apo structure': [
        (r'''conf_file = Path(WORK / "out_apo" / "boltz_results_ksi_apo" / "predictions" / "ksi_apo" / "confidence_ksi_apo_model_0.json")
conf = json.loads(conf_file.read_text())
print(conf_file.name)
for k, v in conf.items():
    if isinstance(v, (int, float)):
        print(f"{k:22} {v:.3f}")''',
         r'''
...'''),
    ],
    '# TODO: Adjust .yaml for dimer and tetramer': [
        (r'''id: [A, B]              # hint''',
         r'''id: ...                 # hint'''),
        (r'''id: [A, B, C, D]        # hint''',
         r'''id: ...                 # hint'''),
    ],
    '# TODO: Get pTM and ipTM values for monomer, dimer, and tetramer': [
        (r'''for out_name, run_name in [("out_apo", "ksi_apo"), ("out_dimer", "ksi_dimer"), ("out_tetramer", "ksi_tetramer")]:
    conf_file = Path(WORK / out_name / f"boltz_results_{run_name}" / "predictions" / run_name / f"confidence_{run_name}_model_0.json")
    conf      = json.loads(conf_file.read_text())
    print(f"{run_name:14} ptm {conf['ptm']:.3f}   protein_iptm {conf['protein_iptm']:.3f}")''',
         r'''
...'''),
    ],
    '# TODO: make .yaml': [
        (r'''version: 1
sequences:
  - protein:
      id: A
      sequence: {mutant_seq}
  - ligand:
      id: X
      ccd: EQU
''',
         r'''

...

'''),
    ],
    '# TODO: Get pTM and ipTM values for wild-type and mutant': [
        (r'''for out_name, run_name in [("out_holo", "ksi_holo"), ("out_y16f", "ksi_y16f")]:
    conf_file = Path(WORK / out_name / f"boltz_results_{run_name}" / "predictions" / run_name / f"confidence_{run_name}_model_0.json")
    conf      = json.loads(conf_file.read_text())
    print(f"{run_name:12} ptm {conf['ptm']:.3f}   iptm {conf['iptm']:.3f}")''',
         r'''
...'''),
    ],
    '# TODO: Run Boltz-2 with holo_yaml file': [
        (r'''run_boltz(yaml=holo_yaml, output_folder=WORK / "out_holo")''',
         r'''run_boltz(yaml=..., output_folder=WORK / "out_holo")'''),
    ],
    '# TODO: Run Boltz-2 for dimer and tetramer': [
        (r'''run_boltz(yaml=dimer_yaml, output_folder=WORK / "out_dimer")

run_boltz(yaml=tetramer_yaml, output_folder=WORK / "out_tetramer")''',
         r'''run_boltz(yaml=..., output_folder=WORK / "out_dimer")

run_boltz(yaml=..., output_folder=WORK / "out_tetramer")'''),
    ],
    '# TODO: run Boltz-2 prediction': [
        (r'''run_boltz(yaml=mut_yaml, output_folder=WORK / "out_y16f")''',
         r'''run_boltz(yaml=..., output_folder=WORK / "out_y16f")'''),
    ],
}

BUILDS = [
    ("Day1_Introduction_to_Python_and_PyMOL_MPI_solutions.ipynb", "Day1_Introduction_to_Python_and_PyMOL_MPI.ipynb", DAY1),
    ("Day1_Introduction_to_Python_and_PyMOL_UMR_solutions.ipynb", "Day1_Introduction_to_Python_and_PyMOL_UMR.ipynb", DAY1),
    ("Day2_Protein_structure_prediction_MPI_solutions.ipynb",     "Day2_Protein_structure_prediction_MPI.ipynb",     DAY2_MPI),
    ("Day2_Protein_structure_prediction_UMR_solutions.ipynb",     "Day2_Protein_structure_prediction_UMR.ipynb",     DAY2_UMR),
]


def build(src, dst, spec):
    raw = Path(src).read_text()
    nb = json.loads(raw)
    todo = [c for c in nb["cells"] if c["cell_type"] == "code" and "".join(c["source"]).startswith("# TODO")]
    found = ["".join(c["source"]).splitlines()[0] for c in todo]
    if sorted(found) != sorted(spec):
        sys.exit(f"{src}: exercises changed\n  in notebook only: {set(found) - set(spec)}\n  in table only:    {set(spec) - set(found)}")
    for c in todo:
        s = "".join(c["source"])
        key = s.splitlines()[0]
        for old, new in spec[key]:
            if s.count(old) != 1:
                sys.exit(f"{src}: {key!r}: the solution no longer contains the text to replace")
            s = s.replace(old, new)
        ast.parse(s)                                    # the student cell must still be valid Python
        c["source"] = s.splitlines(keepends=True)
    for c in nb["cells"]:
        if c["cell_type"] == "code":
            c["outputs"], c["execution_count"] = [], None
    Path(dst).write_text(json.dumps(nb, indent=1, ensure_ascii=False) + ("\n" if raw.endswith("\n") else ""))
    print(f"{dst}: {len(todo)} exercises blanked")


if __name__ == "__main__":
    for src, dst, spec in BUILDS:
        build(src, dst, spec)
