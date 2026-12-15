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

DAY3 = {
    '# TODO: load the holo model and look at its last residue': [
        (r'''holo = pyrosetta.pose_from_pdb(str(holo_pdb))           # hint: pyrosetta.pose_from_pdb(str(holo_pdb))''',
         r'''holo = ...              # hint: pyrosetta.pose_from_pdb(str(holo_pdb))'''),
    ],
    '# TODO: how many atoms do Asp40 and ASH103 have?': [
        (r'''n_asp40  = holo.residue(40).natoms()             # hint: holo.residue(40).natoms()
n_ash103 = holo.residue(103).natoms()            # hint: same idea for residue 103''',
         r'''n_asp40  = ...          # hint: holo.residue(40).natoms()
n_ash103 = ...          # hint: same idea for residue 103'''),
    ],
    '# TODO: score the holo model': [
        (r'''holo_score = scorefxn(holo)                       # hint: a score function is called like a function, scorefxn(holo)''',
         r'''holo_score = ...         # hint: a score function is called like a function, scorefxn(holo)'''),
    ],
    '# TODO: which five residues have the highest energy?': [
        (r'''worst5 = np.argsort(per_res)[::-1][:5] + 1      # hint:''',
         r'''worst5 = ...            # hint:'''),
    ],
    '# TODO: minimize the holo model': [
        (r'''holo_min = holo.clone()                         # hint: start from a copy, holo.clone()
minimizer.apply(holo_min)                       # hint: minimizer.apply(holo_min)''',
         r'''holo_min = ...          # hint: start from a copy, holo.clone()
...                     # hint: minimizer.apply(holo_min)'''),
    ],
    '# TODO: compute the binding energy': [
        (r'''binding_energy = complex_score - protein_score - ligand_score   # hint:''',
         r'''binding_energy = ...    # hint:'''),
    ],
    '# TODO: load the apo model, then score it against the protein half of the complex': [
        (r'''apo = pyrosetta.pose_from_pdb(str(WORK / "ksi_apo.pdb"))    # hint: pyrosetta.pose_from_pdb(...)
protein_pred = holo.split_by_chain(1)           # hint: the protein as predicted with the ligand''',
         r'''apo = ...               # hint: pyrosetta.pose_from_pdb(str(WORK / "ksi_apo.pdb"))
protein_pred = ...      # hint: the protein as predicted with the ligand, holo.split_by_chain(1)'''),
    ],
    '# TODO: make Y16F and its wild type control, then compute both ΔΔG values': [
        (r'''wt16 = holo_min.clone()                         # hint: copy the D40N cell, then change 40 to 16, "D" to "Y" and "N" to "F"
mutate_residue(wt16, 16, "Y", 8.0, scorefxn)
minimizer.apply(wt16)

y16f = holo_min.clone()
mutate_residue(y16f, 16, "F", 8.0, scorefxn)
minimizer.apply(y16f)

wt16_protein = scorefxn(wt16.split_by_chain(1))
wt16_binding = scorefxn(wt16) - wt16_protein - scorefxn(wt16.split_by_chain(2))
y16f_protein = scorefxn(y16f.split_by_chain(1))
y16f_binding = scorefxn(y16f) - y16f_protein - scorefxn(y16f.split_by_chain(2))''',
         r'''wt16 = ...              # hint: copy the D40N cell, then change 40 to 16, "D" to "Y" and "N" to "F"
...'''),
    ],
    '# TODO: how much do the five runs differ from each other?': [
        (r'''total_mean, total_sd = np.mean(totals), np.std(totals, ddof=1)      # hint:''',
         r'''total_mean, total_sd = ..., ...     # hint:'''),
        (r'''bind_mean,  bind_sd  = np.mean(binds), np.std(binds, ddof=1)        # hint:''',
         r'''bind_mean,  bind_sd  = ..., ...     # hint:'''),
    ],
    '# TODO: measure Asp103 the same way, taking whichever of OD1 and OD2 is closer': [
        (r'''    asp103 = min(model["A"][103][name] - o for name in ("OD1", "OD2") for o in lig_O)   # hint: see above''',
         r'''    asp103 = ...        # hint: min(model["A"][103][name] - o for name in ("OD1", "OD2") for o in lig_O)'''),
    ],
    '# TODO: minimize the crystal structure and compare it with the minimized Boltz-2 model': [
        (r'''xtal_min = xtal.clone()                         # hint: start from a copy, xtal.clone()
minimizer.apply(xtal_min)                       # hint: minimizer.apply(xtal_min)''',
         r'''xtal_min = ...          # hint: start from a copy, xtal.clone()
...                     # hint: minimizer.apply(xtal_min)'''),
    ],
    '# TODO: which five residues hold equilenin most strongly?': [
        (r'''best5 = np.argsort(contact)[:5] + 1             # hint:''',
         r'''best5 = ...             # hint:'''),
    ],
}

DAY4 = {
    '# TODO: how far from the ligand should design reach?': [
        (r'''SHELL = 6.0             # hint: 6.0 is a tight pocket, 8.0 a generous one''',
         r'''SHELL = ...             # hint: 6.0 is a tight pocket, 8.0 a generous one'''),
    ],
    '# TODO: which positions did design change?': [
        (r'''mutations = [f"{start.sequence()[i-1]}{i}{design1.sequence()[i-1]}"
             for i in design_positions if start.sequence()[i-1] != design1.sequence()[i-1]]   # hint: compare the two sequences at each i''',
         r'''mutations = [f"..."
             for i in design_positions if ...]   # hint: compare the two sequences at each i'''),
    ],
    '# TODO: binding energy of the design': [
        (r'''design1_binding = scorefxn(design1) - scorefxn(design1.split_by_chain(1)) - scorefxn(design1.split_by_chain(2))   # hint: complex minus protein minus equilenin''',
         r'''design1_binding = ...   # hint: complex minus protein minus equilenin'''),
    ],
    '# TODO: which design has the tightest binding?': [
        (r'''best = int(np.argmin(binds))    # hint: the position of the smallest value in binds''',
         r'''best = ...                      # hint: the position of the smallest value in binds'''),
    ],
    '# TODO: read pTM and ipTM for each predicted design': [
        (r'''    conf      = json.loads(conf_file.read_text())      # hint: json.loads(conf_file.read_text()), as on Day 2''',
         r'''    conf      = ...                                   # hint: json.loads(conf_file.read_text()), as on Day 2'''),
    ],
    '# TODO: did generation 2 improve, and did it find anything new?': [
        (r'''new_muts  = set().union(*gen2_muts) - gen1_muts     # hint: everything generation 2 found, minus everything generation 1 found''',
         r'''new_muts  = ...                                     # hint: everything generation 2 found, minus everything generation 1 found'''),
    ],
}

DAY5 = {
    '# TODO: which residues must LigandMPNN not touch?': [
        (r"""CATALYTIC = [16, 40, 103]   # hint: [16, 40, 103], the three catalytic residues""",
         r"""CATALYTIC = ...             # hint: [16, 40, 103], the three catalytic residues"""),
    ],
    '# TODO: build one row per design, then sort so the most confident comes first': [
        (r"""    rows.append((int(f["id"]), float(f["overall_confidence"]), float(f["ligand_confidence"]), muts, s))""",
         r"""    rows.append(...)   # hint: one tuple: (id, overall_confidence, ligand_confidence, muts, s)"""),
        (r"""rows.sort(key=lambda r: -r[1])      # hint: key=lambda r: -r[1] puts the highest overall_confidence first""",
         r"""rows.sort(...)                      # hint: key=lambda r: -r[1] puts the highest overall_confidence first"""),
    ],
    '# TODO: which prediction is the most convincing?': [
        (r"""best = max(predicted, key=lambda p: p[3]["iptm"])       # hint: the highest ipTM""",
         r"""best = ...                                              # hint: the highest ipTM"""),
    ],
    '# TODO: does a design that MPNN liked fold back better?': [
        (r"""mpnn_conf = np.array([m[0] for m in mine])
iptm      = np.array([m[1] for m in mine])
ptm       = np.array([m[2] for m in mine])   # hint: one array per column of mine""",
         r"""mpnn_conf = ...
iptm      = ...
ptm       = ...                              # hint: one array per column of mine"""),
    ],
}


DAY6 = {
    '# TODO: run MD of best designs from Rosetta and MPNN design campaign!': [
    ],
    '# TODO: count the water molecules and the ions': [
        (r'''n_water    = residue_names.count("HOH")     # hint: residue_names.count("HOH")''',
         r'''n_water    = ...                            # hint: residue_names.count("HOH")'''),
        (r'''n_sodium   = residue_names.count("NA")      # hint: residue_names.count("NA")''',
         r'''n_sodium   = ...                            # hint: residue_names.count("NA")'''),
        (r'''n_chloride = residue_names.count("CL")      # hint: residue_names.count("CL")''',
         r'''n_chloride = ...                            # hint: residue_names.count("CL")'''),
    ],
    '# TODO: calculate the RMSF of every Cα atom': [
        (r'''rmsf = md.rmsf(traj, traj, 0, atom_indices=ca) * 10    # hint: md.rmsf(traj, traj, 0, atom_indices=ca) * 10''',
         r'''rmsf = ...                                             # hint: md.rmsf(traj, traj, 0, atom_indices=ca) * 10'''),
    ],
    '# TODO: plot the pLDDT of the Boltz-2 model along the sequence': [
        (r'''plddt = [residue["CA"].get_bfactor() for residue in chain]     # hint: [residue["CA"].get_bfactor() for residue in chain]''',
         r'''plddt = ...                                                    # hint: [residue["CA"].get_bfactor() for residue in chain]'''),
    ],
    '# TODO: measure the same distance for Asp103, whose proton sits on OD2': [
        (r'''o_asp = traj.topology.select("protein and resSeq 103 and name OD2")[0]  # hint: traj.topology.select("protein and resSeq 103 and name OD2")[0]''',
         r'''o_asp = ...                                                             # hint: traj.topology.select("protein and resSeq 103 and name OD2")[0]'''),
        (r'''d_asp = md.compute_distances(traj, [[o_asp, o_lig]])[:, 0] * 10         # hint: the same as d_tyr, with o_asp''',
         r'''d_asp = ...                                                             # hint: the same as d_tyr, with o_asp'''),
    ],
    '# TODO: list the runs you want to compare': [
    ],
    '# TODO: compare the first and the second half of the run': [
        (r'''second_half = d_tyr[half:]  # hint: d_tyr[half:]''',
         r'''second_half = ...           # hint: d_tyr[half:]'''),
    ],
}




DAY7 = {
    '# TODO: how long may the new protein be? KSI itself is 131 residues.': [
        (r'''LENGTH = "120-150"      # hint: "120-150" gives RFdiffusion3 room without inviting a huge protein''',
         r'''LENGTH = ...            # hint: "120-150" gives RFdiffusion3 room without inviting a huge protein'''),
    ],
    '# TODO: keep only the backbones that reproduced the theozyme and have a clean chain': [
        (r'''keep = [r for r in rows if r["insertion"] < 0.5 and r["breaks"] == 0]  # hint: filter on insertion and breaks''',
         r'''keep = [r for r in rows if r["XXX"] < 10 and r["YYY"] == 1 and ...]  # hint: adjust the conditions in this list to do the filtering!'''),
    ],
    '# TODO: which backbone deserves the sequence? keep[0] is the first that survived, not the best one': [
        (r'''CHOSEN = min(keep, key=lambda r: r["insertion"])     # hint: min(keep, key=lambda r: r["insertion"])''',
         r'''CHOSEN = ...                                         # hint: min(keep, key=lambda r: r["insertion"])'''),
    ],
    '# TODO: how many backbones do you carry through?': [
        (r'''N_CHECK = 3             # hint: 3 gives you a spread without eating the morning''',
         r'''N_CHECK = ...           # hint: 3 gives you a spread without eating the morning'''),
    ],
}


# Day 8 is the campaign: it hands the students a toolbox rather than exercises, so it has
# no TODO cells. Its student version is the solutions notebook without the instructor test.
DAY8 = {}


BUILDS = [
    ("Day1_Introduction_to_Python_and_PyMOL_MPI_solutions.ipynb", "Day1_Introduction_to_Python_and_PyMOL_MPI.ipynb", DAY1),
    ("Day1_Introduction_to_Python_and_PyMOL_UMR_solutions.ipynb", "Day1_Introduction_to_Python_and_PyMOL_UMR.ipynb", DAY1),
    ("Day2_Protein_structure_prediction_MPI_solutions.ipynb",     "Day2_Protein_structure_prediction_MPI.ipynb",     DAY2_MPI),
    ("Day2_Protein_structure_prediction_UMR_solutions.ipynb",     "Day2_Protein_structure_prediction_UMR.ipynb",     DAY2_UMR),
    ("Day3_Physics_based_structure_analysis_MPI_solutions.ipynb", "Day3_Physics_based_structure_analysis_MPI.ipynb", DAY3),
    ("Day3_Physics_based_structure_analysis_UMR_solutions.ipynb", "Day3_Physics_based_structure_analysis_UMR.ipynb", DAY3),
    ("Day4_Physics_based_sequence_design_MPI_solutions.ipynb",   "Day4_Physics_based_sequence_design_MPI.ipynb",   DAY4),
    ("Day4_Physics_based_sequence_design_UMR_solutions.ipynb",   "Day4_Physics_based_sequence_design_UMR.ipynb",   DAY4),
    ("Day5_Deep_learning_sequence_design_MPI_solutions.ipynb",   "Day5_Deep_learning_sequence_design_MPI.ipynb",   DAY5),
    ("Day5_Deep_learning_sequence_design_UMR_solutions.ipynb",   "Day5_Deep_learning_sequence_design_UMR.ipynb",   DAY5),
    ("Day6_Enzyme_dynamics_MPI_solutions.ipynb",                 "Day6_Enzyme_dynamics_MPI.ipynb",                 DAY6),
    ("Day6_Enzyme_dynamics_UMR_solutions.ipynb",                 "Day6_Enzyme_dynamics_UMR.ipynb",                 DAY6),
    ("Day7_De_novo_backbone_design_MPI_solutions.ipynb",         "Day7_De_novo_backbone_design_MPI.ipynb",         DAY7),
    ("Day7_De_novo_backbone_design_UMR_solutions.ipynb",         "Day7_De_novo_backbone_design_UMR.ipynb",         DAY7),
    ("Day8_Campaign_initial_design_MPI_solutions.ipynb",         "Day8_Campaign_initial_design_MPI.ipynb",         DAY8),
    ("Day8_Campaign_initial_design_UMR_solutions.ipynb",         "Day8_Campaign_initial_design_UMR.ipynb",         DAY8),
]


INSTRUCTOR = "## INSTRUCTOR TEST"


def drop_instructor_section(nb):
    """Everything from the instructor heading to the end of the notebook is ours, not the students'."""
    heads = [i for i, c in enumerate(nb["cells"]) if "".join(c["source"]).startswith(INSTRUCTOR)]
    if len(heads) > 1:
        sys.exit(f"{len(heads)} instructor sections, expected at most 1")
    if heads:
        del nb["cells"][heads[0]:]
    return len(heads)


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
    cut = drop_instructor_section(nb)
    for c in nb["cells"]:
        if c["cell_type"] == "code":
            c["outputs"], c["execution_count"] = [], None
    if cut:
        print(f"{dst}: instructor test section removed")
    Path(dst).write_text(json.dumps(nb, indent=1, ensure_ascii=False) + ("\n" if raw.endswith("\n") else ""))
    print(f"{dst}: {len(todo)} exercises blanked")


if __name__ == "__main__":
    for src, dst, spec in BUILDS:
        build(src, dst, spec)
