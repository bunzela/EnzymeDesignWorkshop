GENERAL
Harmonize all files with the script
Setup instructions via GitHub
README still a placeholder
Remove AI-sounding wording throughout
Two sets of exam questions, 20 points each
Presentation topics and literature
Hands-on room, still XXX in the script

SCRIPT
Tool overview table says Amber for dynamics; Day 6 is OpenMM
Fill the empty Overview and Tasks sections for Days 3 to 9
Replace the placeholder figure captions
Add the Day 10 format (10 min per student, 5 on a method, 5 on own work) and the VR session

INPUT FILES TO SUPPLY
Structures/ksi_holo_relaxed.pdb -> Days 4, 5, 7
Backbones/*.pdb -> Day 8
MD/*.pdb -> Day 9, one per handed-over design, plus a wild-type KSI run for comparison
design_rosetta.pdb -> Days 6, 8
design_mpnn.pdb -> Days 6, 8
Backup_Files/<Notebook_name>/ -> fallback outputs for every notebook

DAYS
Development runs on Raven and moves to MaRC3a later, so every day needs checking on both.

Day 1 -> check runs on MaRC3a (Raven is fine)
Day 1 -> ADRIAN: target image of holo KSI with the catalytic distances measured, for students to reproduce
Day 1 -> ADRIAN: 23 screenshots; slots marked in the notebook as [Screenshot N: ...]
Day 1 -> section 2, PyMOL, is tagged in the notebook as needing rework
Day 2 -> check runs on Raven / MaRC3a
Day 2 -> E3 predicts Y16F but the script says D40N; decide which
Day 3 -> check runs on Raven / MaRC3a
Day 4 -> check runs on Raven / MaRC3a
Day 4 -> verify the FastDesign import path and per-run timing; does a batch of 10 fit the session
Day 5 -> check runs on Raven / MaRC3a
Day 5 -> confirm MPNN_ENV + MPNN_DIR in section 0
Day 5 -> verify LigandMPNN flag names (--redesigned_residues, --batch_size) and the FASTA header fields
Day 5 -> does LigandMPNN accept the relaxed holo PDB with ASH103 renamed to ASP
Day 6 -> check runs on Raven / MaRC3a; GPU run, and whether 5 ns fits a session
Day 7 -> check runs on Raven / MaRC3a
Day 7 -> confirm RFD3_ENV
Day 7 -> confirm the exact format of diffused_index_map, and --fixed_residues vs --redesigned_residues
Day 8 -> check runs on Raven / MaRC3a
Day 8 -> confirm Input_Files/Backbones/*.pdb naming, and whether the backbones contain EQU
Day 8 -> confirm RFd3 keeps motif residue identities (the motif is found as the non-glycine residues)
Day 8 -> verify the LigandMPNN --pack_side_chains output folder
Day 8 -> decide where students upload the handover folder by 15:00
Day 9 -> check runs on Raven / MaRC3a
Day 9 -> supply the trajectories, including a wild-type run so the numbers have a comparison

AT THE VERY END
Distribute the presentation topics in the Day 2 lecture (6 method days across 8 students)
Strip all outputs: jupyter nbconvert --clear-output --inplace
Split every notebook into a student version and a solution version (one pass, since each TODO cell is
followed directly by its solution)
