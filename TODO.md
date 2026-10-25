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
Structures/ksi_holo_relax_1.pdb -> Day 4, one of the five FastRelax runs from Day 3
Structures/ksi_holo_min.pdb -> now unused, Days 5 to 7 go back to the Boltz-2 model; delete or keep?
Backbones/*.pdb -> Day 8
MD/*.pdb -> Day 9, one per handed-over design, plus a wild-type KSI run for comparison
design_rosetta.pdb -> Days 6, 8
design_mpnn.pdb -> Days 6, 8
Backup_Files/<Notebook_name>/ -> fallback outputs for every notebook

DAYS
Day 1 -> rework the PyMOL section, including the 23 screenshots and the target image of holo KSI
         with the catalytic distances measured
      -> check runs on MaRC3a

Day 2 -> E3 predicts Y16F but the script says D40N; decide which
      -> check runs on Raven / MaRC3a

Day 3 -> check runs on MaRC3a

Day 4 -> verify the FastDesign import path and per-run timing; does a batch of 10 fit the session
      -> check runs on Raven / MaRC3a

Day 5 -> confirm MPNN_ENV + MPNN_DIR in section 0
      -> verify LigandMPNN flag names (--redesigned_residues, --batch_size) and the FASTA header fields
      -> check runs on Raven / MaRC3a

Day 6 -> GPU run, and whether 5 ns fits a session
      -> check runs on Raven / MaRC3a

Day 7 -> confirm RFD3_ENV
      -> does RFd3 accept the PDB converted from the Boltz-2 mmCIF
      -> confirm the exact format of diffused_index_map, and --fixed_residues vs --redesigned_residues
      -> check runs on Raven / MaRC3a

Day 8 -> confirm Input_Files/Backbones/*.pdb naming, and whether the backbones contain EQU
      -> confirm RFd3 keeps motif residue identities (the motif is found as the non-glycine residues)
      -> verify the LigandMPNN --pack_side_chains output folder
      -> decide where students upload the handover folder by 15:00
      -> check runs on Raven / MaRC3a

Day 9 -> supply the trajectories, including a wild-type run so the numbers have a comparison
      -> check runs on Raven / MaRC3a

AT THE VERY END
Distribute the presentation topics in the Day 2 lecture (6 method days across 8 students)
Strip all outputs: jupyter nbconvert --clear-output --inplace
Split every notebook into a student version and a solution version (one pass, since each TODO cell is
followed directly by its solution)
