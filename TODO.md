GENERAL
Harmonize the notebooks with each other
Setup instructions via GitHub
Remove AI-sounding wording throughout -> done for Days 3 to 7, still open for Days 8 and 9
Two sets of exam questions, 20 points each
Presentation topics and literature

INPUT FILES TO SUPPLY
Structures/ksi_holo_relax_1.pdb -> Day 4, one of the five FastRelax runs from Day 3
Structures/ksi_holo_min.pdb -> now unused, Days 5 to 7 go back to the Boltz-2 model; delete or keep?
Backbones/*.pdb -> Day 8
MD/*.pdb -> Day 9, one per handed-over design, plus a wild-type KSI run for comparison
design_rosetta.pdb -> Days 6, 8
design_mpnn.pdb -> Days 6, 8
Backup_Files/<Notebook_name>/ -> fallback outputs for every notebook

GENERATORS
make_umr_versions.py fails at Day 8 and so never reaches Day 9: both specs were written
    against the old notebooks and no longer match. Rewrite them, as was done for Day 7 on 15.12.
make_student_versions.py BUILDS stops at Day 7. Days 8 and 9 need entries and blanking pairs.

DAYS
Day 1 -> check runs on MaRC3a

Day 2 -> check runs on Raven / MaRC3a
      -> UMR version is hand-maintained and outside make_umr_versions.py

Day 3 -> check runs on MaRC3a

Day 4 -> verify the FastDesign import path and per-run timing; does a batch of 10 fit the session
      -> check runs on Raven / MaRC3a
      -> slide 10 of the deck has its two headings swapped; tell Daniel, or leave it

Day 5 -> MPI route has never been run end to end
      -> the Boltz call has no --no_kernels, unlike Days 2, 4, 7 and 8; settle whether it needs one
      -> check runs on Raven / MaRC3a

Day 6 -> MPI route never run end to end by us, though the class ran it 14.12
      -> check runs on Raven / MaRC3a

Day 7 -> DONE 15.12: MPI run end to end on Raven, all four versions released.
      -> RFD3_ENV is "rfd3"; RFd3 reads the PDB converted from the Boltz-2 mmCIF;
         diffused_index_map returns "A98"-style labels and --fixed_residues is the right flag.
      -> students must be able to traverse /u/bunzela/bin/LigandMPNN and read model_params/.
         Worked for Adrian; unverified for a student account.
      -> check runs on MaRC3a

Day 8 -> confirm Input_Files/Backbones/*.pdb naming, and whether the backbones contain EQU
      -> section 1 finds the motif as the non-glycine residues, but RFd3 writes a real sequence.
         Either strip the supplied backbones to poly-glycine, or ship their index maps.
      -> ASH_RESIDUE in 3.6 defaults to None, so every Asp stays charged. Say which one carries
         the proton, or have the notebook find it next to O1.
      -> verify the LigandMPNN --pack_side_chains output folder
      -> tell students where to send the designs they want simulated by Thursday noon
      -> UMR version and student versions do not exist yet
      -> check runs on Raven / MaRC3a

Day 9 -> supply the trajectories, including a wild-type run so the numbers have a comparison
      -> UMR version and student versions do not exist yet
      -> check runs on Raven / MaRC3a

AT THE VERY END
Distribute the presentation topics in the Day 2 lecture (6 method days across 8 students)
Strip all outputs: jupyter nbconvert --clear-output --inplace
Delete TEMP_STUDENT_VERSION_DO_NOT_USE_YET/, which is long stale
