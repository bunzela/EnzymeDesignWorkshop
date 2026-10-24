General
Harmonize all files + Script file
Make Setup instructions via GitHub
Remove "AIglish" English AI wording stuff
README -> replace placeholder
Script -> Amber -> OpenMM in tool overview table
Script -> fill Overview + Tasks Days 3-9, figure captions
Script -> hands-on room (still XXX)
Backup_Files -> fallbacks for every notebook
Exam questions -> 2 sets, 20 points each
Presentations -> topics + literature
Campaigns -> ligand set + scaffolds + parameters per team

Input files to supply (rule: no cross-day handoffs, same name, in Input_Files)
Structures/ksi_holo_relaxed.pdb -> Day 4 section 1
design_rosetta.pdb -> Days 5, 6, 8
design_mpnn.pdb -> Days 6, 8

Parameters
EQU charges -> +1, should be -1 -> antechamber -nc -1 -at gaff2
EQU.frcmod -> parmchk2 -s gaff2
EQU.xml + EQU_residue.xml -> rerun make_equ_openmm.ipynb, GAFF_VERSION gaff-2.11
EQU.params -> rebuild from new mol2, check charge sum -1 + atom names
make_equ_openmm.ipynb -> run section 6 OpenMM check on MaRC3a
make_equ_openmm.py -> delete once notebook is in

Days
Day 1 -> concept; plan last, once Days 2-9 fix which skills are needed
Day 2 -> done in principle; check if it runs
Day 2 -> 2 predictions core, 3 in extras; E3 is Y16F but script/notes said D40N -> decide which
Day 2 -> assign presentation topics here (after Day 1 intro lecture); Day 1 not a topic
Day 2 -> decide how 6 method days (2-7) split across 8 students
Day 3 -> halfway done, currently working on "3. Minimize the structure" -> Need to compare per residue energies in PyMOL
Day 3 -> rerun binding energies after EQU charge fix
Day 4 -> drafted; uses FastDesign, catalytic residues fixed, oxyanion hole checked in PyMOL
Day 4 -> verify FastDesign import + per-run timing on MaRC3a; confirm 10 designs fit the session
Day 4 -> rerun after EQU charge fix
Day 5 -> drafted; LigandMPNN only, no ProteinMPNN, no comparison
Day 5 -> packs side chains too, so a structure comes back; introduces what Day 8 chains into Rosetta
Day 5 -> CONFIRM MPNN_ENV + MPNN_DIR in section 0 (currently ligandmpnn + /opt/LigandMPNN)
Day 5 -> verify LigandMPNN flag names (--redesigned_residues, --batch_size) + FASTA header fields
Day 5 -> ASH103 renamed to ASP for MPNN only; check MPNN accepts the relaxed holo PDB
Day 5 -> funnel: 30 sequences ranked, Boltz-2 on top 3 (N_PREDICT knob, up to 5)
Day 6 -> drafted; test on MaRC3a GPU, 5 ns timing, rerun after EQU charge fix
Day 7 -> concept
Day 8 -> drafted; toolbox of 4 runnable blocks, strategy first, log, handover folder
Day 8 -> motif now detected per backbone as the non-glycine residues; CONFIRM RFd3 keeps motif identities
Day 8 -> CONFIRM Input_Files/Backbones/*.pdb naming; do backbones contain EQU?
Day 8 -> verify LigandMPNN --pack_side_chains output path (packed/) for feeding into FastDesign
Day 8 -> decide where students upload the handover folder by 15:00
Day 8 -> de novo from Day 7 RFd3 backbones; switch freely Rosetta FastDesign <-> LigandMPNN, evaluate with Boltz-2
Day 8 -> encourage going rogue; strategy written down first; backbones are NOT sequences yet
Day 8 -> NO MD on Day 8; instructors run MD offline overnight for Day 9
Day 8 -> students must report what they did, in a form the instructors can act on by 15:00
Day 8 -> documenting the process is key input for the Friday presentation
Day 9 -> concept
Day 10 -> no notebook needed
Day 10 -> format: 10 min per student = 5 min on a method from an earlier day + 5 min on own design work
Day 10 -> ADRIAN: add presentation format to the script documents
