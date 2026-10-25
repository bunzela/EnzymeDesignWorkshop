General
AT THE VERY END -> strip all outputs from every notebook (jupyter nbconvert --clear-output --inplace)
AT THE VERY END -> split every notebook into a student version and a solution version
AT THE VERY END -> student version = TODO cells with the blanks; solution version = the filled cells
AT THE VERY END -> every TODO cell is already followed directly by its solution, so it is one pass
Harmonize all files + Script file
PyMOL policy -> GUI only (menus/buttons/drag-in); spectrum is the one typed command; align via buttons
PyMOL policy -> all align/spectrum/fetch boxes in Days 2-9 now carry a note pointing at Day 1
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
EQU charges -> DONE. prepi, mol2, charge, xml all sum to -1; params -1.001 is 3-decimal rounding
EQU atom names -> DONE. all EQU.* carry the Boltz CCD names (C1..C27, O1, O26, H2..H27C)
EQU atom names -> mapping vs Boltz is now the identity, so the notebook needs no name translation
EQU.frcmod -> STILL GAFF 1.81, while prepi types include c5 and c6 which are GAFF2 -> parmchk2 -s gaff2
000_finalize_params.ipynb -> after that, switch GAFF_VERSION to gaff-2.11 and rerun
000_finalize_params.ipynb -> section 5 OpenMM check never run, no openmm in the authoring environment
make_equ_openmm.py -> delete, superseded by the notebook
Day 3 + Day 6 -> rerun now that the charges are right (binding energies, all of Day 6)

Days
Day 1 -> drafted; sections 0-8 Python, section 9 PyMOL (GUI only), E1 align
Day 1 -> ADRIAN: prepare the target image of holo KSI with measurements, students reproduce it
Day 1 -> ADRIAN: 23 screenshots, slots marked in the notebook as [Screenshot N: ...]
Day 1 -> teaches NO functions (def/class/while/try never used anywhere in Days 2-9)
Day 1 -> downloads 1OH0 with requests, so no later day needs PyMOL fetch
Day 1 -> check it runs: needs network for UniProt + RCSB from JupyterHub
Day 2 -> done in principle; check if it runs
Day 2 -> sequence exercise cells removed (now on Day 1); given cell prints length + residues 16/40/103
Day 2 -> 2 predictions core, 3 in extras; E3 is Y16F but script/notes said D40N -> decide which
Day 2 -> assign presentation topics here (after Day 1 intro lecture); Day 1 not a topic
Day 2 -> decide how 6 method days (2-7) split across 8 students
Day 3 -> complete; per-residue energy comparison in PyMOL is already in section 3 (cells 34, 45-47)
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
Day 7 -> drafted; students RUN RFd3 themselves (rc-foundry), not given backbones
Day 7 -> rfd3 design out_dir=.. inputs=spec.json, diffusion_batch_size=N, skip_existing=False
Day 7 -> enzyme spec uses unindex (not contig) + select_fixed_atoms + ligand + buried/exposed
Day 7 -> CONFIRM RFD3_ENV on MaRC3a; confirm diffused_index_map format; --fixed_residues vs --redesigned_residues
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
Day 9 -> drafted; half analysis + half presentation prep
Day 9 -> MD supplied as PDB trajectories in Input_Files/MD, students choose
Day 9 -> oxyanion hole reported as occupancy (% frames < 3.5 A); final variant chosen with argument against
Day 9 -> include a wild-type KSI trajectory so numbers have a comparison
Day 10 -> no notebook needed; 1-1.5 h presentations then interactive MD in VR on their own designs
Day 10 -> format: 10 min per student = 5 min on a method from an earlier day + 5 min on own design work
Day 10 -> ADRIAN: add presentation format to the script documents
