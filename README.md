# Computational Enzyme Design Workshop

BCA12 · MSc Molecular Biotechnology · 7–18 December 2026

Course material for the workshop. The notebooks are released day by day, so new ones will appear here as the workshop goes on.

Every day comes in two versions. Take the one for the machine you work on: **MPI** for the MPCDF cluster, **UMR** for the Uni Marburg Jupyter server.

| Day | Topic | MPI | Uni Marburg |
|---|---|---|---|
| 1 | Introduction to Python and PyMOL | `Day1_Introduction_to_Python_and_PyMOL_MPI.ipynb` | `Day1_Introduction_to_Python_and_PyMOL_UMR.ipynb` |
| 2 | Protein structure prediction | `Day2_Protein_structure_prediction_MPI.ipynb` | `Day2_Protein_structure_prediction_UMR.ipynb` |
| 3 | Physics-based structure analysis | `Day3_Physics_based_structure_analysis_MPI.ipynb` | `Day3_Physics_based_structure_analysis_UMR.ipynb` |
| 4 | Physics-based sequence design | `Day4_Physics_based_sequence_design_MPI.ipynb` | `Day4_Physics_based_sequence_design_UMR.ipynb` |
| 5 | Deep-learning sequence design | `Day5_Deep_learning_sequence_design_MPI.ipynb` | `Day5_Deep_learning_sequence_design_UMR.ipynb` |
| 6 | Enzyme dynamics | `Day6_Enzyme_dynamics_MPI.ipynb` | `Day6_Enzyme_dynamics_UMR.ipynb` |
| 7 | De novo backbone design | `Day7_De_novo_backbone_design_MPI.ipynb` | `Day7_De_novo_backbone_design_UMR.ipynb` |

`Day5_Hint.ipynb` is a hint sheet for the Day 5 design task.

## Solutions

Days 1 to 6 have worked solutions, as `_MPI_solutions.ipynb` and `_UMR_solutions.ipynb` in `Solutions/`. Each day's solutions go up once that day has been taught. Try each exercise yourself before you open them.

The solutions are meant to be read where they are. To run one, copy it to the top folder first, since it looks for `Input_Files/` next to itself.

## Slides

The slides are in `Presentations/`.

| Day | |
|---|---|
| 1 | `Day1_Overview.pdf`, `Day1_Introduction_to_Python_and_PyMOL.pdf`, `Day1_Computational_Protein_Engineering.pdf` |
| 2 | `Day2_Protein_structure_prediction.pdf` |
| 3 | `Day3_Physics_based_structure_analysis.pdf` |
| 4 | `Day4_Physics_based_sequence_design.pdf` |
| 6 | `Day6_MD.pdf`, `Day6_Leaderboard.pdf` |

## Running the material

`Input_Files/` holds the structures, parameters and pictures the notebooks use. Each notebook writes its results into a folder of its own, named after the notebook.

Run `Update_Workshop_Material.ipynb` to pick up new and updated files. Anything you have changed yourself is left alone.
