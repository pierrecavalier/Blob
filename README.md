# Smart as a slime mould: simulating the blob

Numerical simulation project from the second year (L2, 2020) of the double degree in Mathematics and Physics at Université Paris-Saclay, by Rodolphe Alquier, Ancelin Balannec, Pierre Cavalier, Théo Contentin and Paul Hardy, supervised by Olivier Guilbaud.

<p align="center">
<img src="figures/classic%20blob.png" width="900" alt="Square mesh at the start, after 500 and after 1000 iterations: only the shortest path between the source and the sink remains">
</p>

## Question

*Physarum polycephalum*, the "blob", is a single cell that can grow by several centimetres per hour. It builds a network of tubes to carry nutrients between food sources. Can a simple flow model reproduce the way it keeps useful branches and drops the others?

## Approach

- The blob is a network of N nodes linked by branches. The flow in each branch follows Poiseuille's law, Q_ij = (D_ij / L_ij)(p_j − p_i), where D_ij is the conductivity and L_ij the length of the branch.
- Some nodes are food sources and some are sinks, and flow is conserved at every other node. The node pressures come from the linear system AP = I. A has rank N − 1, so we solve it by least squares (`np.linalg.lstsq`).
- Each branch adapts to the flow it carries: dD_ij/dt = f(Q_ij) − D_ij/τ, with f(Q) = |Q|^γ / (1 + |Q|^γ). The code integrates this in time steps dt ≪ τ.
- Meshes: square, triangular (six neighbours per node), Delaunay triangulation of a random point cloud, and a 3D cubic mesh. Sources and sinks can be fixed, moved at every step, or given different intensities.
- A Tkinter interface sets the mesh, sources, sinks, τ, γ, dt and the number of iterations.

## Results

- With one source and one sink (τ = 1, γ = 1.8, dt = 0.01), the network shrinks to the shortest path between them after 1000 iterations (figure above). With several sources and sinks, the remaining branches link them along the shortest routes.
- τ and γ change how fast the network converges, not its final shape. A smaller τ or a larger γ converges faster.
- A larger imposed flow keeps more high-flow branches. Branches are thicker near the sources and sinks that carry the most flow.
- With one source and sinks that move at every step on a triangular mesh, the blob builds a tree of thick main routes from the source. This illustrates the experiment in which a slime mould recovered the structure of the Japanese railway network.
- The same behaviour appears on the Delaunay and 3D meshes. In 3D, the extra branches take longer to disappear.

<p align="center">
<img src="figures/Triangle_puit_variable2.png" width="430" alt="Triangular mesh after 1000 iterations with one fixed source and moving sinks: a tree of main routes from the source">
<img src="figures/delaunay6.png" width="430" alt="Delaunay mesh after 1000 iterations: sources and sinks connected by short paths">
</p>
<p align="center"><em>Left: one fixed source (blue) and moving sinks on a triangular mesh, after 1000 iterations. Right: Delaunay mesh with several sources and sinks, after 1000 iterations.</em></p>

## Repository structure

- `projet_commando.py`: the full simulation (node and blob classes, square, triangular, Delaunay and 3D meshes) with the Tkinter interface.
- `Projet commando.ipynb`: the simulations as a notebook, with the documentation of the functions.
- `Delaunay.ipynb`: development of the Delaunay triangulation.
- `test3D.ipynb`, `wire3d_demo.py`: tests for the 3D plots.
- `figures/`: figures used in the report.
- `the_blob_project_sujet_4.pdf`: project subject (in French).
- `Rapport.pdf`, `Rapport.tex`: report and its LaTeX source.

## Usage

You need Python 3 with NumPy, Matplotlib and Tkinter.

- **Interface:** run the script locally (the interface does not work on a remote server):

  ```bash
  python projet_commando.py
  ```

  Choose the mesh type (square, triangular, Delaunay or 3D), the number of points, sources and sinks, τ, γ, dt and the number of iterations, then click "Lancer la simulation".
- **Notebook:** `Projet commando.ipynb` contains the different simulations. They differ mainly in the mesh: square, triangular, Delaunay or 3D.

<p align="center">
<img src="figures/Interface.png" width="800" alt="Tkinter interface of the simulation">
</p>

## Report

The subject ([`the_blob_project_sujet_4.pdf`](the_blob_project_sujet_4.pdf)) and the report ([`Rapport.pdf`](Rapport.pdf)) are in French. The report covers the model, the meshes tested and the results. There is a short summary on my [portfolio](https://pierrecavalier.fr).
