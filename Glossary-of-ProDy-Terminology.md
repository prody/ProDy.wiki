# ProDy Terminology (core)
This page provides you a simpler explanation/reminder for the terminology commonly used in _ProDy_.
| ProDy Terminology | Description |
| --- | --- |
| **Elastic Network Model (ENM)** | The ENM represents a given protein or a protein complex by a network of nodes (or to say, beads) connected by elastic springs. For example, if a protein is composed of _N_ residues, the ENM represents this protein as an elastic network composed of _N_ nodes, positioned at α-carbon of each residue, and elastic springs of uniform force constant connecting residue pairs within a cutoff distance (e.g., 10 Å). ENM is especially useful to study large molecular machines. These molecular machineries often undergo collective conformational transitions and such motions are at long timescales, which are beyond the capability of sampling using full atomic simulations.  There are two ENMs, Gaussian Network Model (GNM) and Anisotropic Network Model (ANM), which are our main focus.|
| **Gaussian Network Model (GNM)** | In GNM, each node, $i$, is subject to Gaussian fluctuations $\Delta R_i$ about their mean position (e.g., positions determined by X-ray). Inter-residue distances, $R_{ij}$, also undergo Gaussian fluctuations, with the expression $\Delta R_{ij}=\Delta R_j-\Delta R_i$. GNM has mode shapes in _N_-dimensional space. | 
| **Anisotropic Network Model (ANM)** | ANM description |
| **Kirchhoff Matrix** | Kirchhoff matrix, $\Gamma$, (an _NxN_ matrix) defines the connectivity of the GNM. |
| **Hessian Matrix** | Hessian matrix (a _3Nx3N_ matrix) defines the connectivity of the ANM. | 

# ProDy Terminology (additional)
| ProDy Terminology (additional) | Description |
| --- | --- |
| **Essential Site Scanning Analysis (ESSA)** | ESSA identifies the residues whose perturbation upon ligand binding would cause a significant change in the frequency dispersion of global modes. These residues are called essential residues, as they play a dominant role in controlling the proteins’ essential dynamics. Perturbations are serially made on each residue via insertion of new nodes located at the heavy atoms of their sidechains for mimicking the crowding/constraints in their local environment imparted by ligand binding. The mean shift (usually increase) induced in the frequency of the softest modes is used as a measure of essentiality. Essential residues may include those participating in allosteric and orthosteric sites, as well as those modulating global hinge bending movements. |