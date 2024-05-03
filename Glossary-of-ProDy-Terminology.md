# ProDy Terminology (core)
This page provides you a simpler explanation/reminder for the terminology commonly used in _ProDy_.
| ProDy Terminology | Description |
| --- | --- |
| **Elastic Network Model (ENM)** | The ENM represents a given protein or a protein complex by a network of nodes (or to say, beads) connected by elastic springs. For example, if a protein is composed of _N_ residues, the ENM represents this protein as an elastic network composed of _N_ nodes, positioned at α-carbon of each residue, and elastic springs of uniform force constant connecting residue pairs within a cutoff distance (e.g., 10 Å). There are two ENMs, Gaussian Network Model (GNM) and Anisotropic Network Model (ANM), which are our main focus.|
| **Gaussian Network Model (GNM)** | In GNM, each node, $i$, is subject to Gaussian fluctuations $\Delta R_i$ about their mean position (e.g., positions determined by X-ray). Inter-residue distances, $R_{ij}$, also undergo Gaussian fluctuations, with the expression $\Delta R_{ij}=\Delta R_j-\Delta R_i$. GNM is _N_-dimensional. | 
| **Anisotropic Network Model (ANM)** | ANM description |
| **Kirchhoff Matrix** | Description |
| **Hessian Matrix** | Description | 