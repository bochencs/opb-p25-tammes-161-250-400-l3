# Search log

## Construction

All coordinates originated in the local C++ generator. Seeds used random unit directions, perturbed equal-area spirals and orbits of rotations, sometimes combined with reflection or half-turns. The only numerical targets supplied to the search were the ten frozen record cosines in the task (built-in table `a9458f93be3a`, full attributions listed in `README.md`). The search used no coordinate tables or external search implementations.

For unit vectors, the overlap at trial cosine $a$ is

$$
h_{ij}=\max\left(0,1-a-\tfrac12\lVert x_i-x_j\rVert^2\right).
$$

The local objective is $\tfrac12\sum h_{ij}^2$. Each evaluation projects the gradient onto the tangent planes. The solver uses seven L-BFGS history pairs, backtracking and normalization. A buffered list of neighboring pairs is rebuilt when any displacement exceeds half the buffer. The initial compressed packing undergoes a series of relaxations with the threshold advanced by a damped ratio $\sum h_{ij}^2/\sum h_{ij}$. Each candidate retained on disk is ranked by its actual maximum dot product.

The symmetry-reduced search varies one representative per orbit. A transformed copy contributes its gradient through the transpose of its orthogonal transform. Within a single orbit each interaction receives half weight to account for the inverse transformation. Fixed poles are handled separately. Subsequent full-space mutations can break the initial symmetry.

## Screening and refinement

| Stage | Outcome after polishing |
|:--|:--|
| 3,000 starts per size through 218; 6,000 each at 250 and 400 | Four matches and a full-gain improvement at 400; T = 27.1785. |
| Cap perturbations, local rotations, point relocation and repeated relaxation | 85 matched; T = 31.2797. |
| Local flips, repeated mutations and symmetry-reduced starts | 161 and 218 matched. A 250-point configuration with dihedral symmetry came within one millionth of the record. |
| Release of the 250-point symmetry constraint | A full-gain improvement at 250; two wins and seven matches, T = 43.2002. |
| Release of a fivefold seed at 110 | The eighth match, milestone **L3**, standalone checker T = **44.0000** (official Judge reward **36.0/100** points via $20 + \frac{8}{7}(44 - 30) = 36$, within the L3 cap of 50). |

The 400-point seed came from restart 263 with fivefold rotations. For 250, reduced restart 39108 used 62 four-point orbits and two poles. Mutation stream 3 first cleared the target at step 3 and improved the retained maximum through step 3876. At 161 the second mutation stream reached the selected basin only after 10,395 steps. `replay.py` lists the retained restart indices and stream lengths, including the intervening steps needed by the stochastic trajectories.

Additional trials used annealed walks under different compression levels, pair rotations, changes of local connectivity, symmetric walks and starts with fixed equatorial points. None supplied a third target gain.

## Final numerical work

For each point the LP uses two orthonormal tangent directions. Variables are scaled by the current trust radius; each coordinate lies in $[-1,1]$. A common free scalar bounds the linearized changes relative to the current worst cosine. The solver normalizes the trial vectors and accepts only a decrease in the recomputed maximum. On rejection it quarters the radius.

After convergence, contacts within $10^{-10}$ of the worst cosine define an equality system for refinement. Three correction steps use decimal residuals and floating-point least-squares solves, followed by normalization and rounding. The integer scan certifies the resulting file independently of optimizer convergence.

## Contact-mode search and third improvement

The second search started with the ten configurations above. Its first campaigns targeted 218 and 161, then 150 and 130. Reduced starts included cyclic and dihedral orbits with optional poles and fixed equatorial sites, inversion, improper rotations, tetrahedral and octahedral groups. Perturbing and releasing a threefold cyclic configuration at 218 returned to the same record after linear programming. The tetrahedral family at 150 also reproduced a match.

The population search ranked compressed states, selected low-cost parents and applied rotations of close pairs, cluster shifts and relocations to empty circumcenters of nearby triples. Other runs exchanged spherical patches between parents, temporarily varied the cap radii, or evolved caps along great circles with collision events and increasing diameter. Each of these searches used unconstrained relaxation before comparing maximum cosines.

The successful change came from the 161-point match. For each contact, form one row of the derivative of $x_i\cdot x_j$ in two tangent coordinates at each endpoint. This $317\times322$ matrix had numerical rank 315 at threshold $10^{-10}$. The search used its 32 weakest nonzero right singular vectors, normalized negative columns of its pseudoinverse and mixtures of weak vectors. For a unit field $u$ and offset $d$, a temporary term $k(\langle x,u\rangle-d)^2/2$ biases the compressed packing toward a finite displacement. Removing this penalty allows a change of active contacts.

Stream 71, zero-based trial 1976, gave a raw maximum of 0.958127229035288. Although this exceeded the record, the tangent LP reduced it to 0.958127159881112. Decimal refinement and the integer scan gave the upper bound in `Proof.md`. Of the previous contacts, nine disappeared and three entered; the number of isolated points rose from two to five. The unmodified checker scored this packing 76.5394, bringing standalone $T$ from 44.0000 to **48.6539** (three frozen-record beats at $N \in \{161, 250, 400\}$ and seven matches across all 10 instances). Under the official Judge conversion, this corresponds to **$P = \min(50, 20 + 8(48.6539 - 30)/7) = 41.318742857\ldots \approx 41.3187$** points (within the L3 cap of 50). The gain at 161 is about 1.77% of its target ($8.32\times10^{-7}$), leaving a remaining gap of about $8.173\times10^{-7}$; because two sizes ($N=250, 400$) reach their full target gains while L4 requires three, the overall milestone remains **L3**.

The ten replayed checkpoints, regenerated submission and independent contact certificate matched the retained files byte for byte. Submission SHA-256: `e67d33f2d39f97b1ac72d108727113e121809c5fe58b2793d8d21aff3b64ae8c`.
