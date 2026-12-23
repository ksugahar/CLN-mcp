# Can the CLN measure distinguish isospectral conductors?

This experiment compares the Dirichlet cross-section spectra of the two Gordon–Webb–Wolpert (GWW) polygons. It also uses the disconnected Chapman pair, a unit disk, and a unit square as controls. Coordinates for GWW follow Fig. 7.1 of [Betcke and Trefethen](https://people.maths.ox.ac.uk/trefethen/MPSfinal.pdf). The Chapman components follow Fig. 1 and §3 of [Comer and McDonald](https://arxiv.org/abs/2105.07477).

For homogeneous scalar diffusion with diffusivity scaled to one, take the nonnegative Dirichlet Laplacian $A=-\Delta$ and constant excitation $1$. With $L^2$-normalized modes $\phi_m$, the Foster atoms have $T_m=1/\lambda_m$ and $g_m=|\langle 1,\phi_m\rangle|^2$. At an exact degeneracy the weight is summed over the eigenspace. The heat content $Q(t)=\int e^{-t/T}\,dG(T)$ is the Laplace transform after pushforward to $\lambda=1/T$. The moments $M_k=\int T^k\,dG=\langle1,A^{-k}1\rangle$ satisfy $M_k=\int_0^\infty t^{k-1}Q(t)\,dt/(k-1)!$ for $k\ge1$. For Brownian motion with generator $\Delta$, the integrated exit-time moments are $k!M_k$. The first moment is torsional rigidity in the $-\Delta u=1$ convention. [McDonald and Meyers](https://arxiv.org/abs/math/0205098).

In the axial-current scalar reduction, a uniform longitudinal drive can be lifted into a constant forcing with zero Dirichlet boundary values for the correction. For axial magnetic excitation with a prescribed uniform surface axial field, the diffusion equation for the axial field likewise has Dirichlet boundary data, and subtracting that surface value gives homogeneous Dirichlet data. Prescribing the normal derivative represents a different boundary excitation. Homogeneous Neumann diffusion initialized by a constant preserves that constant, so the constant-excitation heat content is just area. The experiment uses the Dirichlet formulation throughout.

## Computation

Wolfram Language builds and assembles the meshes. The crossed grids use a center in each Cartesian cell and four triangles, restricted to the polygon. Their reflections match along GWW tile interfaces. The mesh labels give the number of cells per coordinate unit and polynomial order. The disk uses Wolfram's curved P2 boundary approximation. A Wolfram `NDEigensystem` run checks the first 30 eigenvalues on the two coarse crossed meshes. SciPy computes the extended generalized eigensystem by shift-invert on the exported Wolfram FEM matrices. An independent NGSolve assembly checks the first five eigenpairs and weights on the first GWW mesh.

The direct moments use six successive Wolfram sparse multifrontal solves with free-degree-of-freedom residuals computed from the original matrices and right-hand sides. The spectral route sums the retained Foster weights. The two three-stage ladders use Gragg–Harrod `rkpw` on the retained Foster atoms and the Stieltjes quotient-difference recurrence on the direct moments. The spectral ladder uses the retained mass, so its first resistance includes truncation error. The disk reference uses Bessel zeros, with radial weights $`4\pi/j_{0,m}^2`$. The square uses separated sine modes with weights $`64/(\pi^4m^2n^2)`$ for odd (m,n).

The JSON records the heat content lower sum and a discrete spectral tail bound $`(|\Omega_h|-\sum g_m)e^{-t\lambda_{\rm last}}`$. The bound addresses omitted discrete modes, while h and p changes show spatial discretization error. The small-time comparison uses the area and perimeter terms and, for polygons, the corner coefficient from [van den Berg and Srisatkunarajah](https://doi.org/10.1007/BF01207512).

## Results

| Mesh | First eigenvalue, both GWW drums | Ground weight GWW 1 | Ground weight GWW 2 | Direct torsion gap |
|---|---:|---:|---:|---:|
| 4-P1 | 2.5772333 | 7.404821 | 6.655497 | 0.019440 |
| 4-P2 | 2.5415407 | 7.426886 | 6.698091 | 0.021511 |
| 8-P2 | 2.5393677 | 7.428804 | 6.703997 | 0.021438 |
| 12-P2 | 2.5387726 | 7.429310 | 6.705648 | 0.021416 |

Across the four levels, the largest between-drum difference among the first 30 eigenvalues is 2.1e-13. Across the last h refinement the largest change in those eigenvalues is 0.00529. Betcke and Trefethen report 2.537943999798 for the continuum ground eigenvalue. The coarse Wolfram and shift-invert spectra agree within 1.0e-13 on both drums. NGSolve agrees on the five checked eigenvalues within 1.1e-13 and the five weights within 3.2e-14.

The finest ground-weight gap is 0.72366, about 9.7% of GWW 1's weight. The last h step changes the ground weight by 0.00051 and 0.00165 on the two drums. The direct torsion gap is 0.021416, about 0.60% of GWW 1's torsion, and changes by 0.000022 over the last h step. The direct moment gaps for orders 1–6 are 0.021416, 0.024174, 0.016642, 0.009159, 0.004459 and 0.002018. The largest relative spectral-to-direct moment difference is 0.059% across the finest GWW cases. The maximum direct linear residual across the run is 3.5e-13. The first direct ladder inductance is 0.01813544 for GWW 1 and 0.01802618 for GWW 2.

The largest GWW heat-content gap on the recorded log grid is 0.018884 at $`t\approx0.750`$, where the combined discrete tail bound is below 1.2e-52. The Chapman control gives torsion 0.139502 and 0.140430, in the direction proved by Comer and McDonald. On the finest disks and squares the maximum relative error across six direct moments is 8.7e-7 and 2.6e-5, respectively. The ground-weight relative errors are 3.7e-7 and 7.7e-6.

At $`t\approx0.03162`$, the two GWW heat sums are 10.16784 and 10.16787, with tail bounds below 0.0064 per drum. The shared area 14, perimeter 20.48528 and corner coefficient 8.84341 predict 10.16913. The same small-time comparison gives 0.358443 versus 0.358424 on the square, 1.983971 versus 1.980171 on the disk, and 1.235553 and 1.235556 versus 1.235531 on the Chapman pair. The disk comparison includes its smooth curvature coefficient; its remaining higher-order terms are visible at this time. The shortest grid times have substantially larger truncation uncertainty.

The results provide numerical evidence that this connected GWW pair has different Foster measures. The study addresses this pair. The finite-element convergence describes the numerical uncertainty of the continuum estimates.

## Transplantation and excitation weights

Label the two sets of seven tiles by their reflection graphs, and let $S_1,S_2$ be diagonal matrices of alternating tile signs. The Fano incidence matrix $N$ intertwines the unsigned reflections, with $N^TN=2I+J$ and row and column sums three, where $J$ is the all-ones matrix. With $\alpha=1/\sqrt{2}$ and $\beta=(1-3\alpha)/7$, the Dirichlet transplantation $T=S_2(\alpha N+\beta J)S_1$ intertwines the signed reflections and preserves the tilewise $L^2$ norm. Reflections preserve the crossed P1 spaces and their element forms. [Buser, Conway, Doyle and Semmler, §2](https://arxiv.org/abs/1005.1839).

For a mode on drum 1, write $I_j$ for its integral on tile $j$ and $s_1=S_1\mathbf{1}$. The alternating sum of the pulled-back tile restrictions has zero trace on all three tile edges. It solves the isolated tile eigenproblem, so it vanishes away from isolated tile eigenvalues and $s_1^T I=0$. The signed incidence sums $\mathbf{1}^TS_2N$ are $(3,-1,-1,-1,-1,-1,-1)$ in the recorded ordering. Hence
$\mathbf{1}^TTI$ reduces to $4\alpha I_0$ up to orientation sign, giving $g_2=8I_0^2$. The reverse calculation uses $T^T$. Tile 0 has vertices $(1,-1),(3,-1),(1,1)$ in drum 1 and $(-1,-1),(1,-1),(1,1)$ in drum 2. The common signed tile lifts have equal weights. Their continuum eigenvalues start at $5\pi^2/4$ and $10\pi^2/4$ at this scale.

The coarse crossed P1 regression identifies six tile modes among the first 60 by an independent isolated-tile eigenproblem. The largest one-tile weight residual across the other 54 modes and both directions is $3.7\times10^{-14}$. The largest difference for the six tile modes is $1.3\times10^{-14}$. Selecting another tile breaks the identity. The record includes the normalized row and column sums, whose nonconstant entries explain how uniform-excitation weights can differ.

The two discrete Foster measures differ exactly. The rational P1 torsions reduce to 3578 and 14255 modulo 65521. The calculation assembles integer stiffness and load data from the mesh and performs elimination in the finite field. The nonzero pivots establish that the rational inverses have denominators invertible modulo the prime. Unequal residues imply unequal discrete first moments. The continuum estimates above are based on refinement.

For the BCDS 21-tile pair 211, a separate P1 calculation uses Table 2's reflection permutations and evaluates the modes at the respective six-tile interior vertices. The first 60 eigenvalues differ by at most $3.0\times10^{-9}$, and the point weights $|\phi_m(x_0)|^2$ differ by at most $7.3\times10^{-10}$. The test compares eigenspace sums at repeated eigenvalues. This control uses a point excitation. [Buser, Conway, Doyle and Semmler, §2 and Table 2](https://arxiv.org/abs/1005.1839).

Gilkey's finite-cover theorem requires a finite Riemannian covering map that pulls back the Dirichlet problem and the constant excitation. The reflection transplantation between these planar polygons supplies a signed linear map on tile functions. The regular manifold-cover equality does not apply to this construction. [Gilkey, Theorem 2.2](https://arxiv.org/abs/0802.2948).

To regenerate the structural record from this directory, create a scratch output directory and pass its path as `raw`.

```text
python transplant.py raw
wolframscript -file transplant.wls raw
python transplant.py raw --output transplantation.json
```

## Reproduce

Run in this directory with Wolfram Language, Python, SciPy and NGSolve available. Put the intermediate files in a dedicated output directory.

```text
mkdir raw
wolframscript -file driver.wls raw gww1 gww2 disk square chapman_rect chapman_tri1 chapman_tri2
python summarize.py raw results.json
```
