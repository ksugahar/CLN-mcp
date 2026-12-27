# CLN-mcp

**A Cauer Ladder Network (CLN) represents electromagnetic fields with a small resistor–inductor circuit.** Its stages correspond to field modes; losses and magnetic-energy integrals determine circuit elements.

This repository has three parts:

- an MCP server that gives an AI client CLN theory, algorithms and pitfalls,
- the `cln` Python package, which computes CLN circuits,
- executed notebooks with derivations and checks.

## Install

The knowledge server needs Python 3.11 or newer. It needs no field solver.

```text
git clone https://github.com/ksugahar/CLN-mcp.git
cd CLN-mcp
python -m pip install -e .
```

Two extras add calculations:

| Extra | Command | Adds |
|---|---|---|
| `energy` | `python -m pip install -e ".[energy]"` | Circuits from given matrices, LTspice and MATLAB export |
| `solver` | `python -m pip install -e ".[solver]"` | Finite-element CLN with `radia==5.6.0` and its NGSolve fork |

The `solver` extra needs CPython 3.12 on Windows x64 or Linux x86-64 (glibc). Use a fresh environment. The results in this repository come from Windows; the solver is not tested on Linux here.

Tools that derive formulas symbolically call Mathematica. They need `wolframscript` on PATH, or its location in `WOLFRAMSCRIPT`.

Releases are on [GitHub Releases](https://github.com/ksugahar/CLN-mcp/releases), not on PyPI. To install version 0.2.0 without a checkout, with or without an extra:

```text
python -m pip install "CLN-mcp @ https://github.com/ksugahar/CLN-mcp/releases/download/v0.2.0/cln_mcp-0.2.0-py3-none-any.whl"
python -m pip install "CLN-mcp[solver] @ https://github.com/ksugahar/CLN-mcp/releases/download/v0.2.0/cln_mcp-0.2.0-py3-none-any.whl"
```

The `solver` extra of version 0.1.1 asks for a Radia version that PyPI no longer has, so it does not install.

## Connect an AI client

The server uses stdio, and the client starts it. For Claude Code:

```text
claude mcp add cln-mcp -- cln-mcp
```

For Claude Desktop and other clients with a JSON configuration:

```json
{
  "mcpServers": {
    "cln-mcp": {"command": "cln-mcp"}
  }
}
```

If the client does not find the command, give the full path of `cln-mcp` in the environment where you installed it.

## First use

Ask the client, for example: "Use cln-mcp to explain what an expansion point does to a Cauer ladder." It can call:

- `cln_overview`: the guide. Start here.
- `cln_knowledge(area="index")`: the list of knowledge areas. `cln_knowledge(area="basics", topic="recursion")` gives the basic algorithm.
- `cln_wire_benchmark`: exact elements of a round wire, to check your own code.

The `cln` package works without the server. This example needs the `solver` extra:

```python
import math
from cln import TOmegaCLN, cylinder_mesh

a, h, sigma, mu = 0.01, 0.01, 1e6, 4e-7 * math.pi
model = TOmegaCLN(cylinder_mesh(a, h), sigma, mu, a, h,
                  s0=2 * math.pi * 1e5, order=3)
R, L, ratios = model.run(nmax=4)
```

`R` and `L` are per unit length. `ratios` is the share of Joule loss in the stage energy, `Pj / (Pj + s0 Wm)`. It is 1 for every stage when `s0 = 0`, so it is not a check of the current. To keep the field modes, pass `keep_modes=True`.
The defaults use conjugate gradient with compact AMS for T and compact AMG for the zero-shift Omega correction. Use `solver="direct"` for a small problem. Every T solve and the iterative Omega solve check their residual against the original operator. The direct Omega solve does not.

More: [round-wire tutorial](docs/01_round_wire.ipynb), [diffusion tutorial](docs/02_diffusion_rc.ipynb), [LTspice and Simulink export](docs/ltspice_simulink.md), [solver selection](docs/positive_shift_backend_proposal.md), [expansion-point validation](docs/expansion_point_validation.md).

## Read these three first

1. [Expansion points and energy](docs/01_expansion_and_energy.ipynb): how the circuit elements and the AC error of a round wire change with the expansion point.
2. [Expansion points as shifts of Lanczos](docs/30_lanczos_shift.ipynb): the ladder as a Lanczos process, for real and complex expansion points.
3. [Verified Cauer ladder for a square prism](docs/28_square_cauer_verified.ipynb): 100 stages with rigorous error bounds, computed independently in Python and Mathematica.

If CLN is new to you, read [What is CLN?](docs/00_what_is_cln.ipynb) before them.

## Notebooks

| Notebook | Content and verified scope |
|---|---|
| [What is CLN?](docs/00_what_is_cln.ipynb) | Field/circuit diagrams, skin effect, normalization, energy, truncation |
| [Expansion points and energy](docs/01_expansion_and_energy.ipynb) | Positive real shifts, Type1/Type2, passivity caveats, stored FEM convergence |
| [Type2: the same circuit from A and T](docs/type2_same_circuit.ipynb) | Circular wire, positive real shift, R0/L1/R2/L3, symbolic field/boundary correspondence |
| [Type1 derivation and NGSolve reproduction](docs/type1_same_circuit.ipynb) | Circular wire, L-1/R0/L1/R2, separate A/T FEM, mesh convergence |
| [Formulations, gauges, and boundaries](docs/02_formulations_gauge_boundary.ipynb) | A–φ/T–Ω/A–T, gauge identities, physical-field reconstruction |
| [Nonlinear FP-CLN and surface modes](docs/03_nonlinear_fp_surface_modes.ipynb) | Fixed linear kernel, nonlinear correction sources, exterior surface reduction |
| [Termination, conversion, and tiles](docs/04_termination_conversion_tiles.ipynb) | Termination inversion, circuit definitions, exact versus approximate conversion |
| [Multiport models](docs/05_multiport.ipynb) | Coupling, power-preserving coordinates, reciprocity and dissipation |
| [Foster–Cauer conversion and error](docs/09_foster_cauer_conversion_error.ipynb) | Cited synthesis/error literature, exact round trip, truncation and error budgets |

The [notebook reading guide](docs/README.md) lists all notebooks, with what each one shows and where it stops. The [accuracy evidence guide](docs/ACCURACY_REVIEW.md) separates same-mesh reduction, continuum accuracy and element errors. [Review status](docs/REVIEW_STATUS.md) records which revisions were reviewed, the corrections and the limits.

## Scope and limits

CLN-mcp is a formula-based repository: it states CLN theory and demonstrates it with symbolic derivations in Mathematica (`mathematica/`) and small Python/NGSolve calculations (`docs/*.ipynb`, `src/cln`). Large engineering simulations are not its purpose. It covers energy-based POD only as far as it relates to CLN: when both give the same model, and how the order of snapshots and the choice of the first stage matter. For energy-based POD itself, see [radia-mcp](https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp).

- A finite shifted ladder is a local approximation, not an exact response at all frequencies.
- Positive shifted elements alone do not establish passivity in the physical s.
- Small reduction error against one discrete model is not continuum or device accuracy.
- Four-element continuum results do not prove arbitrary stages or general 3D mixed formulations.
- The comparisons do not show that Foster or CLN is better in general.

## Reproduce

Stored notebook outputs are readable on GitHub without running anything. To run them, use one of two environments, not both in one:

- Notebooks that need only NGSolve: upstream `ngsolve` with `numpy`, `scipy`, `matplotlib`, `mpmath`, `nbformat`, `nbclient` and `ipykernel`.
- Notebooks and scripts that import `cln` or `radia`: the `solver` extra with the same notebook packages.

The [reading guide](docs/README.md) says what each notebook needs.

```text
wolframscript -file mathematica/derive_type1_same_circuit.wls type1_results.json
python validation/type1_ngsolve.py --output type1_fe.json
python validation/validate_3d.py --output three_dimensional.json
python tools/policy_lint.py
python validation/validate_foster_cauer.py
python validation/surface_hybrid/validate_evidence.py
python validation/surface_hybrid/validate_same_excitation_3d.py
wolframscript -file mathematica/derive_energy_recursion.wls docs/data/energy_recursion.json
python validation/team28_cln.py --output docs/data/team28_cln.json
python validation/team28_refine_equilibrium.py --output docs/data/team28_equilibrium.json
python validation/validate_team28.py
python validation/cln3d/general_shape.py --maxh .006 .004 .003 .002 --modes 4 --with-t --output docs/data/general_3d_cln_p1.json --export docs/data/general_3d_cln_matrices.json
python validation/cln3d/general_shape.py --order 2 --maxh .004 .003 --modes 4 --with-t --output docs/data/general_3d_cln_p2.json
python validation/validate_general_3d.py
wolframscript -file mathematica/derive_coax_enclosure.wls docs/data/general_3d_air_oracle.json
python validation/cln3d/general_shape_air_environment.py --output docs/data/general_3d_air_environment.json
python validation/cln3d/general_shape_air_feasible_study.py --output docs/data/general_3d_air.json --export docs/data/general_3d_air_matrices.json
python validation/cln3d/coax_field_oracle.py --output docs/data/general_3d_air_fields.json
python validation/cln3d/general_shape_air_shell.py --study docs/data/general_3d_air.json --output docs/data/general_3d_air_shell.json
python validation/validate_general_3d_air.py
```

Symbolic reference generation uses Mathematica only. Run
`wolframscript -file validation/symbolic_cln.wls symbolic_raw.json`, then
`python validation/prepare_symbolic_record.py --raw symbolic_raw.json --output docs/data/symbolic_cln.json`.
Portable CI checks source-bound saved records and independent numerical oracles;
it does not silently replace Mathematica with another CAS. Float inputs are
rejected; the former optional rationalization path is deliberately omitted.

- `docs/*.ipynb`: derivations and executed examples.
- `mathematica/*.wls`: symbolic and high-precision checks.
- `research/`: studies with their own README and records.
- `validation/`: public reproduction code.
- `docs/data/`: recorded numerical evidence and source identifiers. Stored JSON `review` fields record the status when the data was made.

## License

BSD-3-Clause.
