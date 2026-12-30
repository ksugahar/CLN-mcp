"""Recompute the statements that the full review of version 0.2.0 found wrong.

Guards: matrix checks, netlist nodes, export names, the wire and TEAM 28
numbers, the two shifted ladder forms, units, ports and dipole sums.
Assumes: mpmath, small dense matrices and the saved TEAM 28 records.
"""
import json
import math
import re
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from cln.energy import physical_cln
from cln.spice import ladder_netlist
from cln.tiles import impedance, ladder_network
from cln_mcp_server import server

DATA = Path(__file__).resolve().parents[1]/"docs"/"data"


def flat(area, topic):
    return " ".join(server.cln_knowledge(area, topic).split())


@pytest.mark.parametrize("big", [1., 1e13])
@pytest.mark.parametrize("bad", ["stiffness", "capacity"])
def test_asymmetry_is_found_in_a_block_with_small_entries(big, bad):
    matrix = np.diag([big, 1., 1.])
    matrix[1, 2] = 1e-3
    pair = {"stiffness": np.eye(3), "capacity": np.eye(3), bad: matrix}
    with pytest.raises(ValueError, match=f"{bad} must be symmetric"):
        physical_cln(pair["stiffness"], pair["capacity"], np.array([0., 1., 1.]), 2)


def test_scale_separated_symmetric_matrix_is_accepted():
    k = np.diag([1e13, 2., 2.])
    k[1, 2] = k[2, 1] = 1.
    model = physical_cln(k, np.eye(3), np.array([0., 1., 1.]), 1)
    assert model.R[0] == pytest.approx(2/3, rel=1e-12)


@pytest.mark.parametrize("p,n", [("CLN_0", "0"), ("cln_1M", "0"), ("P", "p"), ("gnd", "0"), ("0", "GND")])
def test_terminals_never_join_other_nodes(p, n):
    with pytest.raises(ValueError):
        ladder_netlist({0: 1., 2: 3.}, {1: 2.}, s0=1., p=p, n=n, style="rl")


def test_only_nodes_of_this_netlist_are_reserved():
    ladder_netlist({0: 1.}, {}, p="CLN_0", style="rl")
    ladder_netlist({0: 1., 2: 3.}, {1: 2.}, p="CLN_1m", style="rl")
    ladder_netlist({0: 1., 2: 3.}, {1: 2.}, p="CLN_2", style="rl")
    with pytest.raises(ValueError, match="internal node"):
        ladder_netlist({0: 1., 2: 3.}, {1: 2., 3: 1.}, p="p", n="CLN_2", style="rl")


@pytest.mark.parametrize("sign", [1., -1.])
def test_entries_beyond_the_diagonal_bound_are_rejected(sign):
    k = np.array([[1e-10, 1e300], [sign*1e300, 1e-10]])
    for pair in ((k, np.eye(2), "stiffness"), (np.eye(2), k, "capacity")):
        with pytest.raises(ValueError, match=f"{pair[2]} must be positive definite"):
            physical_cln(pair[0], pair[1], np.ones(2), 1)


def test_similar_terminal_names_stay_usable():
    net = ladder_netlist({0: 1., 2: 3.}, {1: 2.}, p="CLN_9", n="ref", style="rl")
    used = [set(line.split()[1:3]) for line in net.splitlines() if line[0] in "RL"]
    assert all(len(pair) == 2 for pair in used)
    assert {"CLN_9", "ref"} <= set().union(*used)


def test_export_accepts_base_names_up_to_the_documented_length(tmp_path):
    from cln import rc_lti
    bundle = json.loads(server.cln_export_lti([1.], [1.], kind="rc", termination="capacitance", name="a"*48))
    assert f"{'a'*48}_signal.lib" in bundle["files"]
    rc_lti([1.], [1.]).write(tmp_path, "b"*48)
    assert (tmp_path/f"{'b'*48}_signal.lib").is_file()
    with pytest.raises(ValueError):
        server.cln_export_lti([1.], [1.], kind="rc", termination="capacitance", name="a"*49)
    with pytest.raises(ValueError):
        rc_lti([1.], [1.]).ltspice_subcircuit("a"*48+"_signal")


def test_wire_truncation_errors_are_those_of_the_analytic_ladder():
    served = json.loads(server.cln_wire_benchmark())["ladder_truncation_error"]
    assert "last index 8" in served["note"]
    with mp.workdps(60):
        a, sigma, mu = mp.mpf(".01"), mp.mpf(10)**6, 4*mp.pi*mp.mpf(10)**-7

        def exact(s):
            x = a*mp.sqrt(s*mu*sigma)
            return x*mp.besseli(0, x)/(2*mp.pi*a*a*sigma*mp.besseli(1, x))

        def inverse(c):
            out = [1/c[0]]
            for k in range(1, len(c)):
                out.append(-mp.fsum(c[i]*out[k-i] for i in range(1, k+1))/c[0])
            return out

        s0 = 2*mp.pi*mp.mpf(10)**5
        series, shifted = mp.taylor(exact, s0, 14), []
        for k in range(9):
            shifted.append(series[0] if k % 2 == 0 else 1/series[0])
            series = inverse(series[1:])
        dc = [(k+1)/(mp.pi*a*a*sigma) if k % 2 == 0 else mu/(8*mp.pi*((k-1)//2+1)) for k in range(9)]
        for key, shift, elements in (("s0=0", 0, dc), ("s0=2pi*1e5", s0, shifted)):
            for label, frequency in (("1e3 Hz", 1e3), ("1e5 Hz", 1e5), ("1e6 Hz", 1e6)):
                s = 2j*mp.pi*mp.mpf(frequency)
                z = elements[8]
                for k in range(7, -1, -1):
                    z = elements[k]+z if k % 2 == 0 else 1/(1/((s-shift)*elements[k])+1/z)
                assert served[key][label] == pytest.approx(float(abs(z/exact(s)-1)), rel=1e-2, abs=0), (key, label)


def test_wire_elements_and_errors_follow_the_saved_run():
    served = json.loads(server.cln_wire_benchmark())
    record = json.loads((DATA/"wire_benchmark.json").read_text(encoding="utf8"))
    runs = dict(zip(("s0=0", "s0=2pi*1e5"), record["runs"]))
    assert [run["s0"] for run in record["runs"]] == [0., pytest.approx(2*math.pi*1e5)]
    zero = runs["s0=0"]
    for key, value in served["reference_results"]["s0=0 Neumann"].items():
        kind, index = key[0], re.match(r".(\d+)", key).group(1)
        scale = 1/zero["R"]["0"] if kind == "R" else 8*math.pi/record["mu"]
        assert value == pytest.approx(zero[kind][index]*scale, abs=2e-4), key
    for key, run in runs.items():
        assert run["last_index"] == 8
        labels = {1e3: "1e3 Hz", 1e5: "1e5 Hz", 1e6: "1e6 Hz"}
        assert set(served["finite_element_error"][key]) == set(labels.values())
        assert [row["frequency_hz"] for row in run["rows"]] == list(labels)
        for row in run["rows"]:
            value = served["finite_element_error"][key][labels[row["frequency_hz"]]]
            s = 2j*math.pi*row["frequency_hz"]
            z = run["R"]["8"]
            for k in range(7, -1, -1):
                z = run["R"][str(k)]+z if k % 2 == 0 else 1/(1/((s-run["s0"])*run["L"][str(k)])+1/z)
            assert z == pytest.approx(complex(*row["ladder"]), rel=1e-9)
            x = record["radius_m"]*mp.sqrt(s*record["mu"]*record["sigma"])
            exact = complex(x*mp.besseli(0, x)/(2*mp.pi*record["radius_m"]**2*record["sigma"]*mp.besseli(1, x)))
            assert complex(*row["exact"]) == pytest.approx(exact, rel=1e-9)
            assert abs(complex(*row["ladder"])/complex(*row["exact"])-1) == pytest.approx(row["relative_error"], rel=1e-6)
            assert value == pytest.approx(row["relative_error"], rel=1e-2)


def test_team28_text_follows_the_saved_records():
    text = flat("basics", "all")
    section = text[text.index("TEAM 28 levitation"):text.index("Connection to PEEC")]
    record = json.loads((DATA/"team28_cln.json").read_text(encoding="utf8"))
    balance = json.loads((DATA/"team28_equilibrium.json").read_text(encoding="utf8"))
    number = lambda pattern: float(re.search(pattern, section).group(1))
    difference = max(abs(h["full_upward_force_N"]-h["cln_upward_force_N"]) for h in record["heights"])
    assert number(r"at most (\S+) N") == pytest.approx(difference, rel=5e-3)
    assert number(r"= (\S+) N at a height") == pytest.approx(balance["weight_N"], abs=5e-5)
    heights = [(h["height_mm"], h["full_upward_force_N"]-balance["weight_N"]) for h in balance["fresh_heights"]]
    (h1, f1), (h2, f2) = sorted(heights, key=lambda item: abs(item[1]))[:2]
    equilibrium = h1 if f1 == f2 else h1-f1*(h2-h1)/(f2-f1)
    assert number(r"at a height of (\S+) mm") == pytest.approx(equilibrium, abs=5e-3)
    measured = record["measured_stationary_height_mm"]
    assert number(r"measured stationary height is (\S+) mm") == measured
    assert number(r"(\S+) % lower") == pytest.approx(100*(1-equilibrium/measured), abs=.05)
    assert int(number(r"- (\d+) fixed heights")) == len(record["heights"])
    assert "F_z = -1/2 Re integral J_theta conj(B_r) dV" in section
    assert record["force_convention"].startswith("Upward, -0.5 Re[Jtheta conjugate(Br)]")
    assert "REPRODUCES" not in section
    assert record["field_variable"].startswith("w=A_theta/r") and "w = A_theta/r" in section


def test_the_two_shifted_forms_are_different_circuits():
    text = flat("input_ports", "all")
    l1, r0, s, s0, z, other = map(float, re.search(
        r"L_-1=(\S+), R_0=(\S+), s=(\S+), s0=(\S+) gives Z=(\S+), while .*? gives (\d+)\.", text).groups())
    q = s-s0
    assert z == pytest.approx(s/(1/l1+q/r0))
    assert z == pytest.approx(impedance(ladder_network([l1, r0], {}, s=s, s0=s0, ladder="type1")))
    assert other == pytest.approx(1/(1/(q*l1)+1/r0)) and other != z
    near = impedance(ladder_network([l1, r0], {}, s=s0*(1+1e-9), s0=s0, ladder="type1"))
    assert near == pytest.approx(s0*l1, rel=1e-6)
    assert "R s/(s - s0)" in server.cln_tiles.__doc__


def test_magnetic_diffusion_units_multiply_to_seconds():
    text = server.cln_diffusion_formulation("magnetic_diffusion")
    assert '"R": "inductance per unit length [H/m]"' in server.cln_diffusion_energy_formulation("magnetic_diffusion")
    resistance, storage = (re.search(rf'"{key}": "[^"]*\[(.+?)\]"', text).group(1) for key in "RC")
    # H = V s/A and S = A/V, so (H/m)(S m) = s.
    assert (resistance, storage) == ("H/m", "S m")


def test_one_krylov_sequence_needs_the_same_input_and_output():
    text = flat("specialty", "hiruma_method")
    vector = lambda name: np.array([float(x) for x in re.search(rf"{name} = \((\d), (\d)\)", text).groups()])
    c_matrix = np.diag([float(x) for x in re.search(r"C = diag\((\d), (\d)\)", text).groups()])
    b, c = vector("b"), vector("c")
    for s in (0., 1., 2j):
        solution = np.linalg.solve(np.eye(2)+s*c_matrix, b)
        assert c@solution == 0 and b@solution != 0
    assert "c = k b with a number k != 0" in text and "multiply the resulting H(s) by k" in text
    # The served recursion with G = C = 1, b = 1 gives 1/(1+s); c = 2 b doubles it.
    model = physical_cln([[1.]], [[1.]], [1.], 1)
    assert 2/(1/model.R[0]+model.C[0]) == pytest.approx(1.)
    # Seed printed for a shift: G = C = b = 1, c = 2 b, s0 = 1; exact output 2/(1+s0) = 1.
    seeds = re.findall(r"w_1 = (?:G|K_\{s0\})\^\{-1\} (\w)", text)
    assert seeds == ["b", "b"]
    w = np.linalg.solve([[2.]], [{"b": 1., "l": 2.}[seeds[1]]])
    assert 2*(w@[[2.]]@w) == pytest.approx(1.)


def test_dependent_ports_give_zero_and_never_negative_eigenvalues():
    text = flat("multiport", "lab_lessons")
    printed = [float(x) for x in re.search(r"two equal unit ports give the eigenvalues (\d) and (\d)", text).groups()]
    column = np.array([[1.], [0.]])
    fields = np.hstack([column, column])
    assert sorted(np.linalg.eigvalsh(fields.T@fields)) == pytest.approx(sorted(printed), abs=1e-15)
    assert "with W = I the independent fields (1, 0) and (0, 1e-8) give 1 and 1e-16" in text
    small = np.diag([1., 1e-8])
    assert np.linalg.eigvalsh(small.T@small) == pytest.approx([1e-16, 1.], rel=1e-12, abs=0)
    unit = small/np.linalg.norm(small, axis=0)
    assert np.linalg.eigvalsh(unit.T@unit) == pytest.approx([1., 1.])      # independent ports
    turns, z = 5, 1.
    assert "factor N^2" in text and (turns*z)/(z/turns) == pytest.approx(turns**2)


@pytest.mark.parametrize("applied", [1., 2.5])
def test_dipole_sum_is_divided_by_the_applied_field(applied):
    text = flat("bem", "2d")
    a, d = 1e-3, 5e-3
    alpha = .4*a*a
    c = np.linalg.solve(np.eye(2)-alpha*np.array([[0., 1/d**2], [1/d**2, 0.]]), alpha*applied*np.ones(2))
    formula = re.search(r"alpha_total = 2 m / B_0 = (2 alpha\(s\) / \(1 - alpha\(s\)/D\^2\))", text).group(1)
    expected = eval(formula.replace("2 alpha(s)", "2*alpha").replace("alpha(s)", "alpha").replace("^", "**"),
                    {"__builtins__": {}}, {"alpha": alpha, "D": d})
    assert re.search(r"alpha_total = (sum c / B_0)", text)
    assert np.sum(c)/applied == pytest.approx(expected, rel=1e-12)
    ratio = lambda a, d: eval(formula.replace("2 alpha(s)", "2*alpha").replace("alpha(s)", "alpha").replace("^", "**"),
                              {"__builtins__": {}}, {"alpha": a*a, "D": d})/(2*a*a)-1
    bound = float(re.search(r"about (\S+) in the PEC limit for a = 1 mm and D = 200 m", text).group(1))
    assert ratio(1e-3, 200.) == pytest.approx(bound, rel=1e-4)
    assert ratio(1., 3.) == pytest.approx(1/8)


def test_uniform_cell_field_drives_closed_currents_and_a_conditional_sum():
    text = flat("multiport", "all")
    assert "V_cell/mu_0, which is 1/L_1, not L_1" in text
    assert "curl E_2 = -B_1" in text and "zero net current in each isolated conductor" in text
    assert "mu_0/(4 pi)" in text and "Prescribe the average field" in text
    # Uniform B along z: E = -B x r/2 has the served curl.
    e = lambda r: -np.cross([0., 0., 1.], r)/2
    h, point = 1e-3, np.array([.3, -.2, .5])
    d = np.array([(e(point+h*axis)-e(point-h*axis))/(2*h) for axis in np.eye(3)])
    assert [d[1, 2]-d[2, 1], d[2, 0]-d[0, 2], d[0, 1]-d[1, 0]] == pytest.approx([0., 0., -1.])

    # B_z at the origin from unit z dipoles on a cubic lattice: shape decides the sum.
    def total(nz, nxy):
        x, y, z = np.meshgrid(*(np.arange(-n, n+1.) for n in (nxy, nxy, nz)), indexing="ij")
        r2 = x*x+y*y+z*z
        away = r2 > 0
        return np.sum((3*z*z-r2)[away]/r2[away]**2.5)
    cube, plate = total(20, 20), total(4, 60)
    assert abs(cube) < 1e-9 and plate < -4
    assert "converges only conditionally: its value depends on the shape of the summed region" in text


def test_insulated_part_of_the_mesh_is_rejected():
    ngsolve = pytest.importorskip("ngsolve")
    from netgen.geom2d import SplineGeometry
    from cln.diffusion import DiffusionCLN
    for second, ok in (("wall", True), ("open", False)):
        geometry = SplineGeometry()
        geometry.AddRectangle((0, 0), (1, 1), bc="wall", leftdomain=1)
        geometry.AddRectangle((2, 0), (3, 1), bc=second, leftdomain=2)
        mesh = ngsolve.Mesh(geometry.GenerateMesh(maxh=.5))
        build = lambda: DiffusionCLN(mesh, 1., 1., 1., dirichlet="wall", order=2)
        if ok:
            build()
        else:
            with pytest.raises(ValueError, match="insulated part"):
                build()
