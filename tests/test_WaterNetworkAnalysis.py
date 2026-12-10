"""Unit and regression test for the WaterNetworkAnalysis package."""

import os
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import numpy.testing as npt
import pytest
from ConservedWaterSearch.water_clustering import WaterClustering
from MDAnalysis.lib.mdamath import triclinic_vectors

from WaterNetworkAnalysis import (
    align_and_extract_waters,
    align_trajectory,
    calculate_oxygen_density_map,
    extract_waters_from_trajectory,
    get_center_of_selection,
    get_selection_string_from_resnums,
    make_results_pdb_MDA,
    read_results_and_make_pdb,
)
from WaterNetworkAnalysis.WaterNetworkAnalysis import _pbc_transformation

DATA = Path(__file__).parent / "data"
TPR = str(DATA / "testtopgromacs.tpr")
XTC = str(DATA / "testtrjgromacs.xtc")
# align_trajectory(XTC, "testalignedtrj.xtc", "align.pdb", topology=TPR, align_target=0)
ALIGNED_XTC = str(DATA / "testalignedtrj.xtc")
PROTEIN_PDB = str(DATA / "3t74.pdb")
NONEQ_PDB = str(DATA / "test_noneq_atom_num.pdb")
FAR_AWAY = np.array([500.0, 500.0, 500.0])
ACTIVE_SITE_RESNUMS = [111, 112, 113, 122, 133, 138, 139, 142, 143, 157]
ACTIVE_SITE_RESNUMS += [166, 167, 169, 170, 203, 231, 232, 238]
# O, H1, H2 of one water molecule
WATER = np.array([[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])


@pytest.fixture(autouse=True)
def _run_in_tmp_path(tmp_path, monkeypatch):
    # outputs land in a per-test directory, not the repository
    monkeypatch.chdir(tmp_path)


def _write_waters(
    path,
    resids=(1, 2),
    resname="HOH",
    h_names=("H1", "H2"),
    h_element="H",
    chains=None,
    elements=True,
):
    """Write a PDB with one water per resid, 3 Angstrom apart along x."""
    n = len(resids)
    u = mda.Universe.empty(
        3 * n,
        n_residues=n,
        n_segments=n,
        atom_resindex=np.repeat(range(n), 3),
        residue_segindex=range(n),
        trajectory=True,
    )
    u.add_TopologyAttr("name", ["O", *h_names] * n)
    u.add_TopologyAttr("resname", [resname] * n)
    u.add_TopologyAttr("resid", list(resids))
    if elements:
        u.add_TopologyAttr("elements", ["O", h_element, h_element] * n)
    if chains:
        u.add_TopologyAttr("chainID", np.repeat(chains, 3))
        u.add_TopologyAttr("segid", list(chains))
    shift = np.array([3.0, 0.0, 0.0])
    u.atoms.positions = np.concatenate([WATER + i * shift for i in range(n)])
    u.atoms.write(path)
    return str(path)


def _water_arrays(n):
    ox = np.array([[3.0 * i, 0, 0] for i in range(n)])
    return ox, ox + WATER[1], ox + WATER[2]


def test_make_results_pdb_MDA():
    coords = np.loadtxt(DATA / "MSR_HDBSCAN.dat")
    water_type = list(np.loadtxt(DATA / "MSR_HDBSCAN_Type.dat", dtype=str))
    make_results_pdb_MDA(
        water_type=water_type,
        waterO=coords[:, :3],
        waterH1=coords[:, 3:6],
        waterH2=coords[:, 6:9],
        output_fname="test.pdb",
    )
    u = mda.Universe("test.pdb")
    assert len(u.residues) == len(water_type)
    assert set(u.residues.resnames) == {"SOL"}
    assert "CRYST1    3.000" not in Path("test.pdb").read_text()


def test_make_results_pdb_categorise_with_protein_and_ligand():
    make_results_pdb_MDA(
        ["FCW", "HCW", "WCW"],
        *_water_arrays(3),
        output_fname="out.pdb",
        protein_file=PROTEIN_PDB,
        ligand_name="UBY",
        mode="categorise",
    )
    u = mda.Universe("out.pdb")
    waters = u.select_atoms("resname FCW HCW WCW")
    assert list(waters.residues.resnames) == ["FCW", "HCW", "WCW"]
    kept = u.select_atoms("protein or resname UBY")
    assert len(u.select_atoms("resname UBY")) > 0
    assert waters.resids.min() > kept.resids.max()


def test_make_results_pdb_keeps_protein_metadata():
    make_results_pdb_MDA(
        ["FCW"], *_water_arrays(1), "out.pdb", protein_file=PROTEIN_PDB, ligand_name="UBY"
    )
    src = mda.Universe(PROTEIN_PDB)
    u = mda.Universe("out.pdb")
    kept = u.select_atoms("not resname SOL")
    expected = src.select_atoms("protein or resname UBY")
    for attr in ("chainIDs", "segids", "elements", "record_types", "altLocs"):
        npt.assert_array_equal(getattr(kept, attr), getattr(expected, attr))
    npt.assert_array_equal(kept.occupancies, expected.occupancies)
    npt.assert_array_equal(kept.tempfactors, expected.tempfactors)
    assert set(kept.select_atoms("resname UBY").record_types) == {"HETATM"}
    waters = u.select_atoms("resname SOL")
    assert list(waters.elements) == ["O", "H", "H"]
    assert set(waters.record_types) == {"HETATM"}
    assert set(waters.chainIDs) == {"W"}
    npt.assert_allclose(u.dimensions, src.dimensions)


def test_make_results_pdb_several_ligand_resnames():
    make_results_pdb_MDA(
        ["FCW"],
        *_water_arrays(1),
        "out.pdb",
        protein_file=PROTEIN_PDB,
        ligand_name="UBY ZN CA",
    )
    u = mda.Universe("out.pdb")
    assert len(u.select_atoms("resname UBY")) > 0
    ions = u.select_atoms("resname ZN CA")
    assert sorted(ions.elements) == ["Ca"] * 4 + ["Zn"]
    assert set(ions.record_types) == {"HETATM"}


def test_make_results_pdb_oxygen_only():
    ox, H1, H2 = _water_arrays(2)
    make_results_pdb_MDA(["onlyO", "onlyO"], ox, [], [], "o.pdb", mode="cathegorise")
    u = mda.Universe("o.pdb")
    assert len(u.atoms) == 2
    assert set(u.residues.resnames) == {"OCW"}
    # per-water empty hydrogens, as read_results returns them
    make_results_pdb_MDA(["FCW", "onlyO"], ox, [H1[0], []], [H2[0], []], "mixed.pdb")
    assert len(mda.Universe("mixed.pdb").atoms) == 4


def test_make_results_pdb_rejects_unknown_mode_and_type():
    with pytest.raises(ValueError, match="unknown mode"):
        make_results_pdb_MDA(["FCW"], *_water_arrays(1), "x.pdb", mode="bogus")
    with pytest.raises(ValueError, match="unknown water types"):
        make_results_pdb_MDA(["XXX"], *_water_arrays(1), "x.pdb", mode="categorise")


def test_make_results_pdb_missing_ligand():
    with pytest.raises(ValueError, match="no ligand"):
        make_results_pdb_MDA(
            ["FCW"],
            *_water_arrays(1),
            "x.pdb",
            protein_file=PROTEIN_PDB,
            ligand_name="NOPE",
        )


def test_make_results_pdb_no_waters():
    no_waters = ([], np.empty((0, 3)), [], [])
    with pytest.raises(ValueError, match="no waters"):
        make_results_pdb_MDA(*no_waters, "empty.pdb")
    make_results_pdb_MDA(*no_waters, "p.pdb", protein_file=PROTEIN_PDB, ligand_name="UBY")
    u = mda.Universe("p.pdb")
    src = mda.Universe(PROTEIN_PDB)
    assert len(u.atoms) == len(src.select_atoms("protein or resname UBY"))
    npt.assert_allclose(u.dimensions, src.dimensions)


def test_read_results_and_make_pdb():
    ox, H1, H2 = _water_arrays(2)
    wc = WaterClustering(nsnaps=1)
    wc._water_type = ["FCW", "HCW"]
    wc._waterO, wc._waterH1, wc._waterH2 = list(ox), list(H1), list(H2)
    wc.save_results("results.dat")
    read_results_and_make_pdb(
        "results.dat",
        protein_file=PROTEIN_PDB,
        output_fname="results.pdb",
        mode="categorise",
    )
    u = mda.Universe("results.pdb")
    expected = np.c_[ox, H1, H2].reshape(-1, 3)
    npt.assert_allclose(u.select_atoms("resname FCW HCW").positions, expected, atol=1e-3)


@pytest.mark.parametrize(
    ("selection_type", "expected"),
    [
        ("MDA", "resnum 1 or resnum 2"),
        ("NGLVIEW", "1 or 2"),
        ("PYMOL", "resi 1+2"),
    ],
)
def test_get_selection_string_from_resnums(selection_type, expected):
    assert get_selection_string_from_resnums([1, 2], selection_type) == expected


def test_get_selection_string_from_resnums_invalid():
    with pytest.raises(ValueError, match="unknown selection_type"):
        get_selection_string_from_resnums([1], "foo")
    with pytest.raises(ValueError, match="empty"):
        get_selection_string_from_resnums([])


def test_get_center_of_selection():
    u = mda.Universe(PROTEIN_PDB)
    u.select_atoms("protein").write("test.pdb")
    sel = u.select_atoms("resid 123")
    cc = get_center_of_selection(get_selection_string_from_resnums([123]), "test.pdb")
    npt.assert_allclose(cc, sel.center(None))


@pytest.mark.parametrize(
    "function", [calculate_oxygen_density_map, extract_waters_from_trajectory]
)
def test_every_must_be_positive(function):
    with pytest.raises(ValueError, match="every"):
        function(np.zeros(3), ALIGNED_XTC, TPR, every=0)


def test_empty_selections_raise():
    with pytest.raises(ValueError, match="matches no atoms"):
        get_center_of_selection("resname NOPE", PROTEIN_PDB)
    with pytest.raises(ValueError, match="no water oxygens"):
        calculate_oxygen_density_map(FAR_AWAY, ALIGNED_XTC, TPR)
    # the selection sphere does not wrap around the periodic box
    with pytest.raises(ValueError, match="no waters"):
        extract_waters_from_trajectory(FAR_AWAY, ALIGNED_XTC, TPR)


def test_calculate_oxygen_density_map():
    density = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", XTC, TPR), XTC, TPR
    )
    assert Path("water.dx").is_file()
    assert density.grid.max() == pytest.approx(1.0)


def test_density_map_sigma_resolves_hydrogen_bonded_sites():
    # two water oxygens at hydrogen-bond distance: x = 0 and x = 2.8
    u = mda.Universe(_write_waters("w.pdb"))
    u.residues[1].atoms.translate([-0.2, 0.0, 0.0])
    u.atoms.write("w.pdb")
    center = np.array([1.5, 0.0, 0.0])

    def profile(**kwargs):
        grid = calculate_oxygen_density_map(
            center, "w.pdb", dist=5, delta=0.2, **kwargs
        ).grid
        _, j, k = np.unravel_index(grid.argmax(), grid.shape)
        return grid[:, j, k]  # along x, through both sites

    def n_maxima(p):
        return np.count_nonzero((p[1:-1] > p[:-2]) & (p[1:-1] > p[2:]))

    assert n_maxima(profile()) == 1
    assert n_maxima(profile(sigma=1.0)) == 2
    assert np.count_nonzero(profile(sigma=0)) == 2
    with pytest.raises(ValueError, match="sigma"):
        calculate_oxygen_density_map(center, "w.pdb", sigma=-1)


def test_extract_waters_from_trajectory():
    center = get_center_of_selection(
        get_selection_string_from_resnums(ACTIVE_SITE_RESNUMS),
        ALIGNED_XTC,
        TPR,
    )
    ox, H = extract_waters_from_trajectory(center, ALIGNED_XTC, TPR, save_file="w.dat")
    assert len(ox) > 0
    assert H.shape == (2 * len(ox), 3)
    saved = np.loadtxt("w.dat")
    assert saved.shape == (len(ox), 9)
    # the file holds O positions and O->H vectors, not H positions
    npt.assert_allclose(saved[:, :3], ox, atol=1e-5)
    npt.assert_allclose(saved[:, 3:6], H[::2] - ox, atol=1e-5)
    npt.assert_allclose(saved[:, 6:], H[1::2] - ox, atol=1e-5)
    only_O = extract_waters_from_trajectory(
        center, ALIGNED_XTC, TPR, extract_only_O=True, save_file="o.dat"
    )
    npt.assert_allclose(only_O, ox)
    npt.assert_allclose(np.loadtxt("o.dat"), ox, atol=1e-5)


@pytest.mark.parametrize("resname", ["HOH", "WAT", "TIP3"])
def test_extract_waters_default_selection_non_sol(tmp_path, resname):
    pdb = _write_waters(tmp_path / "w.pdb", resname=resname)
    oxygens = extract_waters_from_trajectory(np.zeros(3), pdb, extract_only_O=True)
    assert len(oxygens) == 2
    ox, H = extract_waters_from_trajectory(np.zeros(3), pdb)
    assert ox.shape == (2, 3)
    assert H.shape == (4, 3)


def test_extract_waters_deuterium(tmp_path):
    pdb = _write_waters(
        tmp_path / "dod.pdb", resname="DOD", h_names=("D1", "D2"), h_element="D"
    )
    ox, D = extract_waters_from_trajectory(np.zeros(3), pdb)
    assert len(ox) == 2
    assert len(D) == 4


def test_extract_waters_repeated_resids_across_chains(tmp_path):
    pdb = _write_waters(tmp_path / "dup.pdb", resids=(1, 1), chains=("A", "B"))
    ox, H = extract_waters_from_trajectory(np.zeros(3), pdb)
    assert len(ox) == 2
    # H1 and H2 of each water, in the order of the oxygens
    shift = np.array([3.0, 0.0, 0.0])
    npt.assert_allclose(H, np.r_[WATER[1:], WATER[1:] + shift], atol=1e-2)


def test_extract_waters_frame_without_waters(tmp_path):
    u = mda.Universe(_write_waters(tmp_path / "w.pdb"))
    start = u.atoms.positions
    trajectory = str(tmp_path / "traj.pdb")
    # the middle frame has no water inside the sphere
    with mda.Writer(trajectory, multiframe=True) as w:
        for shift in (0.0, 100.0, 0.0):
            u.atoms.positions = start + shift
            w.write(u.atoms)
    ox, H = extract_waters_from_trajectory(np.zeros(3), trajectory)
    assert ox.shape == (4, 3)
    assert H.shape == (8, 3)
    npt.assert_array_equal(ox[:2], ox[2:])
    only_O = extract_waters_from_trajectory(np.zeros(3), trajectory, extract_only_O=True)
    assert only_O.shape == (4, 3)


def test_extract_waters_from_trajectory_pdb_uneq_num_of_atoms():
    ox, H = extract_waters_from_trajectory(
        get_center_of_selection("resname UBX", NONEQ_PDB), NONEQ_PDB
    )
    assert H.shape == (2 * len(ox), 3)


def test_extract_waters_from_trajectory_pdb_uneq_num_of_atoms_every():
    # the file has 3 MODELs: every=2 keeps frames 0 and 2, every=3 only frame 0
    center = get_center_of_selection("resname UBX", NONEQ_PDB)
    frame0 = extract_waters_from_trajectory(
        center, NONEQ_PDB, every=3, extract_only_O=True
    )
    frames02 = extract_waters_from_trajectory(
        center, NONEQ_PDB, every=2, extract_only_O=True
    )
    assert len(frames02) > len(frame0)
    npt.assert_allclose(frames02[: len(frame0)], frame0)


def test_extract_waters_pdb_uneq_num_of_atoms_without_elements(tmp_path):
    models = []
    for n in (1, 2):
        model = _write_waters(tmp_path / "m.pdb", resids=range(1, n + 1), elements=False)
        atoms = [
            line
            for line in Path(model).read_text().splitlines(keepends=True)
            if line.startswith(("ATOM", "HETATM"))
        ]
        models += [f"MODEL     {n:4d}\n", *atoms, "ENDMDL\n"]
    trajectory = tmp_path / "traj.pdb"
    trajectory.write_text("".join(models))
    ox, H = extract_waters_from_trajectory(np.zeros(3), str(trajectory))
    assert len(ox) == 3
    assert len(H) == 6


def test_align_mda():
    align_trajectory(
        trajectory=XTC,
        output_trj_file="aligned_trajectory.xtc",
        align_target_file_name="align.pdb",
        align_target=0,
        align_selection="protein",
        topology=TPR,
    )
    aligned = mda.Universe(TPR, "aligned_trajectory.xtc")
    assert len(aligned.trajectory) == len(mda.Universe(TPR, XTC).trajectory)


def test_align_mda_every():
    align_trajectory(
        trajectory=XTC,
        output_trj_file="aligned_trajectory.xtc",
        align_target_file_name="align.pdb",
        align_target=0,
        topology=TPR,
        every=2,
    )
    aligned = mda.Universe(TPR, "aligned_trajectory.xtc")
    assert len(aligned.trajectory) == len(mda.Universe(TPR, XTC).trajectory[::2])
    # no subsampled copy of the input is written next to it
    assert not list(DATA.glob("testtrjgromacs_every_*"))


def test_align_trajectory_validates_before_writing():
    with pytest.raises(ValueError, match="every"):
        align_trajectory(XTC, "out.xtc", "align.pdb", topology=TPR, every=0)
    with pytest.raises(ValueError, match="matches no atoms"):
        align_trajectory(
            XTC, "out.xtc", "align.pdb", topology=TPR, align_selection="resname NOPE"
        )
    assert not Path("align.pdb").exists()


def test_align_trajectory_output_path_collision():
    # same file spelled differently must still be rejected
    with pytest.raises(ValueError, match="cannot be the same"):
        align_trajectory(XTC, os.path.relpath(XTC), "align.pdb", topology=TPR)


def test_align_mda_keeps_chain_ids():
    align_trajectory(
        trajectory=PROTEIN_PDB,
        output_trj_file="aligned.pdb",
        align_target_file_name="target.pdb",
        align_target=0,
    )
    original = mda.Universe(PROTEIN_PDB).atoms.chainIDs
    npt.assert_array_equal(mda.Universe("target.pdb").atoms.chainIDs, original)


def test_align_target_defaults_to_first_frame():
    # the frame get_center_of_selection reads; the protein is whole there
    align_trajectory(XTC, "aligned.xtc", "align.pdb", topology=TPR)
    raw = mda.Universe(TPR, XTC).select_atoms("protein").positions
    target = mda.Universe("align.pdb").select_atoms("protein").positions
    npt.assert_allclose(target, raw, atol=1e-3)


@pytest.mark.parametrize("align_target", [0, None])
def test_align_selection_lost_in_pdb(align_target):
    # a pdb truncates the segid; the target is selected with the topology
    sel = "segid seg_0_Protein_chain_A"
    if align_target is None:
        mda.Universe(TPR, XTC).atoms.write("align.pdb")
    align_trajectory(
        XTC,
        "aligned.xtc",
        "align.pdb",
        topology=TPR,
        align_target=align_target,
        align_selection=sel,
    )
    aligned = mda.Universe(TPR, "aligned.xtc").select_atoms(sel).positions
    target = mda.Universe(TPR, "align.pdb").select_atoms(sel).positions
    npt.assert_allclose(aligned, target, atol=0.01)


def test_align_and_extract_waters():
    # raw trajectory; the centre is taken from frame 0, the align target
    site = get_selection_string_from_resnums(ACTIVE_SITE_RESNUMS)
    center = get_center_of_selection(site, XTC, TPR)
    ox, H = align_and_extract_waters(
        center, XTC, "aligned.xtc", "align.pdb", TPR, align_target=0
    )
    assert len(ox) > 0
    assert H.shape == (2 * len(ox), 3)


def _max_bond(atomgroup):
    b = atomgroup.bonds.to_indices()
    p = atomgroup.universe.atoms.positions
    return np.linalg.norm(p[b[:, 0]] - p[b[:, 1]], axis=1).max()


@pytest.mark.parametrize("pbc", [True, False])
def test_align_raw_trajectory_pbc(pbc):
    # frame 4 of the raw trajectory has the protein split over the box
    align_trajectory(
        XTC, "aligned.xtc", "align.pdb", topology=TPR, align_target=0, pbc=pbc
    )
    u = mda.Universe(TPR, "aligned.xtc")
    protein = u.select_atoms("protein")
    reference = mda.Universe("align.pdb").select_atoms("protein").positions
    waters = u.select_atoms("resname SOL")
    max_bonds = []
    for _ in u.trajectory:
        max_bonds.append(_max_bond(protein))
        if pbc:
            assert np.sqrt(((protein.positions - reference) ** 2).sum(1).mean()) < 5
            assert _max_bond(waters) < 1.2
    assert (max(max_bonds) < 2.5) == pbc


def test_align_pbc_translation_invariance():
    # the same simulation written with the site at the box corner and atoms
    # wrapped into the box must give the same waters
    u = mda.Universe(TPR, XTC)
    ligand = u.select_atoms("resname UBX")
    with mda.Writer("shifted.xtc", u.atoms.n_atoms) as w:
        for _ in u.trajectory:
            u.atoms.translate(-ligand.center_of_geometry())
            u.atoms.wrap()
            w.write(u.atoms)
    align_trajectory(XTC, "aligned.xtc", "align.pdb", topology=TPR, align_target=0)
    align_trajectory(
        "shifted.xtc", "shifted_aligned.xtc", "align.pdb", topology=TPR, align_target=None
    )
    center = get_center_of_selection("resname UBX", "align.pdb")
    ox, _ = extract_waters_from_trajectory(center, "aligned.xtc", TPR)
    ox_shifted, _ = extract_waters_from_trajectory(center, "shifted_aligned.xtc", TPR)
    assert len(ox) > 0
    # every water has a partner within xtc precision; waters on the sphere
    # surface may flip in or out by rounding
    for a, b in ((ox, ox_shifted), (ox_shifted, ox)):
        partner = np.linalg.norm(a[:, None] - b[None], axis=2).min(axis=1)
        surface = np.abs(np.linalg.norm(a - center, axis=1) - 12.0) < 0.1
        assert (partner[~surface] < 0.1).all()


def test_align_output_has_no_box_and_realigns():
    # a fitted frame is rotated, so a box would no longer match it
    align_trajectory(XTC, "aligned.xtc", "align.pdb", topology=TPR)
    assert mda.Universe(TPR, "aligned.xtc").dimensions is None
    assert mda.Universe("align.pdb").dimensions is not None
    # aligning the aligned output again with defaults must not re-wrap waters
    align_trajectory("aligned.xtc", "realigned.xtc", "realign.pdb", topology=TPR)
    center = get_center_of_selection("resname UBX", "align.pdb")
    ox, _ = extract_waters_from_trajectory(center, "aligned.xtc", TPR)
    ox_again, _ = extract_waters_from_trajectory(center, "realigned.xtc", TPR)
    assert len(ox) > 0
    # waters on the sphere surface may flip in or out by xtc rounding
    for a, b in ((ox, ox_again), (ox_again, ox)):
        partner = np.linalg.norm(a[:, None] - b[None], axis=2).min(axis=1)
        surface = np.abs(np.linalg.norm(a - center, axis=1) - 12.0) < 0.1
        assert (partner[~surface] < 0.1).all()


def _chains_and_waters(box, bonds, rng):
    """Two 20-bead chains (1 A beads, 3 A gap) along a cell diagonal, waters."""
    tv = triclinic_vectors(np.array(box, dtype=np.float32))
    nb, nw = 40, 2000
    u = mda.Universe.empty(
        nb + 3 * nw,
        n_residues=nb + nw,
        atom_resindex=np.r_[np.arange(nb), nb + np.repeat(np.arange(nw), 3)],
        trajectory=True,
    )
    u.add_TopologyAttr("name", ["CA"] * nb + ["OW", "HW1", "HW2"] * nw)
    u.add_TopologyAttr("resname", ["ALA"] * nb + ["SOL"] * nw)
    u.add_TopologyAttr("resid", np.arange(1, nb + nw + 1))
    axis = tv.sum(axis=0) / np.linalg.norm(tv.sum(axis=0))
    beads = np.r_[np.arange(20), 22 + np.arange(20)][:, None] * axis
    oxygens = rng.random((nw, 3)) @ tv
    u.atoms.positions = np.r_[beads, (oxygens[:, None] + WATER).reshape(-1, 3)]
    u.dimensions = box
    if bonds:
        chain = [(i, i + 1) for i in range(nb - 1) if i != 19]
        water = [(o, o + h) for o in range(nb, nb + 3 * nw, 3) for h in (1, 2)]
        u.add_TopologyAttr("bonds", chain + water)
    return u, tv


@pytest.mark.parametrize("bonds", [True, False])
@pytest.mark.parametrize(
    "box",
    [[50, 50, 50, 90, 90, 90], [50, 50, 50, 70.53, 109.47, 70.53]],
    ids=["cubic", "truncated-octahedron"],
)
def test_pbc_transformation_synthetic(box, bonds):
    rng = np.random.default_rng(0)
    u, tv = _chains_and_waters(box, bonds, rng)
    site = u.select_atoms("resid 36:40")
    oxygens = u.select_atoms("name OW")
    # waters within 10 A of the site, over all periodic images
    images = np.array(np.meshgrid(*[range(-2, 3)] * 3)).reshape(3, -1).T @ tv
    shifted = oxygens.positions[:, None] + images - site.center_of_geometry()
    expected = set(oxygens.ix[np.linalg.norm(shifted, axis=2).min(axis=1) < 10])
    # raw MD output: arbitrary origin, every atom wrapped into the box
    u.atoms.translate(rng.random(3) @ tv)
    u.atoms.wrap()
    _pbc_transformation(u, "resname ALA", "resid 36:40")(u.trajectory.ts)
    beads = u.select_atoms("resname ALA").positions
    assert np.linalg.norm(np.diff(beads, axis=0), axis=1).max() < 3.5
    o, h1, h2 = (u.select_atoms(f"name {n}").positions for n in ("OW", "HW1", "HW2"))
    assert np.linalg.norm(h1 - o, axis=1).max() < 1.2
    assert np.linalg.norm(h2 - o, axis=1).max() < 1.2
    c = site.center_of_geometry()
    found = u.select_atoms(f"name OW and point {c[0]} {c[1]} {c[2]} 10", periodic=False)
    assert set(found.ix) == expected


def _beads(n_chains, box, extra=()):
    """20-bead chains along x (3 A spacing, 4 A apart) and one extra residue."""
    n = 20 * n_chains
    u = mda.Universe.empty(
        n + len(extra),
        n_residues=n + 1,
        atom_resindex=np.r_[np.arange(n), [n] * len(extra)],
        trajectory=True,
    )
    u.add_TopologyAttr("resname", ["ALA"] * n + ["SOL"])
    u.add_TopologyAttr("resid", np.arange(1, n + 2))
    chains = [
        np.c_[3.0 * np.arange(20), np.full(20, 4.0 * k), np.zeros(20)]
        for k in range(n_chains)
    ]
    u.atoms.positions = np.concatenate([*chains, np.reshape(extra, (-1, 3))])
    u.dimensions = box
    return u


@pytest.mark.parametrize("bonds", [True, False])
def test_pbc_transformation_side_by_side_chains(bonds):
    # chain B starts 57 A from where chain A ends, more than half the box
    u = _beads(2, [80, 80, 80, 90, 90, 90])
    if bonds:
        u.add_TopologyAttr("bonds", [(i, i + 1) for i in range(39) if i != 19])
    u.atoms.translate([37, 11, 5])
    u.atoms.wrap()
    _pbc_transformation(u, "resname ALA")(u.trajectory.ts)
    p = u.atoms.positions
    npt.assert_allclose(np.linalg.norm(p[20:40] - p[:20], axis=1), 4.0, atol=1e-3)
    npt.assert_allclose(np.linalg.norm(np.diff(p[:20], axis=0), axis=1), 3.0, atol=1e-3)


@pytest.mark.parametrize(("center", "expected"), [("resid 18:20", 10.0), (None, 60.0)])
def test_pbc_transformation_center(center, expected):
    # a water 10 A beyond the end of a 57 A chain in a 70 A box is nearer to
    # an image of the chain's centre than to the chain end
    water = [[67, 0, 0], [67.8, 0.6, 0], [66.2, 0.6, 0]]
    u = _beads(1, [70, 70, 70, 90, 90, 90], extra=water)
    u.atoms.translate([11, 5, 3])
    u.atoms.wrap()
    _pbc_transformation(u, "resname ALA", center)(u.trajectory.ts)
    p = u.atoms.positions
    assert np.linalg.norm(p[20] - p[19]) == pytest.approx(expected, abs=1e-3)


def test_align_mda_with_repartitioned_masses(monkeypatch):
    # hydrogen mass repartitioning: the topology masses differ from the
    # masses guessed for the pdb align target
    universe = mda.Universe

    def hmr_universe(*args, **kwargs):
        u = universe(*args, **kwargs)
        if args[0] == TPR:
            u.select_atoms("element H").masses = 3.024
        return u

    monkeypatch.setattr(mda, "Universe", hmr_universe)
    align_trajectory(XTC, "aligned.xtc", "align.pdb", topology=TPR, align_target=0)
    assert Path("aligned.xtc").is_file()
    # a reference of another size is read on its own, with guessed masses
    mda.Universe("align.pdb").select_atoms("protein").write("protein.pdb")
    align_trajectory(XTC, "fitted.xtc", "protein.pdb", topology=TPR, align_target=None)
    fitted = mda.Universe(TPR, "fitted.xtc").select_atoms("protein").positions
    reference = mda.Universe("protein.pdb").atoms.positions
    npt.assert_allclose(fitted, reference, atol=0.01)


def test_pbc_transformation_without_box():
    u = mda.Universe(_write_waters("w.pdb"))
    assert u.dimensions is None
    before = u.atoms.positions.copy()
    _pbc_transformation(u, "resid 1")(u.trajectory.ts)
    npt.assert_array_equal(u.atoms.positions, before)


def test_density_map_units():
    densgro = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", ALIGNED_XTC, TPR), ALIGNED_XTC, TPR
    )
    # the same trajectory as a multi-model PDB (Angstrom instead of nm)
    mda.Universe(TPR, ALIGNED_XTC).atoms.write("aligned.pdb", frames="all")
    denspdb = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", "aligned.pdb"), "aligned.pdb"
    )
    npt.assert_allclose(densgro.grid, denspdb.grid, atol=1e-3, rtol=1e-3)
