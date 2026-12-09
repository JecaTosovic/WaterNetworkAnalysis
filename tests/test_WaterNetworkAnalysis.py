"""Unit and regression test for the WaterNetworkAnalysis package."""

import os
import shutil
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import numpy.testing as npt
import pytest
from ConservedWaterSearch.water_clustering import WaterClustering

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

DATA = Path(__file__).parent / "data"
TPR = str(DATA / "testtopgromacs.tpr")
XTC = str(DATA / "testtrjgromacs.xtc")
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
        ("PROBIS", ' -motif1 "[:A and (1,2)]" -motif2 "[:A and (1,2)]" '),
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


def test_extract_waters_from_trajectory():
    center = get_center_of_selection(
        get_selection_string_from_resnums(ACTIVE_SITE_RESNUMS),
        ALIGNED_XTC,
        TPR,
    )
    ox, H = extract_waters_from_trajectory(center, ALIGNED_XTC, TPR, save_file="w.dat")
    assert len(ox) > 0
    assert H.shape == (2 * len(ox), 3)
    assert np.loadtxt("w.dat").shape == (len(ox), 9)
    only_O = extract_waters_from_trajectory(center, ALIGNED_XTC, TPR, extract_only_O=True)
    npt.assert_allclose(only_O, ox)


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
    assert len(H) == 4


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
        align_mode="mda",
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
    assert not list(DATA.glob("*_every_*"))


def test_align_trajectory_validates_before_writing():
    with pytest.raises(ValueError, match="every"):
        align_trajectory(XTC, "out.xtc", "align.pdb", topology=TPR, every=0)
    with pytest.raises(ValueError, match="alignment mode"):
        align_trajectory(XTC, "out.xtc", "align.pdb", topology=TPR, align_mode="foo")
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


def test_align_and_extract_waters():
    # the raw test trajectory has waters split over the box; this one is whole
    center = get_center_of_selection("resname UBX", ALIGNED_XTC, TPR)
    ox, H = align_and_extract_waters(center, ALIGNED_XTC, "aligned.xtc", "align.pdb", TPR)
    assert len(ox) > 0
    assert H.shape == (2 * len(ox), 3)


def test_align_probis_requires_executable():
    with pytest.raises(ValueError, match="probis_exec"):
        align_trajectory(XTC, "out.xtc", "align.pdb", topology=TPR, align_mode="probis")


@pytest.mark.skipif(shutil.which("probis") is None, reason="ProBiS is not installed")
def test_align_probis():
    align_trajectory(
        trajectory=XTC,
        output_trj_file="aligned_trajectory.xtc",
        align_target_file_name="align.pdb",
        align_mode="probis",
        align_target=0,
        align_selection="protein",
        topology=TPR,
        probis_exec="probis",
    )
    assert Path("aligned_trajectory.xtc").is_file()


def test_density_map_units():
    densgro = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", ALIGNED_XTC, TPR), ALIGNED_XTC, TPR
    )
    trjpdbname = str(DATA / "testalignedtrj.pdb")
    denspdb = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", trjpdbname), trjpdbname
    )
    npt.assert_allclose(densgro.grid, denspdb.grid, atol=1e-3, rtol=1e-3)
