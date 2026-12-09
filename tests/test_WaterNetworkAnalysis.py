"""Unit and regression test for the WaterNetworkAnalysis package."""

import os
import shutil
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import numpy.testing as npt
import pytest

from WaterNetworkAnalysis import (
    align_trajectory,
    calculate_oxygen_density_map,
    extract_waters_from_trajectory,
    get_center_of_selection,
    get_selection_string_from_resnums,
    make_results_pdb_MDA,
)

GENERATED_TEST_FILES = (
    "test.pdb",
    "water.dx",
    "aligned_trajectory.xtc",
    "align.pdb",
    "probis",
    "tests/data/.testtrjgromacs.xtc_offsets.npz",
    "tests/data/.testtrjgromacs.xtc_offsets.lock",
    "tests/data/.testalignedtrj.xtc_offsets.npz",
    "tests/data/.testalignedtrj.xtc_offsets.lock",
    "tests/data/testtrjgromacs_0.xtc",
)


def _cleanup_generated_files():
    for path in GENERATED_TEST_FILES:
        Path(path).unlink(missing_ok=True)


@pytest.fixture(autouse=True)
def _cleanup_generated_files_fixture():
    _cleanup_generated_files()
    yield
    _cleanup_generated_files()


def test_make_results_pdb_MDA():
    fname = "tests/data/MSR_HDBSCAN.dat"
    typefname = "tests/data/MSR_HDBSCAN_Type.dat"
    water_type = []
    waterO = []
    waterH1 = []
    waterH2 = []
    coords = np.loadtxt(fname)
    if coords.shape[1] == 3:
        for i in coords:
            waterO.append(i)
    else:
        Opos = coords[:, :3]
        H1 = coords[:, 3:6]
        H2 = coords[:, 6:9]
        for i, j, k in zip(Opos, H1, H2, strict=False):
            waterO.append(i)
            waterH1.append(j)
            waterH2.append(k)
    types = np.loadtxt(typefname, dtype=str)
    for i in types:
        water_type.append(i)
    make_results_pdb_MDA(
        water_type=water_type,
        waterO=np.asarray(waterO),
        waterH1=np.asarray(waterH1),
        waterH2=np.asarray(waterH2),
        output_fname="test.pdb",
    )
    assert os.path.isfile("test.pdb")


def test_get_center_of_selection():
    u = mda.Universe("tests/data/3t74.pdb")
    u.select_atoms("protein").write("test.pdb")
    sel = u.select_atoms("resid 123")
    cc = get_center_of_selection(get_selection_string_from_resnums([123]), "test.pdb")
    npt.assert_allclose(cc, sel.center(None))


def test_calculate_oxygen_density_map():
    trjfname = "tests/data/testtrjgromacs.xtc"
    topfname = "tests/data/testtopgromacs.tpr"
    calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", trjfname, topfname),
        trjfname,
        topfname,
    )


def test_extract_waters_from_trajectory():
    altrj = "tests/data/testalignedtrj.xtc"
    topof = "tests/data/testtopgromacs.tpr"
    extract_waters_from_trajectory(
        get_center_of_selection(
            get_selection_string_from_resnums(
                [
                    111,
                    112,
                    113,
                    122,
                    133,
                    138,
                    139,
                    142,
                    143,
                    157,
                    166,
                    167,
                    169,
                    170,
                    203,
                    231,
                    232,
                    238,
                ]
            ),
            altrj,
            topof,
        ),
        altrj,
        topof,
    )
    # os.remove("tests/data/testalignedtrj.xtc_offsets.npz")
    # os.remove("tests/data/testalignedtrj.xtc_offsets.lock")


def test_extract_waters_from_trajectory_pdb_uneq_num_of_atoms():
    altrj = "tests/data/test_noneq_atom_num.pdb"
    extract_waters_from_trajectory(
        get_center_of_selection(
            "resname UBX",
            altrj,
        ),
        altrj,
    )


def test_extract_waters_from_trajectory_pdb_uneq_num_of_atoms_every():
    # the file has 3 MODELs: every=2 keeps frames 0 and 2, every=3 only frame 0
    altrj = "tests/data/test_noneq_atom_num.pdb"
    center = get_center_of_selection("resname UBX", altrj)
    frame0 = extract_waters_from_trajectory(center, altrj, every=3, extract_only_O=True)
    frames02 = extract_waters_from_trajectory(center, altrj, every=2, extract_only_O=True)
    assert len(frames02) > len(frame0)
    npt.assert_allclose(frames02[: len(frame0)], frame0)


def test_align_mda():
    align_trajectory(
        trajectory="tests/data/testtrjgromacs.xtc",
        output_trj_file="aligned_trajectory.xtc",
        align_target_file_name="align.pdb",
        align_mode="mda",
        align_target=0,
        align_selection="protein",
        topology="tests/data/testtopgromacs.tpr",
    )


def test_align_mda_every(tmp_path):
    # copy the input: the subsampled trajectory is written next to it
    trajectory = tmp_path / "testtrjgromacs.xtc"
    shutil.copy("tests/data/testtrjgromacs.xtc", trajectory)
    align_trajectory(
        trajectory=str(trajectory),
        output_trj_file=str(tmp_path / "aligned_trajectory.xtc"),
        align_target_file_name=str(tmp_path / "align.pdb"),
        align_mode="mda",
        align_target=0,
        align_selection="protein",
        topology="tests/data/testtopgromacs.tpr",
        every=2,
    )
    subsampled = mda.Universe(
        "tests/data/testtopgromacs.tpr", tmp_path / "testtrjgromacs_every_2.xtc"
    )
    full = mda.Universe("tests/data/testtopgromacs.tpr", trajectory)
    assert len(subsampled.trajectory) == len(full.trajectory[::2])


def test_align_mda_every_output_name_collision(tmp_path):
    output = tmp_path / "testtrjgromacs_every_2.xtc"
    with pytest.raises(Exception, match="subsampled trajectory"):
        align_trajectory(
            trajectory=str(tmp_path / "testtrjgromacs.xtc"),
            output_trj_file=str(output),
            align_target_file_name=str(tmp_path / "align.pdb"),
            topology="tests/data/testtopgromacs.tpr",
            every=2,
        )
    assert not output.exists()


@pytest.mark.xfail(reason="ProBiS alignment requires ProBiS installation")
def test_align_probis():
    align_trajectory(
        trajectory="tests/data/testtrjgromacs.xtc",
        output_trj_file="aligned_trajectory.xtc",
        align_target_file_name="align.pdb",
        align_mode="probis",
        align_target=0,
        align_selection="protein",
        topology="tests/data/testtopgromacs.tpr",
    )


def test_density_map_units():
    trjfname = "tests/data/testalignedtrj.xtc"
    topfname = "tests/data/testtopgromacs.tpr"
    densgro = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", trjfname, topfname),
        trjfname,
        topfname,
    )
    trjpdbname = "tests/data/testalignedtrj.pdb"
    denspdb = calculate_oxygen_density_map(
        get_center_of_selection("resname UBX", trjpdbname),
        trjpdbname,
    )
    npt.assert_allclose(densgro.grid, denspdb.grid, atol=1e-3, rtol=1e-3)
