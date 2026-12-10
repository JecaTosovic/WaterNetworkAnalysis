from __future__ import annotations

import glob
import io
import os
import shlex
import shutil
import subprocess
import tempfile

import MDAnalysis as mda
import MDAnalysis.analysis.align
import numpy as np
from ConservedWaterSearch.utils import (
    get_orientations_from_positions,
    read_results,
)
from MDAnalysis.analysis.density import Density, DensityAnalysis
from MDAnalysis.guesser.default_guesser import DefaultGuesser
from MDAnalysis.lib.distances import minimize_vectors
from scipy.ndimage import gaussian_filter

# residue names written for each water type in "categorise" mode
_CATEGORY_RESNAMES = {"FCW": "FCW", "HCW": "HCW", "WCW": "WCW", "onlyO": "OCW"}


def generate_water_selection_string():
    """Returns a selection string for selecting water molecules.

    This function generates a string that can be used in MDAnalysis's
    select_atoms method to select water molecules from a molecular dynamics
    simulation. The selection string is based on common residue names used
    for water molecules across different simulation packages and water models.

    Returns:
        str: Selection command in form of a string, which can be used with
             MDAnalysis's select_atoms method.

    Example::

        # Generate water selection string
        water_selection_string = generate_water_selection_string()

        # Use the selection string to select water molecules
        u = mda.Universe('topology_file.top', 'trajectory_file.trr')
        water_molecules = u.select_atoms(water_selection_string)
    """
    # List of common residue names for water
    water_resnames = [
        "SOL",
        "WAT",
        "H2O",
        "TIP3",
        "TIP4",
        "TIP5",
        "SPC",
        "SPCE",
        "HOH",
        "DOD",
        "T3P",
        "T4P",
    ]

    # a single keyword, so it can be combined with "and" safely
    return "resname " + " ".join(water_resnames)


def get_selection_string_from_resnums(
    resids: list[int], selection_type: str = "MDA"
) -> str:
    """Return selection string for given residue ids.

    Returns the selection command string for different programs based on
    amioacid residue IDs list given.

    Args:
        resids (list[int]): list of aminoacid residue ids.
        selection_type (str, optional): selection program language.
            Options:"MDA", "PYMOL", "PROBIS" and "NGLVIEW" Defaults to
            "MDA".

    Returns:
        str: selection command in form of a string

    Raises:
        ValueError: if ``resids`` is empty or ``selection_type`` is unknown.

    Example::

        # list of resids
        resids = [8,12,143,144] # print PYMOL selection string
        get_selection_string_from_resnums(resids, selection_type =
        "PYMOL")
    """
    if len(resids) == 0:
        msg = "resids must not be empty"
        raise ValueError(msg)
    ids = [str(i) for i in resids]
    if selection_type == "MDA":
        return " or ".join(f"resnum {i}" for i in ids)
    if selection_type == "NGLVIEW":
        return " or ".join(ids)
    if selection_type == "PYMOL":
        return "resi " + "+".join(ids)
    if selection_type == "PROBIS":
        motif = ",".join(ids)
        return f' -motif1 "[:A and ({motif})]" -motif2 "[:A and ({motif})]" '
    msg = (
        f"unknown selection_type {selection_type!r}, must be one of "
        "MDA, PYMOL, PROBIS or NGLVIEW"
    )
    raise ValueError(msg)


def get_center_of_selection(
    selection: str, trajectory: str, topology: str | None = None
) -> np.ndarray:
    """Compute centre of selection with MDAnalysis.

    Calculates coordinates in xyz of the centre of selection using
    MDAnalysis.

    Args:
        selection (str): selection string for MDAnalysis
        trajectory (str): trajectory filename - anything that is
            accepted by MDAnalysis should work
        topology (str | None, optional): topology filename. Defaults to
            None.

    Returns:
        np.ndarray:
            returns array that contains coordinates of center of selection

    Raises:
        ValueError: if the selection matches no atoms.

    Example::

        # find center of active site defined by residue ids
        resids = [8,12,143,144]
        get_center_of_selection(
            get_selection_string_from_resnums(resids),
            trajectory="trajectory.xtc",
            topology="topology.tpr",
        )
    """
    if topology:
        u: mda.Universe = mda.Universe(topology, trajectory)
    else:
        u = mda.Universe(trajectory)
    s: mda.AtomGroup = u.select_atoms(selection)
    if len(s) == 0:
        msg = f"selection {selection!r} matches no atoms"
        raise ValueError(msg)
    return s.center(None)


def _ensure_elements(u: mda.Universe) -> None:
    """Guess elements from atom names for atoms that have none."""
    if not hasattr(u.atoms, "elements"):
        u.guess_TopologyAttrs(to_guess=["elements"])
        return
    # PDB readers leave unknown elements (e.g. deuterium) blank
    blank = u.atoms[u.atoms.elements == ""]
    if len(blank):
        blank.elements = DefaultGuesser(u).guess_types(blank.names)


def calculate_oxygen_density_map(
    selection_center: np.ndarray,
    trajectory: str,
    topology: str | None = None,
    dist: float = 12.0,
    delta: float = 0.4,
    every: int = 1,
    SOL: str | None = None,
    OW: str | None = None,
    output_name: str = "water.dx",
    sigma: float = 1.52,
) -> Density:
    """Generate oxygen density maps.

    Generate oxygen density maps using MDAnalysis.

    Args:
        selection_center (np.ndarray): center of selection
            around which waters will be selected.
        trajectory (str): trajectory filename.
        topology (str | None, optional): Topology filename if available.
            Defaults to None.
        dist (float, optional): distance around selection center inside
            which the oxygen will be selected. Defaults to 12.0.
        delta (float, optional): bin size for density map. Defaults to
            0.4 Angstroms.
        every (int, optional): Take every ``n_every`` snapshot instead
            of taking all the snapshots (every = 1) for alignment.
            Defaults to 1.
        SOL (str, optional): Residue name of the water residue. If ``None`` it
            will be determined automatically. Defaults to None.
        OW (str, optional): Name of the oxygen atom. If ``None`` it will
            be determined automatically. Defaults to None.
        output_name (str, optional): name of the output file, it should
            end with '.dx' . Defaults to "water.dx".
        sigma (float, optional): width (standard deviation), in Angstrom,
            of the Gaussian used to smooth the oxygen histogram; 0 means no
            smoothing. Peaks closer than about ``2 * sigma`` merge into
            one, so with the default, sites at hydrogen-bond distance
            (~2.8 Angstrom) may not be resolved; use about 1 Angstrom or
            less to separate them. Defaults to 1.52, the oxygen van der
            Waals radius.

    Returns:
        Density:
            returns MDA Density object containing the density map, the
            same grid that is written to ``output_name``: the smoothed
            oxygen occupancy scaled so that its maximum is 1. Contour
            levels are therefore relative to the highest peak and are not
            comparable between runs.

    Raises:
        ValueError: if ``every`` is not positive, ``sigma`` is negative or
            no water oxygens are found around ``selection_center``.

    Example::

        # Generate water oxygen density map near active site
        resids = [8,12,143,144]
        calculate_oxygen_density_map(
            get_center_of_selection(
                get_selection_string_from_resnums(resids),
                trajectory="trajectory.pdb",
            ),
            trajectory="trajectory.pdb",
        )
    """
    if every < 1:
        msg = "every must be a positive integer"
        raise ValueError(msg)
    if sigma < 0:
        msg = "sigma must not be negative"
        raise ValueError(msg)
    if topology:
        u: mda.Universe = mda.Universe(topology, trajectory)
    else:
        u = mda.Universe(trajectory)
    if SOL is None:
        water_selection = generate_water_selection_string()
    else:
        water_selection = "resname " + SOL
    if OW is None:
        oxygen_selection = "element O"
        _ensure_elements(u)
    else:
        oxygen_selection = "name " + OW
    ss: mda.AtomGroup = u.select_atoms(
        (
            f"{oxygen_selection} and {water_selection} and point "
            f"{selection_center[0]} {selection_center[1]} {selection_center[2]} "
            f"{dist}"
        ),
        updating=True,
        periodic=False,
    )
    D: DensityAnalysis = DensityAnalysis(
        ss,
        delta=delta,
        gridcenter=selection_center,
        xdim=dist * 2,
        ydim=dist * 2,
        zdim=dist * 2,
    )
    D.run(step=every)
    if D.results.density.grid.sum() == 0:
        msg = f"no water oxygens found within {dist} Angstrom of {selection_center}"
        raise ValueError(msg)
    probability_density = D.results.density.grid / D.results.density.grid.sum()
    smoothed_density = gaussian_filter(probability_density, sigma / delta)
    smoothed_density = smoothed_density / np.max(smoothed_density)
    # Put smoothed density into a Density object
    smoothed_density_obj = Density(
        grid=smoothed_density,
        edges=D.results.density.edges,
        parameters={"isDensity": True},
    )
    smoothed_density_obj.export(output_name, type="double")
    return smoothed_density_obj


def make_results_pdb_MDA(
    water_type: list[str],
    waterO: np.ndarray,
    waterH1: np.ndarray,
    waterH2: np.ndarray,
    output_fname: str | None,
    protein_file: str | None = None,
    ligand_name: str | None = None,
    mode: str = "SOL",
) -> None:
    """Generate pdb file with clustering results.

    The water molecules determined by the clustering procedure are
    written in a pdb file which also contains protein and the ligand.
    With no waters, only the protein and the ligand are written.
    Waters are labeled based on their hydrogen orientations (FCW for
    fully conserved, HCW for half conserved and WCW for weakly
    conserved). Uses MDAnalysis for construction of the pdb file.
    Waters are written as HETATM records in chain ``W``; the protein and
    ligand keep the chain IDs, elements, record types, B-factors and unit
    cell of ``protein_file``.
    First 4 arguments of the function can be read from the results file
    by using cws.utils.read_results() or directly from the
    ``cws.water_clustering.WaterClustering`` class.

    Args:
        water_type (list[str]): List of water types.
        waterO (np.ndarray): numpy array containing coordinates
            of conserved waters' oxygens.
        waterH1 (np.ndarray): numpy array containing coordinates
            of conserved waters' first hydrogen. Waters with an empty
            entry (or all waters, if ``waterH1`` is empty) are written
            as oxygen only.
        waterH2 (np.ndarray): numpy array containing coordinates
            of conserved waters' second hydrogen
        output_fname (str | None): name of the output pdb file. Must end in
            '.pdb'. If None, ``final_results_<mode>.pdb`` is used.
        protein_file (str | None, optional): file which contains protein
            and ligand. It should be aligned in the same way as the
            trajectory used for calculation of conserved waters. If None no
            protein is saved. Defaults to None.
        ligand_name (str | None, optional): residue name of the ligand.
            Several space-separated residue names are accepted, e.g.
            ``"UBY ZN CA"``. Only protein atoms and these residues are
            kept, so ions and cofactors are dropped unless named here.
            If None no ligand is saved. Defaults to None.
        mode (str, optional): mode in which conserved waters will be
            saved. Options:

                - "SOL" - default mode. Saves water molecules as SOL so that
                  visualisation softwares can recognise them as waters. No
                  distinction is made between different types of conserved
                  waters.
                - "categorise" (or "cathegorise") - categorises the waters
                  according to hydrogen orienation into fully conserved (FCW),
                  half-coserved (HCW) and weakly conserved (WCW). Oxygen only
                  waters (onlyO) are named OCW. This mode makes visualisers
                  not able to recognise the waters as water/sol but usefull
                  for interpreting results.

    Raises:
        ValueError: for an unknown ``mode`` or water type, if
            ``ligand_name`` matches no atoms in ``protein_file``, or if
            there are no waters and no protein or ligand atoms to write.

    Example::

        # Generate pdb results file
        make_results_pdb_MDA(
            *cws.utils.read_results("results.dat"),
            output_fname = 'results.pdb',
            mode = 'categorise'
        )
    """
    if mode not in ("SOL", "categorise", "cathegorise"):
        msg = f"unknown mode {mode!r}, must be SOL or categorise"
        raise ValueError(msg)
    if mode == "SOL":
        resnames = ["SOL"] * len(water_type)
    else:
        unknown = set(water_type) - _CATEGORY_RESNAMES.keys()
        if unknown:
            msg = f"unknown water types {sorted(unknown)}"
            raise ValueError(msg)
        resnames = [_CATEGORY_RESNAMES[t] for t in water_type]
    groups: list[mda.AtomGroup] = []
    if protein_file is not None:
        us: mda.Universe = mda.Universe(protein_file)
        groups.append(us.select_atoms("protein"))
        if ligand_name:
            ligand = us.select_atoms("resname " + str(ligand_name))
            if len(ligand) == 0:
                msg = f"no ligand with residue name {ligand_name} in {protein_file}"
                raise ValueError(msg)
            groups.append(ligand)
        groups = [g for g in groups if len(g)]
    # number waters after the protein and ligand so their resids do not clash
    first_resid = max((g.resids.max() for g in groups), default=1) + 1
    # waters
    n_residues: int = len(water_type)
    if n_residues == 0:  # MDAnalysis cannot merge or write an empty AtomGroup
        if not groups:
            msg = "no waters and no protein or ligand atoms to write"
            raise ValueError(msg)
        newU = mda.Merge(*groups)
        newU.dimensions = us.dimensions
        newU.atoms.write(output_fname or f"final_results_{mode}.pdb")
        return
    if len(waterH1) == 0:
        waterH1 = waterH2 = [[]] * n_residues
    names: list[str] = []
    positions: list = []
    resindices: list[int] = []
    bonds: list[tuple[int, int]] = []
    looper = zip(water_type, waterO, waterH1, waterH2, strict=True)
    for i, (_, Opos, H1pos, H2pos) in enumerate(looper):
        o = len(names)
        names.append("O")
        positions.append(Opos)
        if len(H1pos):
            names += ["H1", "H2"]
            positions += [H1pos, H2pos]
            bonds += [(o, o + 1), (o, o + 2)]
        resindices += [i] * (len(names) - o)
    waters = mda.Universe.empty(
        len(names),
        n_residues=n_residues,
        atom_resindex=resindices,
        residue_segindex=[0] * n_residues,
        trajectory=True,
    )  # necessary for adding coordintes
    waters.add_TopologyAttr("name", names)
    waters.add_TopologyAttr("type", [n[0] for n in names])
    waters.add_TopologyAttr("resname", resnames)
    waters.add_TopologyAttr("resid", range(first_resid, first_resid + n_residues))
    # Merge keeps only attributes every group has, so give the waters all the
    # PDB ones or they are dropped from the protein and ligand too
    waters.add_TopologyAttr("elements", [n[0] for n in names])
    waters.add_TopologyAttr("record_types", ["HETATM"] * len(names))
    waters.add_TopologyAttr("occupancies", [1.0] * len(names))
    waters.add_TopologyAttr("chainIDs", ["W"] * len(names))
    waters.add_TopologyAttr("segids", ["W"])
    for attr in ("tempfactors", "altLocs", "icodes", "formalcharges"):
        waters.add_TopologyAttr(attr)
    waters.atoms.positions = np.array(positions, dtype=float)
    waters.add_TopologyAttr("bonds", bonds)
    newU = mda.Merge(*groups, waters.atoms)
    if protein_file is not None:
        newU.dimensions = us.dimensions
    if output_fname is None:
        output_fname = f"final_results_{mode}.pdb"
    newU.atoms.write(output_fname)


def extract_waters_from_trajectory(
    selection_center: np.ndarray,
    trajectory: str,
    topology: str | None = None,
    dist: float = 12.0,
    every: int = 1,
    SOL: str | None = None,
    OW: str | None = None,
    HW: str | None = None,
    extract_only_O: bool = False,
    save_file: str | None = None,
) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    """Extract waters for clustering analysis.

    Calculates water (oxygen and hydrogen) coordinates for all the
    waters in the aligned trajectory using MDAnalysis for further use in water
    clustering. The trajectory should be aligned previously, e.g. with
    :py:meth:`align_trajectory`, which also makes the waters around the site
    whole and complete. Periodic images are not considered here.

    Args:
        selection_center (np.ndarray): coordinates of selection
            center around which waters will be selected.
        trajectory (str): Trajectory file name.
        topology (str | None, optional): Topology file name. Defaults to None.
        dist (float, optional): Distance around the center of selection
            inside which water molecules will be sampled. Defaults to 12.0.
        every (int, optional): Take every ``every`` snapshot instead of
            taking all the snapshots (every = 1) for alignment. Defaults
            to 1.
        SOL (str, optional): Residue name of the water residue. If ``None`` it
            will be determined automatically. Defaults to None.
        OW (str, optional): Name of the oxygen atom. If ``None`` it will
            be determined automatically. Defaults to None.
        HW (str, optional): Name of the hydrogen atom in water. Names
            checked will be the provided name and the name with a 1 or 2
            appended. If ``None`` hydrogen and deuterium atoms are
            determined automatically. Defaults to None.
        extract_only_O (bool, optional): If ``True`` only oxygen atom
            positions. Defaults to False.
        save_file (str | None, optional): Text file (``np.savetxt``) to
            save the waters to, one row per water. If ``extract_only_O`` is
            ``False`` it has 9 columns: the oxygen position, then the O->H1
            and O->H2 vectors (hydrogen minus oxygen position, not
            normalised), i.e. the output of
            :py:func:`ConservedWaterSearch.utils.get_orientations_from_positions`
            that CWS clustering takes as ``Odata, H1, H2``
            (``d = np.loadtxt(save_file)``, then
            ``d[:, :3], d[:, 3:6], d[:, 6:]``). Unlike the returned
            hydrogen positions, the file holds these vectors. If
            ``extract_only_O`` is ``True`` it has 3 columns, the oxygen
            positions. If ``None`` nothing is saved. Defaults to None.

    Returns:
        np.ndarray or tuple[np.ndarray, np.ndarray]:
            returns xyz numpy arrays that contain coordinates of oxygens,
            and combined array of hydrogen 1 and hydrogen 2 coordinates.
            If ``extract_only_O`` is True, returns only oxygen coordinates.

    Raises:
        ValueError: if ``every`` is not positive, no waters are found around
            ``selection_center`` or a water does not have exactly two
            hydrogens.

    Example::

        # Generate water coordinates for clustering analysis
        resids = [8,12,143,144]
        coordO, coordH = extract_waters_from_trajectory(
            get_center_of_selection(
                get_selection_string_from_resnums(resids),
                trajectory="trajectory.xtc",
                topology="topology.tpr",
            ),
            trajectory = 'trajectory.xtc',
            topology = 'topology.tpr'
        )
    """
    if every < 1:
        msg = "every must be a positive integer"
        raise ValueError(msg)
    if topology:
        u = mda.Universe(topology, trajectory)
    else:
        u = mda.Universe(trajectory)
    if SOL is None:
        water_selection = generate_water_selection_string()
    else:
        water_selection = "resname " + SOL
    if OW is None:
        oxygen_selection = "element O"
    else:
        oxygen_selection = "name " + OW
    if HW is None:
        hydrogen_selection = "element H D"
    else:
        hydrogen_selection = "name " + HW + " or name " + HW + "1 or name " + HW + "2"
    need_elements = (HW is None and extract_only_O is False) or OW is None
    if need_elements:
        _ensure_elements(u)
    oxygen_sphere = (
        f"{oxygen_selection} and {water_selection} and point "
        f"{selection_center[0]} {selection_center[1]} {selection_center[2]} {dist}"
    )
    coordsH: list = []
    coordsO: list = []

    def extract_frame(universe: mda.Universe, frame: int) -> None:
        oxygens = universe.select_atoms(oxygen_sphere, periodic=False)
        # one (n, 3) array per frame; positions is a copy, not the reused frame buffer
        coordsO.append(oxygens.positions)
        if extract_only_O:
            return
        # group hydrogens by residue, which keeps waters apart even when
        # resids repeat across chains or segments
        hydrogens = oxygens.residues.atoms.select_atoms(hydrogen_selection)
        hydrogens = hydrogens[np.argsort(hydrogens.resindices, kind="stable")]
        first = np.searchsorted(hydrogens.resindices, oxygens.resindices)
        last = np.searchsorted(hydrogens.resindices, oxygens.resindices, side="right")
        n_hydrogens = last - first
        if (n_hydrogens != 2).any():
            i = np.flatnonzero(n_hydrogens != 2)[0]
            msg = (
                f"Water {oxygens[i].resid} has {n_hydrogens[i]} hydrogens instead "
                f"of 2 in frame {frame}."
            )
            raise ValueError(msg)
        coordsH.append(hydrogens.positions[np.c_[first, first + 1].ravel()])

    mismatch_detected = False
    if is_pdb_file(trajectory):
        # Detect if any frame has a different number of atoms
        expected_n_atoms = len(u.atoms)
        try:
            for ts in u.trajectory:
                if ts.n_atoms != expected_n_atoms:
                    mismatch_detected = True
                    break
        except (ValueError, IndexError):
            # IndexError: a later MODEL has more atoms than the first
            mismatch_detected = True
    if mismatch_detected:
        # read each MODEL … ENDMDL block as its own universe
        model_counter = 0
        buffer_lines = None
        with open(trajectory) as f:
            for line in f:
                if line.startswith("MODEL"):
                    buffer_lines = [line] if model_counter % every == 0 else None
                    model_counter += 1
                elif buffer_lines is not None:
                    buffer_lines.append(line)
                    if line.startswith("ENDMDL"):
                        u_frame = mda.Universe(
                            io.StringIO("".join(buffer_lines)), format="PDB"
                        )
                        if need_elements:
                            _ensure_elements(u_frame)
                        extract_frame(u_frame, model_counter - 1)
                        buffer_lines = None
    else:
        for ts in u.trajectory[::every]:
            extract_frame(u, ts.frame)
    if not any(map(len, coordsO)):
        msg = f"no waters found within {dist} Angstrom of {selection_center}"
        raise ValueError(msg)
    Odata: np.ndarray = np.concatenate(coordsO)
    if extract_only_O is False:
        coordsH = np.concatenate(coordsH)
        Opos, H1, H2 = get_orientations_from_positions(Odata, coordsH)
        # saves O positions and O->H vectors, not the returned H positions; the
        # call also raises for O-H > 1.2 A (waters broken across periodic images)
        if save_file is not None:
            np.savetxt(save_file, np.c_[Opos, H1, H2])
        return Odata, coordsH
    if save_file is not None:
        np.savetxt(save_file, Odata)
    return Odata


def _pbc_transformation(
    u: mda.Universe,
    align_selection: str = "protein",
    center_selection: str | None = None,
):
    """Return an on-the-fly transformation that undoes periodic wrapping.

    The solute (the molecules containing ``align_selection``, or its residues
    if the topology has no bonds) is made whole and its pieces (chains, or
    residues without bonds) are placed next to the residues already placed.
    Every other residue is made whole and moved to its periodic image
    nearest the centre of ``center_selection`` (default:
    ``align_selection``), so a sphere around that centre is fully populated.
    Frames without box dimensions are left unchanged.

    MDAnalysis' ``unwrap`` is not used: its ``make_whole`` leaves a molecule
    broken when all its atoms lie within half a box of the first atom, which
    happens for proteins longer than half the box.
    """
    sel = u.select_atoms(align_selection)
    center = u.select_atoms(center_selection) if center_selection else sel
    if len(center) == 0:
        msg = f"pbc_center {center_selection!r} matches no atoms"
        raise ValueError(msg)
    if hasattr(u.atoms, "bonds") and len(u.atoms.bonds):
        solute = u.atoms[np.isin(u.atoms.fragindices, np.unique(sel.fragindices))]
        inter = np.sort(u.atoms.resindices[solute.bonds.to_indices()], axis=1)
        linked = set(map(tuple, inter[inter[:, 0] != inter[:, 1]]))
    else:
        solute = sel.residues.atoms
        linked = set()
    r = solute.resindices
    res_start = np.r_[0, np.flatnonzero(np.diff(r)) + 1]
    res_end = np.r_[res_start[1:], len(r)]
    # a piece is a run of residues bonded to the next one (a chain); within a
    # piece consecutive atoms are close to each other
    piece = [0] + [
        k
        for k in range(1, len(res_start))
        if (r[res_start[k] - 1], r[res_start[k]]) not in linked
    ]
    piece_end = [*piece[1:], len(res_start)]
    center_outside = not np.isin(center.ix, solute.ix).all()
    rest = u.atoms - solute
    _, first, inverse = np.unique(rest.resindices, return_index=True, return_inverse=True)
    first = first[inverse]  # first atom of each atom's residue

    def wrap_rest(c: np.ndarray, box: np.ndarray) -> None:
        # residues whole around their first atom, at the image nearest c
        pos = rest.positions
        anchor = pos[first]
        c = c.astype(np.float32)
        rest.positions = (
            c + minimize_vectors(anchor - c, box) + minimize_vectors(pos - anchor, box)
        )

    def transform(ts):
        box = ts.dimensions
        if box is None:
            return ts
        pos = solute.positions.astype(np.float64)
        pos[1:] = pos[0] + np.cumsum(minimize_vectors(np.diff(pos, axis=0), box), axis=0)
        res_center = np.add.reduceat(pos, res_start, axis=0)
        res_center /= (res_end - res_start)[:, None]
        for a, b in zip(piece[1:], piece_end[1:], strict=True):
            # move the piece by a box vector next to the residues already placed
            s, e = res_start[a], res_end[b - 1]
            c = pos[s:e].mean(axis=0)
            d = minimize_vectors(res_center[:a] - c, box)
            j = np.argmin((d * d).sum(axis=1))
            shift = res_center[j] - d[j] - c
            pos[s:e] += shift
            res_center[a:b] += shift
        solute.positions = pos
        if center_outside:
            # a centre outside the solute (e.g. a ligand) is placed first
            wrap_rest(sel.center_of_geometry(), box)
        wrap_rest(center.center_of_geometry(), box)
        return ts

    return transform


def __align_mda(
    mob: mda.Universe,
    pdb_to_align_to: str,
    output_trj_file: str,
    align_selection: str = "protein",
    every: int = 1,
) -> None:
    """Alignment via MDAnalysis.

    This function is not ment to be used directly. Use align_trajectory instead.

    Args:
        mob (mda.Universe): universe of the unaligned trajectory.
        pdb_to_align_to (str): pdb file that containes the reference
            state to align to.
        output_trj_file (str): output file trajectory will be saved to.
        align_selection (str, optional): selection to align to. Defaults
            to "protein".
        every (int, optional): Align and write every ``every`` snapshot.
            Defaults to 1.
    """
    ref: mda.Universe = mda.Universe(pdb_to_align_to)
    # masses of the pdb reference are guessed, so they differ from the
    # topology for e.g. hydrogen mass repartitioning
    mda.analysis.align.AlignTraj(
        mob, ref, select=align_selection, filename=output_trj_file, match_atoms=False
    ).run(step=every)


def __align_probis(
    u: mda.Universe,
    pdb_to_align_to: str,
    output_trj_file: str,
    probis_exec: str,
    align_selection: str = "protein",
    every: int = 1,
) -> None:
    """Alignment function that uses probis.

    This function is not ment to be used directly. Use align_trajectory
    instead.Uses probis algorithm for alignment. See
    `this link <http://insilab.org/probis-algorithm/>`__ for more info.
    ProBiS is run in a temporary directory, so no files are created or
    removed in the working directory.

    Args:
        u (mda.Universe): universe of the unaligned trajectory, with the
            aligned atoms in chain A.
        pdb_to_align_to (str): pdb file that containes the reference
            state to align to.
        output_trj_file (str): output file trajectory will be saved to.
        probis_exec (str): Executable to run probis algorithm: a path, or a
            name found in the current working directory or on ``PATH``.
        align_selection (str, optional): selection to align to. Defaults
            to "protein".
        every (int, optional): Align and write every ``every`` snapshot.
            Defaults to 1.
    """
    if os.path.exists(probis_exec):
        executable = os.path.abspath(probis_exec)
    else:
        executable = shutil.which(probis_exec)
    if executable is None:
        msg = f"probis executable {probis_exec!r} not found"
        raise FileNotFoundError(msg)
    if align_selection == "protein":
        sele: list[str] = []
    else:
        sele = shlex.split(align_selection)
    with (
        tempfile.TemporaryDirectory() as tmp,
        mda.Writer(output_trj_file, multiframe=True) as W,
    ):
        shutil.copy(pdb_to_align_to, os.path.join(tmp, "ref.pdb"))
        for snap in u.trajectory[::every]:
            u.atoms.write(os.path.join(tmp, "mobile.pdb"))
            subprocess.run(
                [
                    executable,
                    "-compare",
                    "-super",
                    *sele,
                    *("-f1", "ref.pdb", "-c1", "A", "-f2", "mobile.pdb", "-c2", "A"),
                ],
                cwd=tmp,
                check=True,
            )
            # probis numbers its alignments; 0 is the best one
            best = glob.glob(os.path.join(tmp, "*.0.rota.pdb"))
            if len(best) != 1:
                msg = f"probis wrote {len(best)} best alignments for frame {snap.frame}"
                raise RuntimeError(msg)
            newal: mda.Universe = mda.Universe(best[0])
            # add cell dimensions and other missing info?
            newal.dimensions = snap.dimensions
            # append snapshot to new trajectory
            W.write(newal.atoms)
            newal.trajectory.close()
            for rota in glob.glob(os.path.join(tmp, "*.rota.pdb")):
                os.remove(rota)


def align_trajectory(
    trajectory: str,
    output_trj_file: str,
    align_target_file_name: str,
    topology: str | None = None,
    every: int = 1,
    align_mode: str = "mda",
    align_target: int | None = 0,
    align_selection: str = "protein",
    probis_exec: str | None = None,
    pbc: bool = True,
    pbc_center: str | None = None,
) -> None:
    """Align the trajectory.

    Before running water clustering for identification of conserved
    water molecules the trajectory should be aligned first. Alignment
    can be done via MDAnalysis or using the probis algorithm. Whole
    protein is aligned by default. To select the align reference state
    either select an integer for ``align_target`` and specify a file name to
    which the align target will be saved to with ``align_target_file_name``
    OR set align_target to ``None`` and ``align_target_file_name`` will be read
    and used as align target.

    .. versionchanged:: 0.6.0
        Periodic wrapping is undone before aligning by default
        (``pbc=True``). For a trajectory that is already fitted, e.g. with
        ``gmx trjconv -fit`` or by an earlier alignment, this moves waters to
        wrong periodic images and changes the extracted waters without any
        error: pass ``pbc=False`` for such input. ``align_target`` defaults
        to the first frame (0) instead of the last (-1).

    By default (``pbc=True``) periodic wrapping is undone frame by frame
    before aligning, using an MDAnalysis on-the-fly transformation: the
    molecules of ``align_selection`` are made whole and their chains kept
    together, and every other residue (waters, ions, ligands) is made whole
    and placed at its periodic image nearest the centre of ``pbc_center``
    (default ``align_selection``). Waters around the site are then complete
    and whole in the aligned trajectory and in the align target, whatever
    the box the simulation wrote. Notes:

        - The input must be a raw (not yet fitted) trajectory with box
          dimensions; frames without a box are left unchanged. Pass
          ``pbc=False`` for a trajectory that is already fitted (e.g. with
          ``gmx trjconv -fit``), since its box no longer matches the
          coordinates and waters would be moved to wrong images.
        - The radius later used to select waters must be smaller than half
          the shortest periodic image distance of the box.
        - Pass the site as ``pbc_center`` (e.g. the active site residues or
          a ligand): with the default, waters around a site far from the
          centre of ``align_selection`` can be taken from the wrong image.
        - Without bonds in the topology, chains are recognised residue by
          residue, each placed next to the residues before it.
        - The site centre used for water extraction must be in the
          coordinates of the align target: take it from the aligned
          trajectory or ``align_target_file_name``, or from frame
          ``align_target`` of the raw trajectory if the site is whole there.

    Args:
        trajectory (str): File name containing unaligned trajectory.
        output_trj_file (str): output file name for aligned trajectory.
        align_target_file_name (str): File name for saving the align
            target (usually pdb) if ``align_target`` is int. If align target is
            ``None``, the align target will be read from this file instead.
        topology (str | None, optional): Topology file name. Defaults to
            ``None``.
        every (int, optional): Take every ``every`` snapshot instead
            of taking all the snapshots (every = 1) for alignment. Only
            these snapshots are written to ``output_trj_file``. Defaults
            to 1.
        align_mode (str, optional): Align algorithm to use. "mda"
            uses MDAnalysis while "probis" uses the probis algorithm.
            Defaults to "mda".
        align_target (int | None, optional): Align target. If ``None`` the
            align target is read from the ``align_target_file_name``. If a
            number is given uses the given snapshot of the trajectory as
            the align target. If -1 uses the last snapshot. Defaults to
            0, the frame :py:meth:`get_center_of_selection` reads.
        align_selection (str, optional): Selection to align to. Defaults
            to "protein".
        probis_exec (str | None, optional): location of probis
            executable if probis is used. Must be provided if ``align_mode`` is
            "probis".
        pbc (bool, optional): Undo periodic wrapping before aligning. Must
            be False for an already fitted trajectory. Defaults to True.
        pbc_center (str | None, optional): Selection around whose centre the
            waters are placed when ``pbc`` is True. Defaults to None, which
            uses ``align_selection``.

    Raises:
        ValueError: for an invalid ``every`` or ``align_mode``, or if an
            output file would overwrite an input file.

    Example::

        # align the trajectory and save to a file
        align_trajectory(
            trajectory="trajectory.xtc",
            output_trj_file="aligned_trajectory.xtc",
            align_target_file_name='aligned.pdb', align_mode="mda",
            align_target=0, align_selection="protein",
            topology="topology.tpr",
        )
    """
    if every < 1:
        msg = "every must be a positive integer"
        raise ValueError(msg)
    if align_mode not in ("mda", "probis"):
        msg = "wrong alignment mode, must be probis or mda"
        raise ValueError(msg)
    if align_mode == "probis" and probis_exec is None:
        msg = (
            "probis_exec must be provided or probis must be installed in the "
            "current working directory."
        )
        raise ValueError(msg)
    inputs = {os.path.realpath(p) for p in (trajectory, topology) if p is not None}
    target = os.path.realpath(align_target_file_name)
    if os.path.realpath(output_trj_file) in inputs | {target}:
        msg = (
            "output_trj_file name cannot be the same as "
            "trajectory, topology or align_target_file_name"
        )
        raise ValueError(msg)
    if target in inputs:
        msg = "align_target_file_name name cannot be the same as trajectory or topology"
        raise ValueError(msg)
    if topology:
        u: mda.Universe = mda.Universe(topology, trajectory)
    else:
        u = mda.Universe(trajectory)
    if len(u.select_atoms(align_selection)) == 0:
        msg = f"align_selection {align_selection!r} matches no atoms"
        raise ValueError(msg)
    if pbc:
        u.trajectory.add_transformations(
            _pbc_transformation(u, align_selection, pbc_center)
        )
    if align_mode == "probis":
        # probis compares chain A of both structures
        u.select_atoms(align_selection).segments.segids = "A"
        u.add_TopologyAttr("chainIDs")
        u.select_atoms(align_selection).chainIDs = "A"
    if align_target is not None:
        u.atoms.write(align_target_file_name, frames=u.trajectory[[int(align_target)]])
    if align_mode == "probis":
        __align_probis(
            u,
            pdb_to_align_to=align_target_file_name,
            output_trj_file=output_trj_file,
            probis_exec=probis_exec,
            align_selection=align_selection,
            every=every,
        )
    else:
        __align_mda(
            u,
            pdb_to_align_to=align_target_file_name,
            output_trj_file=output_trj_file,
            align_selection=align_selection,
            every=every,
        )


def align_and_extract_waters(
    center_for_water_selection: np.ndarray,
    trajectory: str,
    aligned_trajectory_filename: str,
    align_target_file_name: str,
    topology: str | None = None,
    every: int = 1,
    align_mode: str = "mda",
    align_target: int | None = 0,
    align_selection: str = "protein",
    probis_exec: str | None = None,
    dist: float = 12.0,
    SOL: str | None = None,
    OW: str | None = None,
    HW: str | None = None,
    pbc: bool = True,
    pbc_center: str | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Align and extracts waters from trajectory.

    Aligns the trajectory first and then extracts water molecules for
    further water clustering analysis. If trajectory has already been
    aligned, one can use :py:meth:`extract_waters_from_trajectory` to
    extract the water molecules for water clustering analysis.

    .. versionchanged:: 0.6.0
        Periodic wrapping is undone before aligning by default
        (``pbc=True``), see :py:meth:`align_trajectory`. For a trajectory
        that is already fitted, e.g. with ``gmx trjconv -fit`` or by an
        earlier alignment, this moves waters to wrong periodic images and
        changes the extracted waters without any error: pass ``pbc=False``
        for such input. ``align_target`` defaults to the first frame (0)
        instead of the last (-1).

    Args:
        center_for_water_selection (np.ndarray): Coordiantes
            around which all water molecules inside a radius ``dist``
            will be seleceted for water clustering analysis. They must be
            in the coordinates of the align target (e.g. the site centre
            in frame ``align_target`` of a trajectory whose protein is
            whole there).
        trajectory (str): File name of the trajectory from which waters
            will be extracted.
        aligned_trajectory_filename (str): File name to which aligned
            trajectory will be saved.
        align_target_file_name (str): File name for saving the align
            target (usually pdb) if ``align_target`` is ``int``. If
            align target is ``None``, the align target will be read
            from this file instead!
        topology (str | None, optional): Topology file name. Defaults
            to ``None``.
        every (int, optional): Take every ``every`` snapshot instead of
            taking all the snapshots (every = 1) for alignment.
            Defaults to 1.
        align_mode (str, optional): Align algorithm to use. "mda" uses
            MDAnalysis while "probis" uses the probis algorithm.
            Defaults to "mda".
        align_target (int | None, optional): Align target. If ``None``
            the align target is read from the align_target_file_name.
            If a number is given uses the given snapshot of the
            trajectory as the align target. If -1 uses the last
            snapshot. Defaults to 0, the frame
            :py:meth:`get_center_of_selection` reads.
        align_selection (str, optional): Selection to align to. Defaults
            to "protein".
        probis_exec (str | None, optional): location of probis
            executable. Must be provided if ``align_mode`` is "probis".
            Defaults to None.
        dist (float, optional): Radius around
            ``center_for_water_selection`` to be used for extraction of
            water molecules. Defaults to 12.0.
        SOL (str | None, optional): Residue name for waters. If ``None`` it
            will be determined automatically. Defaults to None.
        OW (str | None, optional): Name of the oxygen atom. If ``None`` it
            will be determined automatically. Defaults to None.
        HW (str | None, optional): Name of the hydrogen atom. If ``None`` it
            will be determined automatically. Defaults to None.
        pbc (bool, optional): Undo periodic wrapping before aligning, see
            :py:meth:`align_trajectory`. Must be False for an already fitted
            trajectory. Defaults to True.
        pbc_center (str | None, optional): Selection around whose centre the
            waters are placed when ``pbc`` is True. Defaults to None, which
            uses ``align_selection``.

    Returns:
        tuple[np.ndarray, np.ndarray]:
            Returns coordinates of oxygen atoms and the combined
            coordinates of first and second hydrogen atoms, as returned by
            :py:meth:`extract_waters_from_trajectory`.

    Example::

        # Generate water coordinates for clustering analysis from unaligned trajectory
        # (the site centre comes from frame 0, the align target)
        site = get_selection_string_from_resnums([8,12,143,144])
        align_and_extract_waters(
            get_center_of_selection(
                site,
                trajectory="trajectory.xtc",
                topology="topology.tpr",
            ),
            trajectory = 'trajectory.xtc',
            aligned_trajectory_filename = 'aligned_trj.xtc',
            align_target_file_name = 'aligned.pdb',
            topology = 'topology.tpr',
            every = 1,
            align_mode = "mda",
            align_target= 0,
            align_selection = "protein",
            dist = 10.0,
            pbc_center = site,
        )
    """
    align_trajectory(
        trajectory=trajectory,
        output_trj_file=aligned_trajectory_filename,
        align_target_file_name=align_target_file_name,
        topology=topology,
        every=every,
        align_mode=align_mode,
        align_target=align_target,
        align_selection=align_selection,
        probis_exec=probis_exec,
        pbc=pbc,
        pbc_center=pbc_center,
    )
    return extract_waters_from_trajectory(
        center_for_water_selection,
        trajectory=aligned_trajectory_filename,
        dist=dist,
        topology=topology,
        SOL=SOL,
        OW=OW,
        HW=HW,
    )


def read_results_and_make_pdb(
    fname: str = "Clustering_results.dat",
    protein_file: str | None = "aligned.pdb",
    ligand_name: str | None = None,
    output_fname: str | None = None,
    mode: str = "SOL",
) -> None:
    """Read results from files and generate a pdb file.

    Args:
        fname (str, optional): File name with clustering results, as saved
            by ConservedWaterSearch. Defaults to "Clustering_results.dat".
        protein_file (str | None, optional): File name which contains the
            reference structure trajectory has been aligned to. If None no
            protein is saved. Defaults to "aligned.pdb".
        ligand_name (str | None, optional): Residue name for the ligand.
            Several space-separated residue names are accepted, e.g.
            ``"UBY ZN CA"``. Only protein atoms and these residues are
            kept, so ions and cofactors are dropped unless named here.
            If none is given, no ligand is extracted and
            visualised/saved in the pdb file. Defaults to None.
        output_fname (str | None, optional): Name of the output file
            (pdb prefered). Defaults to None.
        mode (str, optional): mode in which conserved waters will
            be saved. Options:

                - "SOL" - default mode. Saves water molecules as SOL so that
                  visualisation softwares can recognise them as waters. No
                  distinction is made between different types of conserved
                  waters.
                - "categorise" (or "cathegorise") - categorises the waters
                  according to hydrogen orienation into fully conserved (FCW),
                  half-coserved (HCW) and weakly conserved (WCW). This mode
                  makes visualisers not able to recognise the waters as
                  water/sol but usefull for interpreting results.

    Example::

        # Generate pdb results file
        read_results_and_make_pdb(
            fname = 'Results.dat',
            protein_file = 'aligned_protein.pdb',
            ligand_name = 'UBY',
            output_fname = 'results.pdb',
            mode = 'categorise',
        )
    """
    water_type, waterO, waterH1, waterH2 = read_results(fname)
    make_results_pdb_MDA(
        water_type=water_type,
        waterO=waterO,
        waterH1=waterH1,
        waterH2=waterH2,
        protein_file=protein_file,
        ligand_name=ligand_name,
        output_fname=output_fname,
        mode=mode,
    )


def is_pdb_file(filepath: str) -> bool:
    """Return True if `filepath` is probably a PDB.

    If it's binary (like XTC/DCD), this will return False safely.
    """
    ext = os.path.splitext(filepath)[1].lower()
    if ext in {".pdb", ".ent", ".pdb1", ".pdb2"}:
        return True

    # If extension isn't a known PDB, peek at first few lines:
    try:
        with open(filepath, encoding="utf-8") as f:
            for _ in range(10):
                line = next(f)
                if line.startswith(("ATOM  ", "HETATM", "HEADER", "TITLE")):
                    return True
    except (UnicodeDecodeError, OSError, StopIteration):
        # If it fails to decode (binary), or can't open, it's not a PDB.
        return False

    return False
