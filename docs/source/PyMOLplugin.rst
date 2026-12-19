PyMOL plugin
============

.. _ConservedWaterSearch examples: https://conservedwatersearch.readthedocs.io/en/latest/examples.html
.. _ConservedWaterSearch documentation: https://conservedwatersearch.readthedocs.io/en/latest/conservedwaters.html

This plugin provides tools for identification, classification and
analysis of conserved water molecules and their networks from
molecular dynamics simulation trajectories. For its installation see
:ref:`installation:PyMOL plugin installation`.

.. figure:: figs/PyMOLpluginWindow.png
   :alt: The plugin window

   The plugin window with **From files** input and the
   **Conserved Water Search** tab.

The plugin is opened from PyMOL's Plugin menu with
**Water Network Analysis Plugin**. If a package it needs is missing or
too old, a message lists the problem first, with the command that
installs the packages into the Python environment PyMOL runs in:
conda, mamba or micromamba in a conda environment, pip (or uv)
otherwise. **Install Dependencies** runs that command and
**Copy command** copies it for a terminal; PyMOL has to be restarted
afterwards. In a pixi environment the message only shows the
``pixi add`` command to run in the pixi project. While a package is
missing the plugin window does not open. If only a version is older
than required, **Continue anyway** opens it.

Work through the window from the top: choose the input under
**System input**, choose the waters under **Water selection**, then
run a calculation from the **Conserved Water Search** or
**Water Density Map** tab. With **PyMOL selection** or **From files**
input the window has two columns, the input settings on the left and
the tabs on the right. With **From CWS input data file** it has one
column without **Water selection**, and with **Restart clustering**
only **System input** and the **Restart** button are shown.

Hover over a field or its label for a short explanation.
**Instructions for use** opens this page.
**Bibliography** shows the paper to cite, with a link to its DOI and
its BibTeX, which **Copy BibTeX to clipboard** copies.

Decimal fields take a dot as the decimal point; a typed comma is
taken as one. Files the plugin writes are named in fields with a
**Browse** button. A name without a folder is written to PyMOL's
current directory, which PyMOL's ``cd`` command changes; hover over
the row to see the full path.

System input
------------

Input trajectories **MUST** be aligned and centered before analysis.
The plugin will not perform any alignment or centering. If the system
is centered on the protein, it usually works well. However, in
instances where the area of interest is close to the edge of the
simulation box, the system should be centered on the position of the
center of mass of the area of interest.

Choose the type of input in the drop-down list at the top of
**System input**. The rows below it change with the choice:

.. tabs::

  .. tab:: **PyMOL selection**

    Use a trajectory loaded in PyMOL as an object with one state per
    snapshot.

    **PyMOL selection which contains the whole system**: choose the
    PyMOL object or named selection that holds the whole system,
    waters included, in all its states. The list shows the objects
    and selections present when it is opened. The selection is
    exported to a PDB file and the waters are extracted from it with
    MDAnalysis.

  .. tab:: **From files**

    Read the trajectory from files. This is the default input.

    **Trajectory file** and **Topology file**: type the file names or
    use **Browse**. For the list of supported file types check the
    MDAnalysis documentation `here
    <https://docs.mdanalysis.org/stable/documentation_pages/coordinates/init.html#supported-coordinate-formats>`_.
    File formats that can contain both trajectory and topology data,
    such as PDB, should only be provided in **Trajectory file**; leave
    **Topology file** empty.

    **Every Nth frame**: use every Nth snapshot of the trajectory, for
    example every 5th with 5. The default, 1, uses all snapshots.

  .. tab:: **From CWS input data file**

    Cluster waters saved before with **Export CWS input data** (see
    `Water selection`_) or prepared in another way. The
    **Water Density Map** tab cannot be used with this input.

    **CWS input data file**: each row is one water in one snapshot:
    the x, y and z coordinates of its oxygen, followed by the x, y and
    z components of its two oxygen-hydrogen vectors. A file with the
    oxygen coordinates only (3 numbers per row) can be clustered with
    **onlyO** only. For more information see
    `ConservedWaterSearch examples`_.

    **Number of snapshots**: type the number of snapshots the file was
    made from.

  .. tab:: **Restart clustering**

    Continue a clustering run that did not finish, from
    **Partial results file** and **Clustering restart data file**,
    with the **Restart** button. See
    `Restarting an interrupted run`_.

**Number of snapshots** is the number of trajectory snapshots the
waters come from. It must match the data: the clustering settings are
derived from it, and a wrong number gives wrong results. With
**PyMOL selection** and **From files** input leave **Automatic**
ticked, and the plugin counts the snapshots: the states of the PyMOL
object, or the snapshots read with **Every Nth frame**. A clustering
run from these two inputs needs at least 10 snapshots.

**Test Input** (with **PyMOL selection** and **From files** input)
reads the input and checks it. It warns if there are fewer than 20 or
more than 500 snapshots; between 20 and 500 are recommended, and with
more the clustering can take days or weeks. It also warns if the RMSD
of the protein atoms between the first and the last snapshot, without
fitting, is above 10 Å, as the trajectory is then probably not
aligned and centered. Otherwise it reports that the input seems to be
OK.

Water selection
---------------

This section provides guidance on selecting water molecules for
analysis. Proper water selection ensures that the analysis focuses on
relevant waters in your structure. Users should take great care when
choosing the waters of interest. Making an appropriate choice is
crucial, as selecting a large number of water molecules can
significantly slow down the analysis process. Typically, the most
relevant water molecules are those situated near the binding site,
proteins, or other surfaces. While you can analyze bulk waters, they
tend to diffuse freely. If results are produced from these waters,
especially those classified as WCW type, exercise caution when
interpreting the data.

The waters are selected in each snapshot by the position of their
oxygen. **Center of water selection** sets how:

.. tabs::

  .. tab:: **Geometric mean of selection**

    Waters within **Water selection radius** of the geometric mean of
    the atoms in **Selection string**, computed in each snapshot.

  .. tab:: **Any atom in selection**

    Waters within **Water selection radius** of any atom in
    **Selection string**. The density map does not support this
    option: it warns and uses the geometric mean of the selection.

**Selection string**: the atoms, residues or ligand around which
waters are selected, for example ``resname UBX`` or
``resname VAL and resid 50``. This selection is handled by MDAnalysis,
whose selection language is similar in most instances but not
identical to PyMOL's. For more information see `MDAnalysis
<https://docs.mdanalysis.org/stable/documentation_pages/selections.html#simple-selections>`_.

**Solvent residue name**, **Water\'s oxygen atom name** and
**Water\'s hydrogen atom name**: with **automatic selection** ticked,
as by default, waters are found by common water residue names and
their atoms by element. Untick it to give the name used in your
files, for example ``WAT`` or ``HOH`` for the residue. The hydrogen
name is also tried with 1 and 2 appended. Unless **onlyO** is ticked,
every water selected must have exactly two hydrogens.

**Water selection radius**: in Å, 12 by default.

**Test Selection** first makes the checks of **Test Input**. It then
checks **Selection string** and selects the waters in the last
snapshot. If no waters are found, or a water does not have two
hydrogens, it says so. Otherwise it shows the last snapshot as a
cartoon (object ``test_snapshot01``) and the waters found
(``test_selection01``) in the PyMOL viewer. Both objects are deleted
when the message is closed.

**Export CWS input data** asks for a file name and writes the selected
waters of every snapshot used to that file, in the format described
for **From CWS input data file**. If **onlyO** is ticked in the
**Conserved Water Search** tab, only the oxygen coordinates are
written. It needs at least 10 snapshots. The file can later be
clustered with **From CWS input data file** input and the same
**Number of snapshots**.

Conserved Water Search
----------------------

Compute conserved waters and classify them into Fully, Half or Weakly
Conserved water molecules. More information can be found in the
`ConservedWaterSearch documentation`_.

**Clustering method**. Choose the clustering method. Options include:

.. tabs::

  .. tab:: **Quick Multi Stage ReClustering**

    QMSRC, the default. The best ratio of quality and speed.

  .. tab:: **Multi Stage ReClustering**

    MSRC. Very slow, but very accurate.

  .. tab:: **Single Clustering**

    SC. Very fast, but not very accurate. Might work well for buried
    binding sites.

With either multi stage method the box
**Multi Stage ReClustering Options** is shown.
**Lower MinSamp Percentage** (0.25 by default) sets the range of the
minimum samples value MinSamp: from the number of snapshots down to
this fraction of it. **Every MinSamp** (1 by default) is the step
within that range. **xi values for clustering** is the list of xi
values for OPTICS. With **Single Clustering** the box
**Single Clustering Options** is shown instead, with
**Minimum Samples** (0.8 by default), a fraction of the number of
snapshots, and **Xi** (0.05 by default) for OPTICS. The xi fields are
hidden with HDBSCAN.

These options are best left as they are. For a large number of
snapshots (>1000) it is recommended to increase the value of
**Every MinSamp** to not more than 10% of the number of snapshots (if
using QMSRC or MSRC).

**Clustering algorithm**. Choose the clustering algorithm. Options
include:

.. tabs::

  .. tab:: **HDBSCAN**

    The default. Faster, but produces slightly worse clusters.

  .. tab:: **OPTICS**

    Slightly slower, but produces slightly better clusters.

**Select Water Types**: select the types of water molecules for
clustering. In principle users should choose **FCW**, **HCW** and
**WCW**, as by default. In some cases it might make sense to leave
**WCW** out. This will also reduce the time for the analysis by about
a third. For more information see
`ConservedWaterSearch documentation`_. The **onlyO** option clusters
only oxygen atoms without considering hydrogen orientation data;
ticking it unticks the other three.

**Advanced Settings** opens a dialog with the further settings of the
clustering, each explained when hovered over. While it is open,
the plugin window cannot be used. **OK** checks the values and keeps
them, **Cancel** returns to the values the dialog had when it was
opened, and **Restore Defaults** fills in the default values. Users
are discouraged to change the default values for the advanced
settings, except for the number of threads under **njobs**.

.. note:: Number of threads: using more than 1 thread will often
   decrease the performance of the clustering procedure. Only use more
   than 1 thread if you have a very large system (thousands of frames)
   or a large selection of water molecules per frame.

**Output files**: **Clustering results filename** (by default
``Clustering_results.dat``) receives the run's settings and the waters
found, written while the run goes on.
**Clustering restart data filename** (by default
``restart_data.dat``) receives the data still to be clustered; it is
only needed for restarting. Both names are required. If a file
exists, the plugin asks before overwriting it.

**Compute Conserved Waters** starts the run.

Running a clustering
--------------------

A progress window shows the reading of the input and then how many
waters have been clustered. With **PyMOL selection** or
**From files** input the last snapshot of the system is loaded into
PyMOL when the clustering starts. Every second, the waters found so
far are drawn in the PyMOL viewer, so the results appear while the run
goes on (see `Results in PyMOL`_).

While a run goes on, the fields and buttons of the plugin window are
locked, except **Instructions for use** and **Bibliography**. When the
run has finished, a message says so and the view is centered on the
waters found.

To stop a run, click **Cancel** in the progress window and confirm.
Once the clustering has started, the plugin asks whether to delete
what the run has drawn in PyMOL; **No** keeps it. The results files
are kept either way and can be used to continue the run (see
`Restarting an interrupted run`_). A clustering step in progress
finishes in the background; a new run can be started once it has
stopped.

Closing the plugin window during a run asks whether to stop the run.
**Yes** stops it, deletes what it has drawn and closes the window. If
a run ends with an error, the error is shown and what the run has
drawn is deleted.

Results in PyMOL
----------------

Each water found is a separate object, named after its type with a
number: ``FCW1``, ``FCW2``, ..., ``HCW1``, ..., ``WCW1``, ..., and
``O_clust1``, ... for **onlyO** runs. Names already in use in PyMOL
are skipped, so the waters of an earlier run stay. FCW are drawn as
firebrick, HCW as sky blue and WCW as lime green sticks. An HCW or WCW
site found with several orientations is one object with all its
hydrogens; in such an HCW the conserved hydrogen, ``H1``, is red.
**onlyO** results are small oxygen spheres.

With **PyMOL selection** or **From files** input the last snapshot is
loaded as ``aligned_01``, with only its organic molecules (ligands)
shown, as licorice with magenta carbons. Its polymer (the protein) is
shown as a gray, half transparent surface in ``protein_surface_01``.
With **From CWS input data file** input and on a restart no snapshot
is loaded. Here and elsewhere on this page, if a numbered object name
is already taken in PyMOL, the next free number is used.

Restarting an interrupted run
-----------------------------

A clustering run that was canceled or ended prematurely can be
continued from its output files:

1. Choose **Restart clustering** under **System input**.
2. **Partial results file**: the file the run wrote as
   **Clustering results filename**.
3. **Clustering restart data file**: the file the run wrote as
   **Clustering restart data filename**. It has the same format as a
   CWS input data file.
4. Click **Restart**.

The run continues with the settings stored in the partial results
file; the tabs are hidden and their settings are not used. It writes
to the same two files. The waters of the partial results are drawn
together with the new ones. Progress, canceling and closing work as
for a new run.

Water Density Map
-----------------

Computes oxygen density maps by binning the location of oxygen atoms
to a 3D grid. After the histogram has been computed, results are
convolved with a gaussian whose width is defined by the oxygen van der
Waals radius, and scaled so that the highest value is 1. The tab can
be used with **PyMOL selection** and **From files** input. It takes
the oxygens within **Water selection radius** of the geometric mean of
**Selection string**, with the other settings of **System input** and
**Water selection**.

**Density grid bin size**: in Å, 0.4 by default.

**Water density output file name**: the DX file the map is written
to, ``water.dx`` by default. If it exists, the plugin asks before
overwriting it.

**Adjust the isomesh value (0-1)**: the contour level of the map, as a
fraction of its highest value, 0.55 by default. Use the slider or type
the value in the field next to it. It can also be used after the map
has been computed, and it will update the last computed map.

**Calculate Oxygen Density Map** computes the map. PyMOL does not
respond until it is done; a message then says so. The map is loaded as
``Oxygen_density01`` and drawn as the isomesh ``water_map01``, and the
view is centered on the selection. With **From files** input the last
snapshot is loaded as ``system01`` with its solvent hidden; with
**PyMOL selection** input PyMOL goes to the last state.
