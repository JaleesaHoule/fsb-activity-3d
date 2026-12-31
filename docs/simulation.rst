Simulation
==========

``pipeline/simulate.py`` asks how activity in the fan-shaped body, and the
signal carried by its connections, change with airflow and self-motion. The
viewer runs the same model live.

.. image:: ../media/simulation.png
   :alt: Mean activity of three cell types and signal flow of eight connections
         against direction, for airflow, self-motion and both.

How it works
------------

1,867 cells are simulated: hΔ, vΔ, FC, FS, FR, PFL, PFR, PFG and the
fan-shaped body tangential cells. Another 598 PFN and compass cells are inputs
with prescribed activity. All connections use FlyWire synapse counts. Each hΔ
cell has two arbors about half the fan-shaped body apart, and inputs are kept
separate by arbor. The wiring never changes; what changes is the signal each
connection carries, its synapse count times the activity of the sending cell.

PFN tuning comes from recordings:

* **PFNd and PFNv** (movement) prefer 31° to their own side in front and 137° to
  the opposite side behind. Their gain is ``1 + 5 × max(0, velocity along the
  preferred direction)`` (`Lu et al. 2022
  <https://pubmed.ncbi.nlm.nih.gov/34912123/>`_).
* **PFNa** (airflow) prefers air from about 45° to its own side, and is inhibited
  by air from the other side (`Currier et al. 2020
  <https://elifesciences.org/articles/61510>`_).

What it shows
-------------

Percentages are changes in mean activity from standing still in still air.

* **hΔB follows travel direction.** The change in its bump points in the
  direction of travel with a mean error of 24°. Shuffling which PFN connects
  where raises that to 73–107° (chance is 90°). Silencing PFNd or PFNv about
  doubles it. This is the computation described by Lu et al. and by `Lyu et al.
  2022 <https://www.nature.com/articles/s41586-021-04067-0>`_.
* **hΔC is where wind and self-motion interact.** Air from ahead raises its
  activity by 57%. Moving forward lowers it by 47%, and the two together nearly
  cancel (+2%). The suppression comes through tangential cells: without them,
  moving forward raises hΔC by 8% instead.
* **hΔJ responds to both, and they add.** Its response to motion is about four
  times its response to airflow, with almost no interaction.
* **Airflow bumps point downwind.** PFNa contacts the arbor opposite the output,
  so the hΔC and hΔJ bumps shift roughly toward where the air is going.

What to be careful about
------------------------

* **The hΔB readout is uneven.** At some headings it is off by up to 87°. The bump
  itself, rather than its change from rest, is off by 49° on average.
* **How the two arbors combine is unknown.** The hΔB result holds when axon and
  dendrite inputs count equally, or the axon counts three times as much (error
  21–31° across all gains and baselines tested). It fails when the dendrite
  dominates, and weakens when only the axon counts. Lu et al. also found equal
  weighting best.
* **The hΔC and hΔJ results are predictions**, not checked against recordings.
  They were found at the default settings and depend on glutamate being
  inhibitory.
* About a third of tangential cells' input comes from outside the model and is
  represented by one constant. PFNm and PFNp, which may also respond to airflow,
  only follow the compass here.
* hΔF and hΔM are silent when the fly is still.
* The compass zero is arbitrary. Its direction assumes that each left/right PFN
  pair shifts the bump the same way as its tuning.

``data/sim_summary.json`` has every number, including the parameter sweep.
