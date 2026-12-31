Results
=======

``pipeline/simulate.py`` asks how activity in the fan-shaped body, and the
signal carried by its connections, change with airflow and self-motion. The
viewer runs the same model live.

.. image:: ../media/simulation.png
   :alt: Mean activity of three cell types and signal flow of eight connections
         against direction, for airflow, self-motion and both.

The equations and assumptions behind this are in :doc:`theory/index`.

What it shows
-------------

Percentages are changes in mean activity from standing still in still air.

* **hΔB follows travel direction.** The change in its bump points in the
  direction of travel with a mean error of |err|\ °. Shuffling which PFN connects
  where raises that to |shuf_lo|–|shuf_hi|\ ° (chance is 90°). Silencing PFNd or PFNv about
  doubles it. This is the computation described in
  [Lu2022]_ and [Lyu2022]_.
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

* **The hΔB readout is uneven.** At some headings it is off by up to |err_worst|\ °. The bump
  itself, rather than its change from rest, is off by |err_bump|\ ° on average.
* **How the two arbors combine is unknown.** The hΔB result holds when axon and
  dendrite inputs count equally, or the axon counts three times as much (error
  21–31° across all gains and baselines tested). It fails when the dendrite
  dominates, and weakens when only the axon counts. [Lu2022]_ also found equal
  weighting best.
* **The hΔC and hΔJ results are predictions**, not checked against recordings.
  They were found at the default settings and depend on glutamate being
  inhibitory.
* |in_b|\ % of the input to hΔB, |in_c|\ % to hΔC and |in_j|\ % to hΔJ is inside the model. About a
  third of tangential cells' input comes from outside the model and is
  represented by one constant. PFNm and PFNp, which may also respond to airflow,
  only follow the compass here.
* hΔF and hΔM are silent when the fly is still.
* The compass zero is arbitrary. Its direction assumes that each left/right PFN
  pair shifts the bump the same way as its tuning.

``data/sim_summary.json`` has every number, including the parameter sweep.
