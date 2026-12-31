Simulation
==========

``pipeline/simulate.py`` asks how hΔB, hΔC and hΔJ activity, and the signal
carried by their connections, change with airflow and self-motion. It is
separate from the viewer.

.. image:: ../media/simulation.png
   :alt: Mean activity of three cell types and signal flow of seven connections
         against direction, for airflow, self-motion and both.

How it works
------------

PFN activity is prescribed: a compass bump, scaled by movement (PFNd, PFNv) or
airflow (PFNa). Everything downstream uses FlyWire synapse counts. Each hΔ cell
has two arbors about half the fan-shaped body apart, and inputs are kept
separate by arbor. The wiring never changes; what changes is the signal each
connection carries, its synapse count times the activity of the sending cell.

What it shows
-------------

* **Self-motion.** The change in the hΔB bump points in the direction of travel,
  with a mean error of 16°. Shuffling which PFN connects where raises that to
  65–109° (chance is 90°).
* **The raw hΔB bump is a poor compass for travel**, with a mean error of 53°.
  PFNs are assumed to stay half-active at rest, and that leaves an uneven
  resting bump which adds to the movement signal.
* **Airflow** barely reaches hΔB. It mainly affects hΔC, and hΔJ weakly. PFNa
  contacts the arbor opposite the output, so the output bump shifts roughly
  toward where the air is going, not where it comes from.
* **Wind and self-motion mostly add.** In hΔJ the largest departure from simple
  addition is about a quarter of the airflow effect.

What to be careful about
------------------------

* PFN tuning comes from published recordings, not from the wiring.
* How the two arbors combine is unknown. The 16° result holds when the axon
  arbor has a weight of 0.4 or more and gain is low or moderate. It fails when
  the dendrite dominates or activity saturates. ``data/sim_summary.json`` has
  the full sweep.
* Only 69 hΔ cells are simulated. Tangential inhibition is one shared pool, and
  most input to hΔC and hΔJ comes from cells that are not in the model.
* The compass zero is arbitrary. Its direction assumes that each left/right PFN
  pair shifts the bump the same way as its tuning.
