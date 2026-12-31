Assumptions
===========

Everything here is a choice that the connectome does not settle. The last column says
what is known about how much it matters.

About the inputs
----------------

.. list-table::
   :header-rows: 1
   :widths: 34 33 33

   * - Assumption
     - Why
     - How much it matters
   * - PFN and compass activity is prescribed, not simulated
     - It has been recorded directly, and lets the rest of the circuit be tested on known inputs
     - Movement and airflow tuning are inputs, so they are not findings of this model
   * - The heading bump and tuning curves are cosines
     - Recorded PFN activity across the bridge is close to sinusoidal [Lyu2022]_
     - Not tested
   * - PFNm and PFNp only follow heading
     - Their sensory tuning is less clear. [Currier2020]_ recorded from a group of cells that may include them
     - Not tested; could understate airflow effects
   * - All cells of a type and side share one preferred direction
     - Reported for PFNa-like cells by [Currier2020]_ and inferred for PFNd by [Lu2022]_
     - Not tested

About the cells and synapses
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 34 33 33

   * - Assumption
     - Why
     - How much it matters
   * - Weight is proportional to synapse count
     - The usual assumption for connectome models; also made by [Lu2022]_
     - Not tested
   * - Glutamate is inhibitory
     - Shown in the fly olfactory system [LiuWilson2013]_ and widely assumed elsewhere
     - Large: most tangential cells are glutamatergic, so most inhibition rests on it
   * - Cells with no known fast transmitter send no signal
     - Curated labels rule out fast transmitters for PFL2, PFR and PFG, and list tyramine instead
     - Not tested; their real effects are missing
   * - Axon and dendrite inputs to hΔ cells count equally (:math:`\lambda = ½`)
     - Gave the best direction encoding in [Lu2022]_
     - Large: hΔB tracks travel direction at λ of 0.5 and 0.75, weakens at 1, and fails at 0.25 and below
   * - Every cell has the same gain, baseline and time constant
     - The connectome does not give them, and one value each avoids overfitting
     - The hΔB result holds for gains of 1–4 and baselines of 0–0.15. hΔC and hΔJ have only been run at the defaults
   * - Input from outside the model is one constant
     - Its real activity is unknown
     - About a third of tangential cells' input is replaced by this constant

About the geometry
------------------

* The compass zero is arbitrary: it is the position of one EPG cell.
* Which way around the compass runs is set by assuming that each left/right PFN pair
  shifts the bump the same way as its preferred direction. The anatomy and recordings
  of [Lu2022]_ support this for PFNd and PFNv. For PFNa it is an assumption.
* An hΔ cell's output is taken to be at its axon arbor.

What is left out
----------------

Spikes, synaptic delays, short- and long-term plasticity, gap junctions,
neuromodulation, and any effect of the fan-shaped body on the fly's behaviour. In the
viewer, *you* steer: the simulated activity does not feed back to the fly.
