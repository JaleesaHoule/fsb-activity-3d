What comes from the connectome
==============================

All wiring is from FlyWire [Dorkenwald2024]_, public version |version|, which is
built on an electron microscopy volume of one adult female fly brain [Zheng2018]_.

Pulled directly
---------------

**Neurons.** |n_net| cells: every neuron annotated as part of the central complex,
with its cell type and hemisphere [Schlegel2024]_.

**Connections.** The number of synapses from each neuron to each other neuron:
|n_edges| connections and |n_syn| synapses, detected automatically
[Buhmann2021]_. Each neuron's total input from the *whole* brain is also kept, so
that input from outside the model is accounted for when weights are scaled.

**Synapse positions.** The 3D position of every synapse on the 189 hΔ cells.
These show which of a cell's two arbors a synapse is on, and where other cells
sit in the fan-shaped body.

**Transmitters.** FlyWire's annotations give a transmitter for each cell. The
model uses, in order of preference:

1. the curated label for that neuron, or for its cell type (|n_curated| cells);
2. the transmitter predicted from images [Eckstein2024]_, taking the most common
   prediction within the type (|n_predicted| cells);
3. nothing, if neither gives a fast transmitter (|n_unsigned| cells).

Acetylcholine is excitatory; GABA and glutamate are inhibitory. This gives
|syn_exc| excitatory and |syn_inh| inhibitory synapses, and |syn_none| from cells
whose sign is unknown.

Worked out from the wiring
--------------------------

These are results of analysis, not values stored in FlyWire. The methods are in
:doc:`equations`.

* **Compass position** of each EPG, Δ7, PFN and PFL cell, from who it connects to.
* **The two arbors** of each hΔ cell, typically |sep| µm apart.
* **The compass map** across the fan-shaped body, from the PFN contacts on hΔB, hΔC
  and hΔJ cells.

Two checks support them. Left and right PFN cells of the same compass
position contact columns 66–86° apart, or 33–43° each side, close to the 31–45° reported for
these cells [Lu2022]_ [Lyu2022]_. And 99% of a sample of 3,000 hΔ synapses fall
inside the fan-shaped body mesh used in the diagram on the :doc:`front page </index>`.

What a connectome cannot say
----------------------------

Synapse counts are not synaptic strengths. The connectome also does not record how
excitable a cell is, how fast it responds, gap junctions, or the effects of
neuromodulators such as dopamine and serotonin. It is also one brain, from one fly.
The model fills these gaps with :doc:`assumptions`.
