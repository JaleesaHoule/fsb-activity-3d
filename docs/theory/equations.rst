Equations
=========

These are the equations as implemented in ``pipeline/simulate.py`` and in the
viewer. Angles are in degrees. *Compass* angles are relative to the world;
*egocentric* angles are relative to the fly, with 0° ahead and positive to its
right.

1. What the fly senses
----------------------

Let :math:`\vec m` be the fly's velocity over the ground and :math:`\vec w` the wind
velocity. Air is felt as coming from

.. math:: \vec a = \vec m - \vec w

so a fly moving through still air feels a headwind, and a fly drifting with the wind
feels nothing. Each vector is turned into the fly's own frame using its heading
:math:`H`. This gives an egocentric direction and a speed from 0 to 1:
:math:`(\theta_m, s_m)` for movement and :math:`(\theta_a, s_a)` for airflow.

2. Input cells
--------------

Input cell :math:`k` has compass position :math:`\phi_k`. Its rate is a heading bump
times a gain:

.. math:: u_k = \underbrace{\tfrac12\left[1 + \cos(\phi_k - H)\right]}_{\text{heading bump}} \; g_k

The bump is the form used by [Lu2022]_. If :math:`\phi_k` could not be recovered,
the bump is replaced by its average, ½.

**Movement (PFNd, PFNv).** With preferred direction :math:`\psi_k`,

.. math:: g_k = \rho + (1 - \rho)\,\max\!\big(0,\; s_m \cos(\theta_m - \psi_k)\big), \qquad \rho = \tfrac16

This is the function of [Lu2022]_, :math:`1 + 5\max(0, \vec v \cdot \vec v_p)`,
divided by 6 so that the peak is 1.

**Airflow (PFNa).**

.. math:: g_k = \tfrac12\left[1 + s_a \cos(\theta_a - \psi_k)\right]

This form is ours. It follows [Currier2020]_ in having one preferred direction per
side, and in being inhibited by air from the opposite direction.

**Other inputs.** :math:`g_k = \rho` for PFNm and PFNp, and :math:`g_k = 1` for
compass cells.

.. list-table:: Preferred directions, :math:`\psi_k`
   :header-rows: 1
   :widths: 16 22 22 40

   * - Cells
     - Right side
     - Left side
     - Source
   * - PFNd
     - +31° (front right)
     - −31° (front left)
     - [Lu2022]_
   * - PFNv
     - −137° (back left)
     - +137° (back right)
     - [Lu2022]_
   * - PFNa
     - +45° (front right)
     - −45° (front left)
     - [Currier2020]_, "approximately 45°"

3. From synapse counts to weights
---------------------------------

Let :math:`n_{ij}` be the synapse count from cell :math:`j` to cell :math:`i`,
:math:`\sigma_j` the sign of cell :math:`j` (+1, −1 or 0), and :math:`N_i` the total
number of synapses cell :math:`i` receives from the whole brain. For most cells

.. math:: W_{ij} = \frac{\sigma_j \, n_{ij}}{N_i}

For hΔ cells, synapses on the dendrite and axon arbors are weighted separately:

.. math:: W_{ij} = \frac{\sigma_j}{N_i}\left[\,2(1-\lambda)\, n^{\text{dend}}_{ij} + 2\lambda\, n^{\text{axon}}_{ij}\right]

With :math:`\lambda = ½` every synapse counts the same. [Lu2022]_ found that equal
weighting gave the best encoding of travel direction in their model.

4. Activity over time
---------------------

Each simulated cell has a rate :math:`r_i` between 0 and 1:

.. math::

   x_i = \sum_{j \in \text{simulated}} W_{ij}\, r_j + \sum_{k \in \text{input}} W_{ik}\, u_k + b

   \tau \frac{dr_i}{dt} = -r_i + \tanh\!\big(G \max(0, x_i)\big)

This is a standard firing-rate model in the tradition of [WilsonCowan1972]_. It is
solved by forward Euler steps, of |dt| ms in Python and 20 ms in the viewer.

.. list-table:: Settings
   :header-rows: 1
   :widths: 14 46 40

   * - Symbol
     - Meaning
     - Value
   * - :math:`G`
     - Gain
     - |gain|
   * - :math:`b`
     - Baseline drive, standing for input from outside the model
     - |bias|
   * - :math:`\lambda`
     - Share of weight given to the axon arbor
     - |lam|
   * - :math:`\tau`
     - Time constant
     - |tau| ms (does not affect steady-state results)

**How this differs from Lu et al.** Their model has PFNd, PFNv and hΔB cells from a
different connectome (the hemibrain), and hΔB simply adds its PFN inputs. Ours adds
airflow, the other columnar cells, tangential inhibition, feedback between all of
them, and saturation.

5. Reading out a direction
--------------------------

An hΔ cell's output sits at position :math:`p_i` across the fan-shaped body, which
corresponds to the compass direction

.. math:: \vartheta_i = c - 360^\circ \, \frac{p_i}{L}

:math:`L` (|width| µm) and :math:`c` are fitted to the PFN contacts on hΔB, hΔC and
hΔJ cells (fit quality |fit|, where 1 is perfect). For a cell type with :math:`n`
cells, the bump and its change from standing still in still air at the same heading
are

.. math:: z = \frac1n \sum_i r_i\, e^{\mathrm{i}\vartheta_i}, \qquad \Delta z = z - z_{\text{still}}

The angle of :math:`\Delta z` is the direction the cells report ("hΔB says" in the
viewer). Reading direction from a sum of vectors follows [Lyu2022]_ and [Lu2022]_.
The error is the mean absolute angle between it and the true direction, over 24
directions and 8 headings; 90° is chance.

6. Signal carried by a connection
---------------------------------

The wiring never changes. What changes is how much signal it carries. From cell
type :math:`A` to cell type :math:`B`,

.. math:: F_{A \to B} = \sum_{i \in B} \sum_{j \in A} \sigma_j\, n_{ij}\, r_j

with :math:`u_j` in place of :math:`r_j` for input cells. The arrows in the viewer
show :math:`F`, or its change from standing still.

7. Compass positions from wiring
--------------------------------

EPG cells form a ring, but FlyWire does not say where each one sits on it. Cells
that are neighbours on the ring have similar partners, so the order can be recovered
with a Laplacian eigenmap [BelkinNiyogi2003]_. Take the square root of each EPG
cell's synapse counts with PEN, PEG and Δ7 cells, scale each cell's list to length 1,
and let :math:`S` be the matrix of similarities (dot products). With
:math:`D_{ii} = \sum_j S_{ij}`, compute the eigenvectors of

.. math:: D^{-1/2}\, S\, D^{-1/2}

The second and third, divided by :math:`\sqrt{D_{ii}}`, are the coordinates of a ring,
and each cell's angle on it is its position :math:`\phi`. Every other compass-aligned
cell takes the average position of its inputs, weighted by synapses:

.. math:: \phi_i = \arg \sum_j n_{ij}\, e^{\mathrm{i}\phi_j}

Δ7 cells turn out to contact PFN and PFL cells |epg_d7|\ ° away from where EPG cells do,
as expected for an inhibitory copy of the compass. That offset is removed before the
two are combined. Cells with fewer than 5 EPG and Δ7 synapses get no position.

8. Splitting hΔ cells into two arbors
-------------------------------------

Each cell's synapses are cut in two along the left–right axis, at the point that
maximises the variance between the two groups [Otsu1979]_:

.. math:: \sigma_B^2 = f_1 f_2\, (\mu_1 - \mu_2)^2

where :math:`f` and :math:`\mu` are each group's share of the synapses and mean
position. The arbor with the larger share of inputs is called the dendrite and the
other the axon. Axon arbors still receive substantial input.
