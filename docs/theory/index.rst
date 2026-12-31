Theory
======

The model has three ingredients, and it matters which is which:

.. list-table::
   :header-rows: 1
   :widths: 22 50 28

   * - Ingredient
     - What it supplies
     - Where it comes from
   * - :doc:`Wiring <connectome>`
     - Which cell contacts which, how strongly, with what sign, and on which arbor
     - The FlyWire connectome
   * - :doc:`Input tuning <equations>`
     - How the input cells respond to heading, movement and airflow
     - Published recordings
   * - :doc:`Dynamics <equations>`
     - How each cell turns its input into activity
     - A standard rate equation with :doc:`assumed settings <assumptions>`

Cells and what they do in the model
-----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 26 16 58

   * - Cells
     - Role
     - In the model
   * - EPG, PEN, PEG, Δ7
     - Input
     - The compass: a bump of activity at the fly's heading
   * - PFNd, PFNv
     - Input
     - Heading combined with the direction the fly is *moving*
   * - PFNa
     - Input
     - Heading combined with the direction *air comes from*
   * - PFNm, PFNp
     - Input
     - Heading only; any sensory input is not modelled
   * - hΔ
     - Simulated
     - Local cells with two arbors about half the fan-shaped body apart
   * - vΔ, FC, FS, FR
     - Simulated
     - Other local and output columnar cells
   * - PFL, PFR, PFG
     - Simulated
     - Output cells; some send no signal here (see :doc:`assumptions`)
   * - Tangential cells
     - Simulated
     - Span the fan-shaped body and supply most of its inhibition

In total |n_sim| cells are simulated and |n_in| are inputs.

.. toctree::
   :maxdepth: 2

   connectome
   equations
   assumptions
