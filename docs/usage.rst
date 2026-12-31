Install, run and rebuild
========================

Open the viewer
---------------

Open ``fsb3d/fsb_3d_gui.html`` in a browser, or run it in its own window:

.. code-block:: bash

   git clone https://github.com/JaleesaHoule/fsb-activity-3d.git
   cd fsb-activity-3d
   pip install -e ".[gui]"
   fsb3d

Run the simulation
------------------

The network is included, so this needs no FlyWire account:

.. code-block:: bash

   pip install -e ".[sim]"
   python pipeline/simulate.py --plot

To try your own stimuli, from the ``pipeline`` folder:

.. code-block:: python

   from simulate import Model, Stimulus

   model = Model()
   moving = Stimulus.from_world(heading=0, fly_dir=0, fly_speed=1, wind_to=180, wind_speed=0.5)
   rates, inputs = model.steady([moving, Stimulus(heading=0)])   # with, and standing still

   hdc = model.type == "hDeltaC"
   print(rates[hdc].mean(axis=0))
   print(model.flow(rates[:, 0], inputs[:, 0]).query("post == 'hDeltaC'").nlargest(5, "flow"))

Change the model
----------------

Settings are in ``Params``, and preferred directions in ``PREFERRED``, at the top of
``pipeline/simulate.py``. After changing them, rebuild the results and the viewer:

.. code-block:: bash

   python pipeline/simulate.py --plot
   python pipeline/embed_model.py
   python pipeline/build.py

Numbers in the theory pages update from the data files. The discussion on
:doc:`simulation` does not, so check it by hand.

Rebuild from FlyWire
--------------------

Steps marked with a key need a FlyWire token in ``~/flywire.secret``.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Script
     - What it does
   * - ``pull_model_edges.py`` 🔑
     - Neurons, transmitter signs and synapse counts
   * - ``compute_phases.py``
     - Compass position of each cell
   * - ``pull_hdelta_synapses.py`` 🔑
     - Positions of synapses on hΔ cells
   * - ``split_hdelta_arbors.py``
     - The two arbors of each hΔ cell
   * - ``simulate.py``
     - The model and its experiments
   * - ``embed_model.py``, then ``build.py``
     - The viewer page

Run the tests
-------------

.. code-block:: bash

   pip install -e ".[test]"
   pytest
