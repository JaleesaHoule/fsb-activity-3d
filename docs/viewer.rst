:hide-toc:

Viewer
======

Click inside the viewer first so it receives the arrow keys. Turn with ← and →,
move with ↑, and drag the 3D panel to orbit.

.. raw:: html

   <iframe class="viewer-frame" src="fsb_3d_gui.html" title="Fan-shaped body 3D activity viewer"></iframe>
   <p><a href="fsb_3d_gui.html" target="_blank">Open the viewer full screen</a></p>

.. only:: not html

   The interactive viewer is only available in the HTML documentation.

* **Δ vs still** shows how activity and connections *change* from standing still
  in still air at the same heading. Orange is more, blue is less.
* **Flying** lets the wind carry the fly. Otherwise it stands its ground and
  feels the full wind.
* **hΔB says** is the travel direction read from the simulated hΔB cells. Compare
  it with **Travel**, the true direction.
* **Brightness** is relative to each cell type's own peak, so it cannot be
  compared between types.

The page solves the same equations as the Python model (:doc:`theory/equations`),
and a test checks that the two agree cell by cell. |n_placed| of the 1,360 cells
shown are at measured positions; the rest, mostly PFNp, are placed schematically,
as is the shape of the slab.
