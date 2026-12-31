# Fan-shaped body · 3D activity

[![Tests](https://github.com/JaleesaHoule/fsb-activity-3d/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/JaleesaHoule/fsb-activity-3d/actions/workflows/tests.yml)
[![Docs](https://github.com/JaleesaHoule/fsb-activity-3d/actions/workflows/docs.yml/badge.svg?branch=main)](https://jaleesahoule.github.io/fsb-activity-3d/)

**[Documentation](https://jaleesahoule.github.io/fsb-activity-3d/)** · [Live viewer](https://jaleesahoule.github.io/fsb-activity-3d/viewer.html) · [Theory: equations, assumptions and data](https://jaleesahoule.github.io/fsb-activity-3d/theory/index.html)

An interactive 3D view of the *Drosophila* fan-shaped body (FB). Steer a fly through wind and watch simulated activity move across 1,360 columnar neurons, driven by their real wiring in the FlyWire connectome.

![Steering the fly, then showing how activity changes from standing still](media/steering.gif)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="media/brain-dark.png">
  <img src="media/brain-light.png" alt="The fly brain in grey, with the fan-shaped body in blue at its centre">
</picture>

*Where the fan-shaped body sits in the brain, drawn from the real neuropil meshes.*

Everything runs in one self-contained HTML file: no server, no network access, and no FlyWire account.

> **The wiring is real; the inputs and some settings are assumptions.** See [What is real and what is assumed](#what-is-real-and-what-is-assumed).

## Run it

**In a browser:** open `fsb3d/fsb_3d_gui.html`.

**In a desktop window:** from the root of this repository,

```bash
pip install -e ".[gui]"
fsb3d
```

`fsb3d --browser` uses your default browser instead. `python -m fsb3d` also works.

## Controls

| Input | Effect |
|---|---|
| ← → (or A D) | Turn the fly |
| ↑ (or W) | Move forward |
| Wind sliders | Set the direction the wind blows toward, and its speed |
| Drag / scroll on the 3D panel | Orbit / zoom |
| Δ vs still | Show how activity and connections *change* from standing still in still air at the same heading |
| Flying | Let the wind carry the fly. Otherwise it stands its ground and feels the full wind |
| Family and subtype chips | Show or hide cell types |
| Connections | Toggle arrows for the 30 subtype pairs carrying the most signal, or whose signal changed most |

If the keys do nothing, click the arena first.

"hΔB says" is the travel direction read from the simulated hΔB cells. Compare it with "Travel", the true direction: it is off by 24° on average, and by up to 87° at some headings.

![Showing one cell family at a time](media/families.gif)

| Family | Neurons | Subtypes shown |
|---|---|---|
| PFN | 443 | 5 |
| hΔ | 189 | 13 |
| vΔ | 391 | 12 |
| FC | 235 | 3 |
| PFR | 30 | 1 |
| PFG | 22 | 1 |
| PFL | 50 | 3 |

## What is real and what is assumed

**From FlyWire**

- The neurons, their cell types and hemisphere.
- Every connection in the simulation, as neuron-to-neuron synapse counts. Signs come from curated transmitter labels where they exist, and otherwise from predictions.
- Left-right position and height for 1,005 of the 1,360 neurons, from where they contact hΔ cells. An hΔ cell is drawn at its output arbor.

**From published recordings**

- How PFN cells respond to movement and airflow. They are inputs to the simulation, not results of it.

**Assumed**

- Gain, baseline drive, time constant, and how each hΔ cell combines its two arbors.
- Glutamate is inhibitory. Cells with no known fast transmitter (PFL2, PFR, PFG and a few others) receive input but send none.
- Brightness is relative to each cell type's own peak, so it cannot be compared between types.

**Schematic**

- The slab shape, depth within it, and the position of the other 355 neurons, mostly PFNp.

## Rebuild from data

```text
pull_layout.py ─────────► layout ─► embed_layout.py ─────────────────────────────────┐
pull_connectivity.py ───► subtype list ──────────────────────────────────────────────┤
pull_model_edges.py ────► network ─► compute_phases.py ───┐                          ├─► build.py ─► fsb_3d_gui.html
pull_hdelta_synapses.py ► positions ► split_hdelta_arbors.py ─► simulate.py ─► embed_model.py ─┘
                                                             template.html ──────────┘
```

After editing `fsb3d/template.html`, run `python pipeline/build.py`. After changing the model in `pipeline/simulate.py`, run:

```bash
python pipeline/simulate.py --plot
python pipeline/embed_model.py
python pipeline/build.py
```

To refresh the data as well:

```bash
pip install -e ".[data]"
python pipeline/pull_layout.py        # public annotations, no account needed
python pipeline/embed_layout.py
python pipeline/pull_connectivity.py  # needs FlyWire access and a token in ~/flywire.secret
python pipeline/build.py
```

`pipeline/pull_model_edges.py` pulls the neuron-level network of the wider central complex that the simulation runs on. Add `--dry-run` to list the neurons and transmitter signs without a token.

Three more scripts build on that network, in this order. `pipeline/compute_phases.py` recovers a relative compass position for the EPG, PFN and PFL cells from wiring alone, with no token. `pipeline/pull_hdelta_synapses.py` pulls synapse positions for the hΔ cells and needs a token. `pipeline/split_hdelta_arbors.py` uses those positions to split each hΔ cell, and its edges, into two arbors.

The viewer's data was pulled in July 2026; the neuron-level network uses FlyWire version 783. Root IDs change as neurons are proofread, so a fresh pull may give different counts.

`python scripts/draw_brain.py` redraws the brain diagram and needs `pip install -e ".[data,sim]"`, but no token. `python scripts/make_gifs.py` re-records the GIFs and needs Google Chrome, ffmpeg and `pip install -e ".[media]"`.

## Simulation

```bash
pip install -e ".[sim]"
python pipeline/simulate.py --plot
```

`pipeline/simulate.py` simulates 1,867 columnar and tangential cells responding to airflow and self-motion. The viewer runs the same model live. Results and limits are in the [documentation](https://jaleesahoule.github.io/fsb-activity-3d/simulation.html), or in [docs/simulation.rst](docs/simulation.rst).

![Simulated activity and signal flow against direction](media/simulation.png)

## Tests

```bash
pip install -e ".[test]"
pytest
```

The tests need no FlyWire token or network access. Two run the viewer in headless Chrome, one of them to check that it matches the Python model, and are skipped if Chrome is not installed.

## Sphinx documentation

`docs/` is the source of the [documentation site](https://jaleesahoule.github.io/fsb-activity-3d/), which GitHub rebuilds on every push to `main`. To build it yourself:

```bash
pip install -e ".[docs]"
sphinx-build docs docs/_build
```

To embed it in another Sphinx project, copy the page in `conf.py`:

```python
html_extra_path = ["fsb_3d_gui.html"]
```

and add an iframe to a page at the root of the site:

```rst
.. raw:: html

   <iframe src="fsb_3d_gui.html" style="width:100%; height:760px; border:0"></iframe>
```

Use an iframe rather than pasting in the HTML, because the page's styles and arrow-key handling would otherwise affect the surrounding documentation. Pages in subfolders need `../` in `src`. PDF and other non-HTML builds cannot show the viewer.

## Data sources

If you use this work, cite FlyWire:

- Dorkenwald et al. (2024). Neuronal wiring diagram of an adult brain. *Nature* 634, 124–138.
- Schlegel et al. (2024). Whole-brain annotation and multi-connectome cell typing of *Drosophila*. *Nature* 634, 139–152.

The simulation's PFN tuning follows:

- Lu et al. (2022). [Transforming representations of movement from body- to world-centric space](https://pubmed.ncbi.nlm.nih.gov/34912123/). *Nature* 601, 98–104.
- Lyu, Abbott & Maimon (2022). [Building an allocentric travelling direction signal via vector computation](https://www.nature.com/articles/s41586-021-04067-0). *Nature* 601, 92–97.
- Currier, Matheson & Nagel (2020). [Encoding and control of orientation to airflow by a set of *Drosophila* fan-shaped body neurons](https://elifesciences.org/articles/61510). *eLife* 9, e61510.

Data was accessed with [fafbseg](https://github.com/navis-org/fafbseg-py). The viewer was built with Claude during a July 2026 connectomics workshop.
