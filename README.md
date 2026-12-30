# Fan-shaped body · 3D activity

An interactive 3D view of the *Drosophila* fan-shaped body (FB). Steer a fly through wind and watch activity bumps move across 1,360 columnar neurons from the FlyWire connectome.

![Steering the fly while the wind direction changes](media/steering.gif)

Everything runs in one self-contained HTML file: no server, no network access, and no FlyWire account.

> **This is an illustration, not a connectome simulation.** The cell types and connection weights are real. The bump positions and the 3D layout are not. See [What is real and what is schematic](#what-is-real-and-what-is-schematic).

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
| ↑ (or W) | Thrust |
| Wind sliders | Set the direction the wind blows toward, and its speed |
| Drag / scroll on the 3D panel | Orbit / zoom |
| Family and subtype chips | Show or hide cell types |
| Connections | Toggle the arrows between active subtypes |

If the keys do nothing, click the arena first.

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

## What is real and what is schematic

**From FlyWire**

- The 1,360 neurons, with their cell types and hemisphere.
- The 38 × 38 matrix of synapse counts between subtypes. Each neuron's counts are signed by its predicted transmitter: acetylcholine positive, GABA and glutamate negative, and anything else treated as positive.

**Derived from that matrix**

- Bump height: a subtype with more total input gets a taller bump.
- Response time and afterglow: both lengthen with the fraction of a subtype's input that comes from hΔ, vΔ and PFG cells.
- Arrows: drawn between active subtypes whose net weight is at least 1,000 synapses. All of these are net excitatory.

**Set by hand**

- **Where each bump goes.** PFN bumps follow heading plus a fixed offset per subtype. All other bumps follow wind direction, with offsets for PFL2 (180°) and PFL3 (90°). The hΔ bump therefore matches the wind because it is told to; it is not evidence that the circuit computes wind direction.
- **Column.** Neurons of each type and side are spread evenly over 16 columns in root ID order. These are not measured column positions.
- **Layer, depth and slab shape.** Each family is given a band from ventral to dorsal, and hemisphere only shifts a neuron's depth in the slab.

## Rebuild from data

```text
pull_layout.py ──► fsb_layout.json ──► embed_layout.py ──► layout_embed.json ─┐
                        │                                                     ├─► build.py ──► fsb_3d_gui.html
                        └──► pull_connectivity.py ──► conn_embed.json ────────┘
                                                             template.html ───┘
```

After editing `fsb3d/template.html`, run:

```bash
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

The data here was pulled in July 2026. Root IDs change as neurons are proofread, so a fresh pull may give different counts.

`python scripts/make_gifs.py` re-records the GIFs. It needs Google Chrome, ffmpeg and `pip install -e ".[media]"`.

## Sphinx documentation

`docs/` is a working Sphinx site with the live viewer embedded:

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

Data was accessed with [fafbseg](https://github.com/navis-org/fafbseg-py). The viewer was built with Claude during a July 2026 connectomics workshop.
