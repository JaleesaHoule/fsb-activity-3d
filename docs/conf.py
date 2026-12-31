import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

project = "Fan-shaped body 3D"
author = "Jaleesa Houle"
copyright = "2026, Jaleesa Houle"
extensions = ["sphinx.ext.mathjax", "sphinx_copybutton"]
exclude_patterns = ["_build"]
math_number_all = False
numfig = True

html_theme = "furo"
html_title = "Fan-shaped body 3D"
html_static_path = ["_static"]
html_css_files = ["docs.css"]
html_theme_options = {
    "source_repository": "https://github.com/JaleesaHoule/fsb-activity-3d/",
    "source_branch": "main",
    "source_directory": "docs/",
}
# Copy the self-contained page to the root of the built site, where viewer.rst embeds it.
html_extra_path = ["../fsb3d/fsb_3d_gui.html"]

# Numbers in the text come from the data files, so the docs cannot drift from the model.
net = json.loads((ROOT / "data" / "cx_meta.json").read_text())
sim = json.loads((ROOT / "data" / "sim_summary.json").read_text())
arb = json.loads((ROOT / "data" / "hdelta_arbors_meta.json").read_text())
phase = json.loads((ROOT / "data" / "cx_phases_meta.json").read_text())
page = json.loads((ROOT / "data" / "model_embed.json").read_text())
shuffled = [r["change"] for r in sim["travel_shuffled"]]
source = net["nt_source"]
values = {
    "version": net["materialization"],
    "n_net": f"{net['n_neurons']:,}", "n_edges": f"{net['n_edges']:,}", "n_syn": f"{net['synapses']:,}",
    "syn_exc": f"{net['synapses_by_sign']['excitatory']:,}",
    "syn_inh": f"{net['synapses_by_sign']['inhibitory']:,}",
    "syn_none": f"{net['synapses_by_sign']['unresolved']:,}",
    "n_curated": f"{source['curated'] + source['curated_type'] + source['curated_mixed']:,}",
    "n_predicted": f"{source['predicted']:,}", "n_unsigned": f"{source['unresolved']:,}",
    "n_sim": f"{sim['cells']['simulated']:,}", "n_in": f"{sim['cells']['inputs']:,}",
    "gain": f"{sim['params']['gain']:g}", "bias": f"{sim['params']['bias']:g}",
    "lam": f"{sim['params']['axon_weight']:g}", "tau": f"{sim['params']['tau'] * 1000:g}",
    "dt": f"{sim['params']['dt'] * 1000:g}",
    "width": f"{sim['columns']['width_nm'] / 1000:.1f}", "fit": f"{sim['columns']['fit']:.2f}",
    "sep": f"{arb['median_separation_um']:.0f}", "pair_max": f"{arb['hdelta_pair_distance_nm']['max'] / 1000:.1f}",
    "n_placed": f"{sum(x >= 0 for x in page['x']):,}",
    "epg_d7": f"{phase['epg_minus_delta7_deg']:.0f}",
    "err": f"{sim['travel']['hDeltaB']['change']:.0f}", "err_worst": f"{sim['travel']['hDeltaB']['worst']:.0f}",
    "err_bump": f"{sim['travel']['hDeltaB']['bump']:.0f}",
    "shuf_lo": f"{min(shuffled):.0f}", "shuf_hi": f"{max(shuffled):.0f}",
    "in_b": f"{100 * sim['input_share_simulated']['hDeltaB']:.0f}",
    "in_c": f"{100 * sim['input_share_simulated']['hDeltaC']:.0f}",
    "in_j": f"{100 * sim['input_share_simulated']['hDeltaJ']:.0f}",
}
rst_epilog = "\n".join(f".. |{k}| replace:: {v}" for k, v in values.items())
