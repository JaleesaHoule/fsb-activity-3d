project = "Fan-shaped body · 3D activity"
extensions = []
exclude_patterns = ["_build"]

html_theme = "alabaster"
html_theme_options = {"page_width": "1240px", "sidebar_width": "200px",
                      "body_max_width": "none"}
# Copy the self-contained page to the root of the built site, where index.rst embeds it.
html_extra_path = ["../fsb3d/fsb_3d_gui.html"]
