# PArallax 1.1.1

* First release: `parallax_query()` ranks library compounds against a two-group expression matrix with WTCS on genes (G)
  and on pathways (P), places them in tiers and reports the pathways that connect each compound to the query.
* Seven pathway mapping methods (`map_pathways()`), one pathway database at a time (`get_pathways()`: latest KEGG from the
  KEGG REST API, MSigDB collections via msigdbr, or the user's own gene sets).
* Figures: `plot_query()` and `parallax_figures()`. Simulated data: `parallax_toy()` and `inst/examples/toy_example.R`.
