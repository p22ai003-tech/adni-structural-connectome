# Fixed inputs (group level)

- `dkt76_network_mapping.csv`: the network of each of the 76 DKT regions (largest voxel overlap with the AAL3 networks;
  share, rule). Phase 5's DKT analysis reads it through `iit_chain.dkt_map()`, and so do `iteration5/it5L_ms.py` (the
  manuscript's count of limbic regions) and `iteration6/it6_supp.py` (S38), at
  `<IIT_DATA>/derivatives/connectomes_uniform_v3/dkt76_network_mapping.csv`. `revision/make_portable.py` copies
  it there when that file is absent. It was made once, on 25 October 2026, by `tools/phase5/p5_dkt_map.py` from 60
  cognitively normal participants of the earlier uniform rebuild, and the labels-at-scan analysis keeps it as a fixed
  anatomical input.
- `dkt_network_shares_it5L_1792917690.csv`: the shares that Supplementary Table S38 prints (per region: the listed
  network's share, the largest network and its share, 60 participants). `iteration5/it5L_supp_figures.py` (`dkt_shares()`)
  recomputes them from the same 60 participants' parcellations, which are participant-level and not distributed. Without
  them the builder draws its figures and then stops at this table. The number in the file name is the map's modification
  time, as the builder names it.

No participant-level values.
