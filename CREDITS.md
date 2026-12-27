# What is not ours

Everything else in this repository is free under MIT or Apache-2.0.

## Inside the files

| What | Whose | Licence | Where |
|---|---|---|---|
| meshoptimizer 1.3.0, its decoder | Arseny Kapoulkine | MIT, notice in `page/LICENSE-meshoptimizer.md` | packed into `page/index.html` |
| Old Standard TT, cut down and renamed "Knee Book" | The Old Standard Project Authors | SIL Open Font License 1.1, `page/fonts/LICENSE-old-standard.txt` | `page/fonts/`, packed into the page |
| Routed Gothic, cut down and renamed "Knee Engraved" | Darren Embry | SIL Open Font License 1.1, `page/fonts/LICENSE-routed-gothic.md` | the same |
| 46 prices of machined parts | "QuotedPart CNC Machining Cost Index", [quotedpart.com](https://quotedpart.com/cnc-machining-cost-index) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); we fitted a line through them | the copied table is `analysis/cost/quotedpart-index-2026-12.csv`: 46 parts, four quantities each. Used in `knee/cost.py`, `analysis/cost/check.json`, `analysis/assembly/order.md` |

The fonts stay under their own licence, also when you take them out of the page. The lettering on the parts and in the drawings was set in Inter; the font itself is not here.

## Numbers we read and quote

The papers, reports and data sheets themselves are not here. Follow the links.

| Source | Used for |
|---|---|
| Fukuchi, Fukuchi, Duarte 2018, [PeerJ 6:e4640](https://doi.org/10.7717/peerj.4640), data [doi 10.6084/m9.figshare.5722711](https://doi.org/10.6084/m9.figshare.5722711) | how people walk. `analysis/motion/human_gait.json` holds averages we worked out from it, and `page/data/motion.json` the walk made from them. The raw files are not here, because the data page names no licence that we could read. `analysis/motion/gait_dataset.py` says how to fetch them |
| Figure 2 of [arXiv 2602.21666](https://arxiv.org/abs/2602.21666) | how the Unitree G1 walks. `analysis/motion/g1_gait.json` holds points we read off the curve. The figure is not here |
| A knee design published on 22 December 2026: [the author's page](https://grantgao.net/g1-actuator/), [an article about it](https://agientry.com/en/articles/grant-gao-autonomous-knee-actuator) and [the same author's notes on taking a Unitree G1 knee apart](https://docs.google.com/document/d/1L9zMe33qvhEtbRhAXO8OAPDpGdojM8aTmtsegJugkdE) | the 131 N·m per kilogram (from the article), the case at 3,000 turns a minute, and the sizes of the G1's knee. In the files it is called "the rival" |
| Data sheets of TQ-Systems (ILM motors), Kollmorgen (TBM2G), CubeMars, maxon, and the papers named in `validation/motors.json` | the 24 motors we predicted. Each value has its source beside it in `validation/motors.json`, `evidence_tq_g1.json` and `evidence_others.json` |
| THK, SKF, Infineon, Texas Instruments, Murata, Vishay, Monolithic Power Systems, Renesas, Parker Lord, Henkel, Smalley, Arnold Magnetics, Tata Steel and the shops linked in `parts.csv` and `analysis/buyable.json` | sizes, strengths, prices and lead times of parts to buy. The names belong to their owners. None of them has seen this work |
| Books, papers, patents and reports from 1841 to 2026 in `frontier.jsonl`, `analysis/history/` and `dense/notes/` | what others had learned. They are quoted in a few words each, with author, year, page and link. Those words are their authors' |

## Programs it was made with

None of them is copied here: NumPy, SciPy, Numba, build123d on Open CASCADE, manifold3d, trimesh, Shapely, Matplotlib, Gmsh, NGSolve, CalculiX, FEniCSx, esbuild, Blender and ffmpeg. The second reader used occt-import-js.
