# Carbon layup in Ansys ACP and eigenvalue buckling in Workbench

The original Workbench geometry cannot be used for either job: its ribs and spars are
solids (a shell layup needs surfaces), and the spars do not touch the skin, so the skin
panels have the wrong edge support for buckling. These scripts use the all-shell mesh from
[`../wingfe/wing.py`](../wingfe/wing.py), in which skin, webs and ribs share nodes.

Load: design ultimate lift, 147.15 N per semi-span on the upper skin. Root clamped.

| Script | What it does |
|---|---|
| `shell_mapdl.py` | Static, buckling and modal solve in Ansys MAPDL at any mesh density |
| `acp_layup.py` | Builds the layup in ACP (T300/5208 fabric, rosettes, one modeling group per part), saves an `.acph5` project, exports and solves the laminate. Needs `pip install ansys-acp-core` |
| `build_workbench_buckling.py` | Builds and solves External Model → Static Structural → Eigenvalue Buckling, for the aluminium wing or an ACP laminate |

The Student licence allows one solver session at a time, so run them one after another.

## Buckling mesh convergence ([mapdl_shell_results.csv](mapdl_shell_results.csv))

First buckling factor, as a multiple of ultimate load:

| Mesh | Nodes | Al 0.4 mm | Al 0.5 mm | Al 0.6 mm | CFRP [45/-45/0]s |
|---|---|---|---|---|---|
| × 1 | 2 754 | – | 2.33 | – | 2.59 |
| × 2 | 11 725 | – | 1.401 (wingfe 1.401) | – | 2.045 (wingfe 2.047) |
| × 3 | 26 944 | **0.85** | 1.321 | **1.91** | 1.968 |
| × 4 | 48 411 | – | 1.293 | – | **1.942** |
| × 5 | 76 126 | – | **1.280** | – | – |

Tip deflection changes by less than 0.4 % over the same range: a mesh that is good enough
for deflection is not good enough for buckling. Doubling the load halves the factor
(1.401 → 0.700), as it must. The mode is a local bulge of the upper skin between the spars,
near the root.

## ACP layup

Skin [45/-45/0]s, webs [45/-45]s, ribs [0/90]s, 0.125 mm plies. 0° is spanwise for skins and
webs, chordwise for ribs. Mesh × 3:

| | Mass | Tip (ultimate) | f1 / torsion | Tsai-Wu ratio, y > 50 mm | Buckling |
|---|---|---|---|---|---|
| Laminate typed directly into MAPDL | 0.739 kg | 8.09 mm | 29.7 / 296 Hz | 25.1 | 1.968 |
| **ACP**, plies centred on the surface (`mid`) | 0.739 kg | 8.09 mm | 29.7 / 296 Hz | 25.0 | 1.969 |
| **ACP**, plies laid inward from the mould (`mould`) | 0.739 kg | 8.63 mm | 28.8 / 281 Hz | 24.0 | 1.900 |

`mould` is how a real wing is laid up. The box is slightly shallower, so it is slightly less
stiff. At the clamped root corner itself the Tsai-Wu ratio keeps falling with mesh refinement
(21 → 16.5), because that corner is a stress concentration; only the value away from it is meaningful.

ACP projects: `ansys/acp/wing_acp_mid.acph5` and `wing_acp_mould.acph5` (open in ACP to see
plies, fibre directions and thickness).

## Workbench: Static Structural → Eigenvalue Buckling (mesh × 3)

| | Factors 1 / 2 / 3 | MAPDL, same mesh |
|---|---|---|
| Aluminium 0.5 mm ([images](../../results/buckling_al)) | 1.321 / 1.368 / 1.529 | 1.321 / 1.368 / 1.529 |
| CFRP from ACP `mid` ([images](../../results/buckling_cfrp)) | 1.969 / 2.095 / 2.327 | 1.969 / 2.095 / 2.327 |

The solved projects are large, so they are not in git; the script rebuilds them in
`ansys/buckling_al/` and `ansys/buckling_cfrp/`.

## Negative load factor

With the lift reversed, the flatter lower skin buckles first (mesh × 3):

| | Factor × 6 g | Buckles at (ultimate) |
|---|---|---|
| Aluminium 0.5 mm | 0.70 | about −4.2 g |
| CFRP | 1.30 | about −7.8 g |

A typical negative limit of −0.4 × 4 g = −1.6 g (−2.4 g ultimate) is covered by both.
The design must not be loaded to −6 g.

## Limits

Linear eigenvalue buckling is an upper estimate. Thin curved panels are sensitive to
imperfections, and 1.28 is a modest margin; a nonlinear run with an initial imperfection is
the next step.
