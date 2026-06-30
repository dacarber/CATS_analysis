# CATS Analyzer

Classifies charge clusters from SingleCube LArTPC data into track categories (anode-cathode crosser, stopping muon, PDS-hit, etc.), computes track geometry, and writes each category to its own HDF5 output file.

---

## Directory layout

```
CATS_analysis/
├── CATS_analyzer.py          # Main driver script — run this
├── charge_cluster_utils.py   # Shared helpers and the selection framework
├── README.md                 # This file
└── selections/
    ├── __init__.py
    ├── template.py           # Copy this to add a new selection
    ├── anode_cathode.py
    ├── stopping_muon.py
    ├── hit_pds.py
    ├── nohit_pds.py
    └── all_track.py
```

> **Note:** `CATS_analyzer.py` also imports `cluster_class.py` and `consts.py` from the parent `charge_reco/` directory. Run the script from `CATS_analysis/` with `charge_reco/` on your Python path (see below).

---

## Requirements

```
h5py
numpy
pandas
networkx
scipy
scikit-learn
tqdm
```

Install with:
```bash
pip install h5py numpy pandas networkx scipy scikit-learn tqdm
```

---

## Running the analysis

The script reads clustered HDF5 files produced by the charge-clustering step and writes one output HDF5 per input file per active selection.

### Basic usage

```bash
# From inside the CATS_analysis/ directory:
cd charge_reco/CATS_analysis

python CATS_analyzer.py -i "/path/to/clustered_files/*.h5"
```

The `-i` flag accepts a glob pattern (quoted to prevent shell expansion). If omitted, the default path hard-coded in `CATS_analyzer.py` is used.

### What happens

For each input file `clustered_foo.h5` in the input directory, the script:

1. Loads `clusters` and `hits` datasets from the HDF5 file.
2. Skips clusters with fewer than 50 hits (`MIN_HITS`).
3. For every remaining cluster, runs each registered selection in order.
4. Writes matching clusters and hits to per-category output files one level **above** the input directory:

```
/path/to/
├── clustered_files/
│   └── clustered_foo.h5          # input
├── Anode_cathode/
│   └── clustered_foo_ac_track_data.h5
├── Stopping_muon/
│   └── clustered_foo_stopping_track_data.h5
├── PDS_Hit/
│   └── clustered_foo_PDS_hit_data.h5
└── No_PDS_Hit/
    └── clustered_foo_No_PDS_hit_data.h5
```

Each output file contains `clusters` and `hits` datasets (omitted if empty).

### Enabling / disabling selections

Open `CATS_analyzer.py` and comment/uncomment entries in the `SELECTIONS` list:

```python
SELECTIONS = [
    anode_cathode.SELECTION,
    stopping_muon.SELECTION,
    nohit_pds.SELECTION,
    hit_pds.SELECTION,
    # all_track.SELECTION,    # uncomment to enable
]
```

**Order matters:** `anode_cathode` must stay first — it is marked `exclusive=True`, meaning a cluster that matches it will not be evaluated against any later selections.

---

## Current selections

| Selection | Output subdirectory | Criteria |
|---|---|---|
| `anode_cathode` | `Anode_cathode/` | t_max − t_min > 196,000 (full drift window crosser). **Exclusive** — stops further matching for this cluster. |
| `stopping_muon` | `Stopping_muon/` | Has edge hits; all edge hits within 5 mm of the start point; contained in y > −126 mm and x < 126 mm. |
| `nohit_pds` | `No_PDS_Hit/` | y_min < −140 mm and all x values on the same side (all > 50 mm or all < −50 mm). |
| `hit_pds` | `PDS_Hit/` | y_min < −140 mm and −50 mm < x_min, x_max < 50 mm (in front of PDS). |
| `all_track` | `all_tracks/` | At least one matched external trigger (`nTriggers > 0`). Disabled by default. |

A single cluster can match multiple non-exclusive selections (e.g. `stopping_muon` and `all_track`).

---

## Adding a new selection

Adding a selection takes three steps and touches two files.

### Step 1 — Copy the template

```bash
cp selections/template.py selections/my_selection.py
```

### Step 2 — Fill in `selections/my_selection.py`

Open the file and edit three things:

**a) Set any thresholds at the top:**
```python
MY_THRESHOLD = 42.0
```

**b) Write the `match(ctx)` function.** Return `(x, y, t)` for the start hit if the cluster belongs to this selection, or `None` if it doesn't:
```python
def match(ctx):
    # Optional: require a valid edge start point
    # if not ccu.has_edge_start(ctx):
    #     return None

    c = ctx.cluster
    if c.some_field > MY_THRESHOLD:
        return start_hit_min_t(ctx.cluster_hit)   # or start_hit_max_y(...)
    return None
```

**c) Fill in the `SELECTION` metadata:**
```python
SELECTION = Selection(
    key='my_selection',              # unique id (used for the results dict)
    subdir='My_Selection',           # output subdirectory name
    suffix='_my_selection_data.h5',  # appended to the input filename stem
    match=match,
    exclusive=False,                 # True = skip later selections if this matches
)
```

#### What `ctx` (ClusterContext) provides

| Field | Type | Description |
|---|---|---|
| `ctx.cluster` | `Cluster` | Cluster object with `x_min/x_max/y_min/y_max/nTriggers/nhit/t_min/t_max/...` |
| `ctx.cluster_hit` | `DataFrame` | This cluster's hits (`x`, `y`, `t`, `q`, ...) |
| `ctx.t_diff` | `int` | `t_max − t_min` |
| `ctx.start_point` | row or `None` | Chosen edge hit (has `.x`, `.y`, `.t`), or `None` if no edge hit found |
| `ctx.edge_points` | `list` | All edge hits as `[x, y, drift_z]`, or `[]` |
| `ctx.start_p`, `ctx.end_p` | `ndarray` | MST diameter endpoints (stored as `Start_*`/`End_*` geometry fields) |
| `ctx.hit_positions` | `(N,3) ndarray` | `[x, y, absolute_drift_z]` |
| `ctx.hit_rel_xyz` | `(N,3) ndarray` | `[x, y, drift_z_relative_to_t_min]` |
| `ctx.t_min` | `int` | `cluster.t_min` |

#### Helper functions (from `charge_cluster_utils`)

| Helper | Returns | Notes |
|---|---|---|
| `start_hit_min_t(ctx.cluster_hit)` | `(x, y, t)` | Hit with the smallest `t` |
| `start_hit_max_y(ctx.cluster_hit)` | `(x, y, t)` | Hit with the largest `y` |
| `ccu.has_edge_start(ctx)` | `bool` | True if `start_point` is not None and `edge_points` is non-empty |
| `ccu.max_edge_distance(ctx)` | `float` or `None` | Max distance from start point to any edge point; `None` if no edge start |

### Step 3 — Register it in `CATS_analyzer.py`

Add one import and one list entry (order in the list controls evaluation order):

```python
# At the top of CATS_analyzer.py, with the other selection imports:
from selections import anode_cathode, stopping_muon, nohit_pds, hit_pds, all_track, my_selection

SELECTIONS = [
    anode_cathode.SELECTION,   # exclusive — keep first
    stopping_muon.SELECTION,
    nohit_pds.SELECTION,
    hit_pds.SELECTION,
    my_selection.SELECTION,    # add your selection here
]
```

That's it. Re-run `CATS_analyzer.py` and the new output subdirectory will be created automatically.

---

## How the framework works (brief overview)

```
CATS_analyzer.py
│
│  for each cluster:
│    ctx = build_context(cluster, cluster_hit)   # precompute coords, edge scan, MST
│    for sel in SELECTIONS:
│      start_xyz = sel.match(ctx)                # selection decides yes/no + start hit
│      if start_xyz:
│        fill_geometry(ctx, start_xyz)            # compute Length, Width, Dir, Start, End
│        accumulate(results, sel.key, ...)        # stash cluster + hits
│        if sel.exclusive: break                  # anode-cathode: skip remaining
│
│  for each selection:
│    write_category(...)                          # concat + write HDF5
```

Each selection module only has two things: a `match(ctx)` function and a `SELECTION` object. Everything else is handled by the driver and `charge_cluster_utils.py`.
