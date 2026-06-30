"""TEMPLATE -- copy this file to add a new charge-cluster selection.

How to add a selection
----------------------
1. Copy this file to ``selections/<your_name>.py``.
2. Rename / fill in ``match()`` and the ``SELECTION`` metadata below.
3. Register it in ``Charge_cluster_analysis_v2.py``:
     * add ``from selections import <your_name>``
     * add ``<your_name>.SELECTION`` to the ``SELECTIONS`` list.
   Order matters: an ``exclusive=True`` selection that matches stops later
   selections from being evaluated for that cluster.

The ``ClusterContext`` (``ctx``) passed to ``match`` exposes:
    cluster        -- cluster_class.Cluster (x_min/x_max/y_min/y_max/nTriggers/...)
    cluster_hit    -- this cluster's hits as a pandas DataFrame
    t_diff         -- cluster.t_max - cluster.t_min
    hit_positions  -- (N,3) [x, y, absolute drift z]
    hit_rel_xyz    -- (N,3) [x, y, drift z relative to t_min]
    hit_points     -- (N,3) [x, y, t*1e-3] (used for the k-NN endpoint graph)
    start_p, end_p -- the two MST diameter endpoints (stored as Start_*/End_*)
    edge_points    -- hits near an XY edge, or [] if none
    start_point    -- the chosen edge hit (has .x/.y/.t), or None
    t_min          -- cluster.t_min

Helpers available from charge_cluster_utils (imported as ccu):
    ccu.has_edge_start(ctx)     -> bool   (a valid edge start point exists)
    ccu.max_edge_distance(ctx)  -> float | None
    start_hit_min_t(cluster_hit) / start_hit_max_y(cluster_hit) -> (x, y, t)
"""

import charge_cluster_utils as ccu
from charge_cluster_utils import Selection, start_hit_min_t, start_hit_max_y

# Put any thresholds this selection needs here so it stays self-contained.
# MY_THRESHOLD = ...


def match(ctx):
    """Return the start hit ``(x, y, t)`` if the cluster belongs to this
    selection, otherwise ``None``."""
    # Optional -- require a valid edge start point (delete if not needed):
    # if not ccu.has_edge_start(ctx):
    #     return None

    c = ctx.cluster
    if False:   # TODO: replace with your condition, e.g. ``c.nTriggers > 0``
        # TODO: pick a start hit -- one of:
        #   start_hit_min_t(ctx.cluster_hit)
        #   start_hit_max_y(ctx.cluster_hit)
        #   (ctx.start_point.x, ctx.start_point.y, ctx.start_point.t)
        return start_hit_min_t(ctx.cluster_hit)
    return None


SELECTION = Selection(
    key='my_selection',                 # unique id (results dict / dataset grouping)
    subdir='My_Selection',              # output subdirectory name
    suffix='_my_selection_data.h5',     # appended to the input filename stem
    match=match,
    exclusive=False,                    # True = if matched, skip remaining selections
)
