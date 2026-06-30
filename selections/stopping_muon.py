"""Stopping muon: enters near an XY edge and stops inside the active volume."""

import charge_cluster_utils as ccu
from charge_cluster_utils import Selection

MAX_EDGE_DIST = 5    # mm, start hit must be within this of every edge point


def match(ctx):
    edge_max = ccu.max_edge_distance(ctx)   # None when there is no valid edge start
    if edge_max is None:
        return None
    c = ctx.cluster
    if edge_max < MAX_EDGE_DIST and c.y_min > -126 and c.x_max < 126:
        sp = ctx.start_point
        return (sp.x, sp.y, sp.t)
    return None


SELECTION = Selection(
    key='stopping_muon',
    subdir='Stopping_muon',
    suffix='_stopping_track_data.h5',
    match=match,
)
