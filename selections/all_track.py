"""All tracks that have at least one matched external (light) trigger."""

import charge_cluster_utils as ccu
from charge_cluster_utils import Selection, start_hit_min_t


def match(ctx):
    # The original gated this block behind the same edge-start guard as the other
    # post-anode-cathode selections (the `continue` after the edge check skipped it
    # too). Retained here only to reproduce that behavior exactly -- drop this line
    # if you want every triggered cluster regardless of whether it has an edge start.
    if not ccu.has_edge_start(ctx):
        return None
    if ctx.cluster.nTriggers > 0:
        return start_hit_min_t(ctx.cluster_hit)
    return None


SELECTION = Selection(
    key='all_track',
    subdir='all_tracks',
    suffix='_all_track_hit_data.h5',
    match=match,
)
