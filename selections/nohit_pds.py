"""No-PDS-hit track: crosses the cathode (low y) but offset in x from the PDS."""

import charge_cluster_utils as ccu
from charge_cluster_utils import Selection, start_hit_max_y


def match(ctx):
    # Edge-start guard (reproduces the original behavior; see all_track.py).
    if not ccu.has_edge_start(ctx):
        return None
    c = ctx.cluster
    if c.y_min < -140 and ((c.x_max > 50 and c.x_min > 50) or
                           (c.x_max < -50 and c.x_min < -50)):
        return start_hit_max_y(ctx.cluster_hit)
    return None


SELECTION = Selection(
    key='nohit_pds',
    subdir='No_PDS_Hit',
    suffix='_No_PDS_hit_data.h5',
    match=match,
)
