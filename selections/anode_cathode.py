"""Anode-cathode crosser: a cluster whose hits span the full drift window."""

from charge_cluster_utils import Selection, start_hit_min_t

AC_TDIFF_THRESHOLD = 196e3   # (t_max - t_min) above this = full-drift crosser


def match(ctx):
    if ctx.t_diff > AC_TDIFF_THRESHOLD:
        return start_hit_min_t(ctx.cluster_hit)
    return None


SELECTION = Selection(
    key='anode_cathode',
    subdir='Anode_cathode',
    suffix='_ac_track_data.h5',
    match=match,
    exclusive=True,     # matching this skips all other selections for the cluster
)
