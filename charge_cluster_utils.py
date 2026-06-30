"""Shared helpers, constants, and the selection framework for the charge-cluster
track classification driver (``Charge_cluster_analysis_v2.py``).

Everything common across selections lives here:
  * physical / geometry constants,
  * the ``Selection`` and ``ClusterContext`` dataclasses (the framework),
  * track-endpoint helpers (k-NN graph / MST diameter),
  * geometry / start-hit helpers and the per-cluster context builder,
  * HDF5 output / accumulation helpers.

Selection-specific thresholds do NOT belong here -- they live in each
``selections/<name>.py`` module so selections stay self-contained.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional

import h5py
import numpy as np
import pandas as pd
import networkx as nx
from scipy.spatial.distance import cdist
from sklearn.neighbors import NearestNeighbors

import consts
from cluster_class import convert_to_numpy


# --- physical / geometry constants ------------------------------------------
DRIFT_V = consts.v_drift * 10.0      # mm/us  (consts.v_drift = 0.1544 cm/us = 1.544 mm/us)
CONTAIN_BORDER = 9                   # mm, XY containment buffer near the tile edge
BORDER_XY = 152.973                  # mm, tile half-width used for the edge-distance test
MIN_HITS = 50                        # ignore clusters with fewer hits than this

# track-endpoint (k-NN graph / MST) parameters
K_NEIGHBORS = 10
PRUNE_LEN = 100                      # mm, min branch length to keep a leaf  (see find_track_endpoints)
NEIGHBOR_LEN = 0.5                   # mm, max nearest-neighbour gap to keep a leaf  (see find_track_endpoints)


# ---------------------------------------------------------------------------
# The selection framework
# ---------------------------------------------------------------------------
@dataclass
class Selection:
    """One track-category selection.

    ``match(ctx)`` returns the chosen start hit ``(x, y, t)`` if the cluster
    belongs to this selection, otherwise ``None``. The driver handles geometry,
    accumulation and output -- a selection only decides membership + start hit.
    """
    key: str                                              # unique id (results dict / dataset grouping)
    subdir: str                                           # output subdirectory, e.g. 'Anode_cathode'
    suffix: str                                           # output filename suffix, e.g. '_ac_track_data.h5'
    match: Callable[["ClusterContext"], Optional[tuple]]
    exclusive: bool = False                               # if matched, skip remaining selections for this cluster


@dataclass
class ClusterContext:
    """Everything precomputed once per cluster and shared with every selection."""
    cluster: object                  # cluster_class.Cluster
    cluster_hit: pd.DataFrame        # this cluster's hits
    t_diff: int                      # t_max - t_min
    hit_positions: np.ndarray        # (N,3) [x, y, t*1e-3*DRIFT_V]            absolute drift z
    hit_rel_xyz: np.ndarray          # (N,3) [x, y, (t-t_min)*1e-3*DRIFT_V]    drift z rel. to t_min
    hit_points: np.ndarray           # (N,3) [x, y, t*1e-3]                    for the k-NN graph
    start_p: np.ndarray              # MST diameter endpoint -> stored as Start_*
    end_p: np.ndarray                # MST diameter endpoint -> stored as End_*
    edge_points: list                # [[x, y, drift_z], ...] for hits near an XY edge
    start_point: object              # itertuples row of the chosen edge hit, or None
    t_min: int                       # cluster.t_min (convenience)


# ---------------------------------------------------------------------------
# Track-endpoint helpers
# ---------------------------------------------------------------------------
def branch_len_to_junction(T, leaf, points):
    """Path length from a degree-1 leaf until the first junction (degree != 2).

    NOTE: currently unused. The leaf pruning this fed was never wired into the
    endpoint selection (the diameter below is computed over the full tree), so it
    is kept here only in case that feature is finished later.
    """
    length = 0.0
    u, prev = leaf, None
    while True:
        nbrs = [v for v in T.neighbors(u) if v != prev]
        if not nbrs:                      # dead end
            break
        v = nbrs[0]
        length += np.linalg.norm(points[u] - points[v])
        prev, u = u, v
        if T.degree(u) != 2:              # hit a junction or another leaf
            break
    return length


def closest_neighbor(leaf, points):
    """Distance from ``leaf`` to its nearest point.

    NOTE (bug #1): as written this includes the point itself, so it always returns
    0.0 -> the leaf filter it fed was a no-op. Kept verbatim for parity; also moot
    because the result was never used (see find_track_endpoints).
    """
    return np.min(np.linalg.norm(points - points[leaf], axis=1))


def find_track_endpoints(hit_points):
    """Return ``(start_p, end_p)``: the two ends of the cluster.

    Builds a k-NN graph over ``hit_points`` (x, y, t), takes its minimum spanning
    tree, and returns the pair of nodes with maximum geodesic distance (the tree
    diameter) found via two Dijkstra passes.
    """
    nbrs = NearestNeighbors(n_neighbors=K_NEIGHBORS + 1, algorithm='ball_tree',
                            n_jobs=-1).fit(hit_points)
    _, indices = nbrs.kneighbors(hit_points)

    G = nx.Graph()
    for i, neighbors in enumerate(indices):
        for j in neighbors[1:]:           # skip self
            G.add_edge(i, j, weight=np.linalg.norm(hit_points[i] - hit_points[j]))
    T = nx.minimum_spanning_tree(G)

    # Tree diameter: farthest node from an arbitrary start, then farthest from that.
    start = next(iter(T.nodes))
    dist = nx.single_source_dijkstra_path_length(T, start, weight='weight')
    u = max(dist, key=dist.get)
    dist = nx.single_source_dijkstra_path_length(T, u, weight='weight')
    v = max(dist, key=dist.get)
    return hit_points[u], hit_points[v]


# ---------------------------------------------------------------------------
# Geometry / start-hit helpers
# ---------------------------------------------------------------------------
def start_hit_min_t(cluster_hit):
    """(x, y, t) of the hit with the smallest t (first one, on ties)."""
    row = cluster_hit.iloc[cluster_hit['t'].values.argmin()]
    return row.x, row.y, row.t


def start_hit_max_y(cluster_hit):
    """(x, y, t) of the hit with the largest y (first one, on ties)."""
    row = cluster_hit.iloc[cluster_hit['y'].values.argmax()]
    return row.x, row.y, row.t


def build_context(cluster, cluster_hit):
    """Precompute everything the selections need for one cluster.

    Mirrors the per-cluster setup the original ``analysis()`` did inline: the three
    coordinate arrays, the order-dependent edge-point scan, and the MST diameter
    endpoints. Runs for every cluster regardless of category.
    """
    t_diff = cluster.t_max - cluster.t_min

    # Per-hit coordinate arrays, built once and reused below.
    x = cluster_hit['x'].values
    y = cluster_hit['y'].values
    t = cluster_hit['t'].values
    hit_positions = np.column_stack([x, y, t * 1e-3 * DRIFT_V])                      # absolute drift z
    hit_rel_xyz = np.column_stack([x, y, (t - cluster.t_min) * 1e-3 * DRIFT_V])      # drift z rel. to t_min
    hit_points = np.column_stack([x, y, t * 1e-3])                                   # for the k-NN graph

    # Candidate start point near an XY edge (order-dependent scan, kept as a loop).
    start_point = None
    edge_points = []
    min_dist = 10000
    for hit in cluster_hit.itertuples(index=False):
        x_border_dist = abs(hit.x) - BORDER_XY
        y_border_dist = hit.y - BORDER_XY
        absy_border_dist = abs(hit.y) - BORDER_XY
        if abs(x_border_dist) < CONTAIN_BORDER or abs(absy_border_dist) < CONTAIN_BORDER:
            edge_points.append([hit.x, hit.y, (hit.t - cluster.t_min) * 1e-3 * DRIFT_V])
            if (x_border_dist < min_dist or y_border_dist < min_dist) and (y_border_dist > -20):
                start_point = hit
                min_dist = x_border_dist if x_border_dist < y_border_dist else y_border_dist

    # MST diameter endpoints -> stored as Start_*/End_* for every category.
    start_p, end_p = find_track_endpoints(hit_points)

    return ClusterContext(
        cluster=cluster, cluster_hit=cluster_hit, t_diff=t_diff,
        hit_positions=hit_positions, hit_rel_xyz=hit_rel_xyz, hit_points=hit_points,
        start_p=start_p, end_p=end_p, edge_points=edge_points, start_point=start_point,
        t_min=cluster.t_min,
    )


# ---------------------------------------------------------------------------
# Edge-start guards (reproduce the original ``edge_points == [] or
# start_point is None`` guard, which gated every non-anode-cathode selection)
# ---------------------------------------------------------------------------
def has_edge_start(ctx):
    """True iff a valid edge start point and edge points exist for this cluster."""
    return ctx.start_point is not None and len(ctx.edge_points) > 0


def max_edge_distance(ctx):
    """Max distance from the edge start point to any edge point, or ``None``.

    Returns ``None`` when there is no valid edge start (so callers inherit the
    original guard for free).
    """
    if not has_edge_start(ctx):
        return None
    sp = ctx.start_point
    start = np.array([[sp.x, sp.y, (sp.t - ctx.t_min) * 1e-3 * DRIFT_V]])
    return np.max(cdist(start, np.array(ctx.edge_points), metric='euclidean'))


def fill_geometry(ctx, start_xyz):
    """Compute and assign the track geometry fields on ``ctx.cluster``.

    ``start_xyz`` = (sx, sy, st): chosen start hit's x, y and *absolute* t.
    The far end is the hit furthest (in absolute x, y, drift-z) from the start hit.
    ``Start_*``/``End_*`` are the MST diameter endpoints carried on the context.
    """
    cluster = ctx.cluster
    sx, sy, st = start_xyz

    # Far end = hit furthest (in absolute x,y,drift-z) from the chosen start hit.
    start_abs = np.array([[sx, sy, st * 1e-3 * DRIFT_V]])
    end_point = ctx.cluster_hit.iloc[np.argmax(cdist(start_abs, ctx.hit_positions))]

    start_coord = np.array([sx, sy, (st - ctx.t_min) * 1e-3 * DRIFT_V])
    end_coord = np.array([end_point.x, end_point.y, (end_point.t - ctx.t_min) * 1e-3 * DRIFT_V])
    vector = end_coord - start_coord
    magnitude = np.linalg.norm(vector)
    cluster_dir = vector / magnitude if magnitude != 0 else vector

    # Transverse residual of every hit w.r.t. the start->end axis (vectorized).
    proj = ctx.hit_rel_xyz - start_coord
    P_T = proj - np.outer(proj @ cluster_dir, cluster_dir)
    # NOTE (bug #2): np.max over the (N,3) residual array is the largest single
    # coordinate component, not the largest transverse distance. Preserved as-is.
    cluster.Width = np.max(P_T)
    cluster.Length = magnitude
    cluster.Dir_x, cluster.Dir_y, cluster.Dir_z = cluster_dir
    cluster.Start_x, cluster.Start_y, cluster.Start_z = ctx.start_p
    cluster.End_x, cluster.End_y, cluster.End_z = ctx.end_p


# ---------------------------------------------------------------------------
# Accumulation / output helpers
# ---------------------------------------------------------------------------
def accumulate(results, key, cluster, cluster_hit):
    """Snapshot the current cluster into ``key`` and stash its hits."""
    # NOTE (bug #4): convert_to_numpy (in cluster_class.py) maps values into the
    # z_anode / z_drift_* fields in the wrong order, corrupting those columns in
    # every output. It is shared by other scripts, so it is flagged rather than
    # patched here.
    results[key]['clusters'].append(convert_to_numpy(cluster))
    results[key]['hits'].append(cluster_hit)


def df_to_struct(df, dtype):
    """Convert a hits DataFrame to a structured array of ``dtype``."""
    return np.array([tuple(row) for row in df.to_records(index=False)], dtype=dtype)


def write_category(dir_path, filename, selection, cluster_list, hit_list):
    """Write one selection's clusters + hits to its HDF5 file (datasets omitted if empty)."""
    out_path = Path(dir_path) / selection.subdir / f'{filename[:-3]}{selection.suffix}'

    cluster_arr = np.concatenate(cluster_list) if cluster_list else None
    if hit_list:
        hits_arr = df_to_struct(pd.concat(hit_list, ignore_index=True), consts.hits_dtype)
    else:
        hits_arr = np.array([], dtype=consts.hits_dtype)

    print(out_path)
    with h5py.File(out_path, 'w') as f:
        if cluster_arr is not None and len(cluster_arr) > 0:
            f.create_dataset('clusters', data=cluster_arr)
        if len(hits_arr) > 0:
            f.create_dataset('hits', data=hits_arr)
