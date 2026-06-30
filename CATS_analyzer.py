"""Charge-cluster track classification (driver).

For every charge cluster in a set of clustered HDF5 files, classify it into one or
more track categories (anode-cathode crosser, stopping muon, PDS-hit, no-PDS-hit,
all-triggered), compute its track geometry (start/end, direction, length, width),
and write each category to its own HDF5 file in a per-category subdirectory.

This script is just the driver. The shared machinery lives in
``charge_cluster_utils.py`` and each track category is its own module under
``selections/``. To add a new selection: copy ``selections/template.py`` to
``selections/<your_name>.py``, fill in its ``match()`` and ``SELECTION``, then add
the two marked lines below (an import + a ``SELECTIONS`` list entry).

Outputs are intended to be identical to ``Charge_cluster_analysis.py``. A few latent
logic bugs are intentionally left as-is and flagged with ``NOTE:`` comments in
``charge_cluster_utils.py`` and ``cluster_class.py``; fixing them would change physics
results and was explicitly out of scope.
"""

import argparse
import glob
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from tqdm import tqdm

from cluster_class import load_cluster
from charge_cluster_utils import (
    MIN_HITS, build_context, fill_geometry, accumulate, write_category,
)

# --- register selections ----------------------------------------------------
# To add a new selection, add one import here and one entry to SELECTIONS below.
# Order matters: an ``exclusive=True`` selection that matches stops later
# selections for that cluster (anode-cathode must therefore stay first).
from selections import anode_cathode, stopping_muon, nohit_pds, hit_pds, all_track

SELECTIONS = [
    anode_cathode.SELECTION,
    stopping_muon.SELECTION,
    nohit_pds.SELECTION,
    hit_pds.SELECTION,
    #all_track.SELECTION,
]

# default input files (was hard-coded inline in the original script)
DEFAULT_INPUT_GLOB = (
    '/Users/danielcarber/Documents/DUNE/Datafiles_SC/June_2026_run/'
    'clustered_converted_tile-id-10x10-raw_2026_06_13_/*.h5'
)


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------
def analysis(clusters, hits, filename, dir_path):
    results = {sel.key: {'clusters': [], 'hits': []} for sel in SELECTIONS}

    for cl_id in tqdm(clusters['id']):
        cluster = load_cluster(clusters[clusters['id'] == cl_id])
        cluster_hit = hits[hits['cluster_index'] == cl_id]
        if cluster.nhit < MIN_HITS:
            continue

        ctx = build_context(cluster, cluster_hit)

        for sel in SELECTIONS:
            start_xyz = sel.match(ctx)
            if start_xyz is not None:
                fill_geometry(ctx, start_xyz)
                accumulate(results, sel.key, ctx.cluster, ctx.cluster_hit)
                if sel.exclusive:          # == the original `continue` after anode-cathode
                    break

    for sel in SELECTIONS:
        write_category(dir_path, filename, sel,
                       results[sel.key]['clusters'], results[sel.key]['hits'])


def main(input_glob=DEFAULT_INPUT_GLOB):
    for filepath in glob.glob(input_glob):
        print(filepath)
        name = Path(filepath).name
        dir_path = Path(filepath).parent.parent      # outputs live one level above the input dir

        for sel in SELECTIONS:
            (dir_path / sel.subdir).mkdir(parents=True, exist_ok=True)

        with h5py.File(filepath, 'r') as f:
            if 'hits' not in f.keys():
                raise Exception("This file doesn't have hits saved. "
                                "Please redo the clustering with hit data saved")
            clusters = np.array(f['clusters'])
            clusters = clusters[clusters['nhit'] > MIN_HITS]
            hits = pd.DataFrame(np.array(f['hits']))

        analysis(clusters, hits, name, dir_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('-i', '--input', default=DEFAULT_INPUT_GLOB,
                        help='glob pattern for the input clustered HDF5 file(s)')
    args = parser.parse_args()
    main(args.input)
