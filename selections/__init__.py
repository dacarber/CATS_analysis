"""Charge-cluster selection modules.

Each module here defines one track-category selection with the same shape:
a ``match(ctx)`` function and a ``SELECTION`` (``charge_cluster_utils.Selection``)
instance. Copy ``template.py`` to add a new one, then register it in
``Charge_cluster_analysis_v2.py``.
"""
