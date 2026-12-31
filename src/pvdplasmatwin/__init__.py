"""PVDPlasmaTwin: physics-constrained PVD plasma-state modeling engine.

Phase 0 provides the repository standard, the ``PlasmaState`` v0.1 contract and
its validation/serialization; Phases 1-6 add the pure-Ar, Ar-metal DCMS, HiPIMS
IRM, Berg surface/coupling, Mode C assimilation and Phase 6 data/workflow/
interoperability layers.  The package remains independent of ArSpecTwin.
"""

__version__ = "0.2.0"

__all__ = ["__version__"]
