# new in wholecell (next build, 2026-12-06)
"""Relaxation hook of the chromatin back-mapping (Jurkat stage s5b, yeast per arm). Identity until an implementation is
registered: the GPU relaxation (crankshaft MC / rigid-body dynamics with the tail-mediated stacking attraction,
chromatin review prototype round 2 relax.py -> GPU port, prototype_r3) plugs in here without touching the callers.

Contract (one region = one chain piece; the prototype relax.build_and_relax signature):
    out, diag = relax(res, geom, guide, obs_pos, obs_nrm, field, params=None, seed=1, obs_beads=None, fixed=None)
  res       dict of the placed region (dnachain.run output): pos (n,3) f64, Rm (n,3,3) f64, quat (n,4) (w,x,y,z),
            level / unwrap_out / unwrap_in (n-1,), u0 (n,), beads (nb,3), boff (n,) (link k = boff[k]:boff[k+1]),
            beads_t / beads_u (nb,3) segment frames, beads_sb (nb,) bp per segment; linker_bp (n-1,) when given
  geom      dnachain.nucleosome_geometry of the library nucleosome (FP / FT / FU per-bp frames, sph core spheres, nrm)
  guide     (n,3) coarse path; obs_pos / obs_nrm fixed surrounding cores; obs_beads fixed surrounding DNA beads
  field     (flo, fh, fok, fcl) allowed region (dnachain.clearance)
  fixed     (n,) bool nucleosomes that must not move (region ends: neighbouring regions' links attach there);
            default: first and last
  returns   (out, diag): out has the same keys, with pos / Rm / quat / beads / beads_t / beads_u replaced (connectivity
            exact, no strand passage, no new overlaps; level / unwrap / u0 / beads_sb unchanged); diag a json-able dict
            with at least "impl".
Registration: register(fn) in-process, or the environment variable WHOLECELL_CHROMATIN_RELAX="package.module:function"
(read at the first call). params["impl"] = "identity" forces the identity.
"""
from __future__ import annotations

import importlib
import os

_IMPL = None


def register(fn):
    """use fn(res, geom, guide, obs_pos, obs_nrm, field, params, seed, obs_beads, fixed) -> (out, diag)"""
    global _IMPL
    _IMPL = fn


def implementation():
    """the registered function, or None (identity)"""
    global _IMPL
    if _IMPL is None:
        spec = os.environ.get("WHOLECELL_CHROMATIN_RELAX", "").strip()
        if spec and spec != "identity":
            mod, fn = spec.split(":")
            _IMPL = getattr(importlib.import_module(mod), fn)
    return _IMPL


def is_identity(params=None):
    return (params or {}).get("impl") == "identity" or implementation() is None


def relax(res, geom, guide, obs_pos, obs_nrm, field, params=None, seed=1, obs_beads=None, fixed=None):
    if is_identity(params):
        return res, {"impl": "identity"}
    out, diag = implementation()(res, geom, guide, obs_pos, obs_nrm, field, params or {}, seed, obs_beads, fixed)
    diag = dict(diag); diag.setdefault("impl", getattr(implementation(), "__module__", "?"))
    return out, diag
