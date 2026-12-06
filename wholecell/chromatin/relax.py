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

Batched form (2026-12-07; several independent regions in one call, e.g. one GPU system):
    outs, batch_diag = relax_batch(items, geom, params=None)
  items     list of dicts with the hook arguments: res, guide, obs_pos, obs_nrm, field, seed, obs_beads, fixed (regions
            must not depend on each other: no region may be another's obstacle)
  returns   ([(out, diag)] in item order, batch_diag) with the single-region contract per item
Batch registration: register_batch(fn), WHOLECELL_CHROMATIN_RELAX_BATCH="module:function", or the module of the
single-region function if it defines relax_batch_hook; without one, relax_batch loops over relax().
Config-driven selection (builds; no environment variable): params["impl"] = "module" (a module defining relax_hook /
relax_batch_hook, e.g. "wholecell.chromatin.relax_gpu"); other params keys go to that implementation (relax_gpu:
protocol keys EPS, SWEEPS, ...; "python" = the GPU env interpreter when the caller runs in the core env).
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


_IMPL_BATCH = None


def register_batch(fn):
    """use fn(items, geom, params) -> ([(out, diag)], batch_diag) for relax_batch"""
    global _IMPL_BATCH
    _IMPL_BATCH = fn


def _from_params(params, name):
    """params["impl"] = "module" or "module:function": the implementation named by the caller's config"""
    spec = (params or {}).get("impl")
    if not spec or spec == "identity":
        return None
    mod, _, fn = spec.partition(":")
    m = importlib.import_module(mod)
    if fn and name == "relax_hook":
        return getattr(m, fn)
    return getattr(m, name, None)


def batch_implementation(params=None):
    """the batch function for these params: config impl, registered, env, or the single-region module's relax_batch_hook"""
    global _IMPL_BATCH
    if (params or {}).get("impl"):
        return _from_params(params, "relax_batch_hook")
    if _IMPL_BATCH is None:
        spec = os.environ.get("WHOLECELL_CHROMATIN_RELAX_BATCH", "").strip()
        if spec and spec != "identity":
            mod, fn = spec.split(":")
            _IMPL_BATCH = getattr(importlib.import_module(mod), fn)
        elif implementation() is not None:
            _IMPL_BATCH = getattr(importlib.import_module(implementation().__module__), "relax_batch_hook", None)
    return _IMPL_BATCH


def is_identity(params=None):
    impl = (params or {}).get("impl")
    if impl:
        return impl == "identity"
    return implementation() is None


def _impl_params(params):
    return {k: v for k, v in (params or {}).items() if k != "impl"}


def relax(res, geom, guide, obs_pos, obs_nrm, field, params=None, seed=1, obs_beads=None, fixed=None):
    if is_identity(params):
        return res, {"impl": "identity"}
    fn = _from_params(params, "relax_hook") if (params or {}).get("impl") else implementation()
    out, diag = fn(res, geom, guide, obs_pos, obs_nrm, field, _impl_params(params), seed, obs_beads, fixed)
    diag = dict(diag); diag.setdefault("impl", getattr(fn, "__module__", "?"))
    return out, diag


def relax_batch(items, geom, params=None):
    """several independent regions in one call; ([(out, diag)], batch_diag). Identity: the inputs unchanged."""
    if is_identity(params):
        return [(it["res"], {"impl": "identity"}) for it in items], {"impl": "identity", "n_regions": len(items)}
    fb = batch_implementation(params)
    if fb is None:                       # single-region implementation only: one call per item, in order
        outs = [relax(it["res"], geom, it.get("guide"), it.get("obs_pos"), it.get("obs_nrm"), it.get("field"), params,
                      it.get("seed", 1), it.get("obs_beads"), it.get("fixed")) for it in items]
        return outs, {"impl": outs[0][1].get("impl", "?") if outs else "none", "n_regions": len(items), "batched": False}
    outs, gd = fb(items, geom, _impl_params(params))
    for _, d in outs:
        d.setdefault("impl", getattr(fb, "__module__", "?"))
    gd = dict(gd); gd.setdefault("impl", getattr(fb, "__module__", "?"))
    return outs, gd
