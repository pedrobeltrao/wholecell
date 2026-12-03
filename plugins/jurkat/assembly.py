"""Jurkat parts of the unified assembly preset (pools: unified; next build 2026-12-03).

  assembly_hook  jurkat_nucleosome_count  nucleosomes = those placed by the genome-mapped chromatin pre-pass (the v7
                 rule N8 moved into assembly, decision 2026-12-03): data.nucleosome_count_json -> n_nucleosomes
"""
from __future__ import annotations

import json

from wholecell.registry import register


def nucleosome_count(st):
    p = st.data.get("nucleosome_count_json")
    if not p:
        raise KeyError("assembly data.nucleosome_count_json (the chromatin pre-pass JSON with n_nucleosomes) is required "
                       "by hook jurkat_nucleosome_count")
    n = int(json.load(open(st.ctx.resolve(p)))["n_nucleosomes"])
    st.ctx.say(f"nucleosomes placed by the genome-mapped chromatin: {n:,}")
    return n


register("assembly_hook", "jurkat_nucleosome_count")(nucleosome_count)
