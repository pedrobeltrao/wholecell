# new in wholecell (next build, 2026-12-06)
"""Writes the fixtures of tests/test_chromatin_dnachain.py (run once; inputs read-only):
  tests/data/chromatin/nucleosome_1kx5.npz   beads + kind of the 1KX5 library entry (jurkat/yc/pipeline/lib/NUCLEOSOME.npz:
                                              the frame of the Jurkat v8 / v9 chromatin)
  tests/data/chromatin/round1_closed.npz     a 150-nucleosome chain grown by the ROUND-1 prototype
                                              (data/derived/chromatin_review_2026-12-05/prototype/dnachain.py, no u0) on
                                              the synthetic guide / field of the test: pos, beads, level
usage: python scripts/dev/make_dnachain_fixture.py <workspace root>"""
import os
import sys

import numpy as np

W = sys.argv[1] if len(sys.argv) > 1 else "/cluster/work/beltrao/pbeltrao/agentic_ai/workspaces/virtualcell"
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "tests"))
sys.path.insert(0, os.path.join(W, "data/derived/chromatin_review_2026-12-05/prototype"))
import dnachain as R1                    # noqa: E402  round-1 prototype
import test_chromatin_dnachain as T      # noqa: E402  synthetic inputs

z = np.load(os.path.join(W, "jurkat/yc/pipeline/lib/NUCLEOSOME.npz"))
np.savez_compressed(os.path.join(REPO, "tests/data/chromatin/nucleosome_1kx5.npz"), beads=z["beads"], kind=z["kind"])
lbp, guide, field = T.synthetic(150)
r = R1.run(T.SEED, lbp, guide, field, np.zeros((0, 3)), np.zeros((0, 3)), T.PARAMS, R1.nucleosome_geometry())
np.savez_compressed(os.path.join(REPO, "tests/data/chromatin/round1_closed.npz"), pos=r["pos"], beads=r["beads"], level=r["level"])
print("fixtures written; levels", np.bincount(r["level"], minlength=4))
