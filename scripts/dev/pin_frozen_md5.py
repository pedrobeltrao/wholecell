# new in wholecell (next build, 2026-12-07)
"""Pin the md5 of frozen inputs that are produced after a config was committed (e.g. the relaxed Jurkat chromatin v9).

    python scripts/dev/pin_frozen_md5.py <config yaml> [--site <site.yaml>] [--check]

Every one-line frozen-input entry `name: {path: "...", md5: "@PIN@", ...}` gets the md5 of its file (path placeholders
resolved with the site file, wholecell.config.load_site); `expected_md5: "@PIN@"` under validate.chromatin gets the md5
of the frozen input named by its preplaced_input. The file is rewritten in place (only the "@PIN@" tokens change);
--check only reports. Exit 1 if a file is missing."""
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)

from wholecell import config as C  # noqa: E402
from wholecell.build import file_checksum  # noqa: E402

TOKEN = '"@PIN@"'


def main():
    path = sys.argv[1]
    site = C.load_site(sys.argv[sys.argv.index("--site") + 1] if "--site" in sys.argv else None)
    check = "--check" in sys.argv
    lines = open(path).read().split("\n")
    md5_of = {}
    bad = []
    for i, ln in enumerate(lines):
        m = re.match(r'^\s+([A-Za-z0-9_]+):\s*\{path:\s*"([^"]+)"', ln)
        if not m or TOKEN not in ln:
            continue
        name, p = m.group(1), C._resolve(m.group(2), site)
        if not os.path.exists(p):
            bad.append(f"{name}: {p} missing"); continue
        h = file_checksum(p, "md5"); md5_of[name] = h
        lines[i] = ln.replace(f"md5: {TOKEN}", f"md5: {h}")
        print(f"{name}\t{h}\t{p}", flush=True)
    pre = None
    for ln in lines:
        m = re.match(r"^\s+preplaced_input:\s*([A-Za-z0-9_]+)", ln)
        if m:
            pre = m.group(1)
    for i, ln in enumerate(lines):
        if re.match(r"^\s+expected_md5:\s*\"@PIN@\"", ln):
            if pre not in md5_of:
                bad.append(f"expected_md5: preplaced_input {pre} not pinned in this file"); continue
            lines[i] = ln.replace(TOKEN, md5_of[pre]); print(f"validate.chromatin.expected_md5\t{md5_of[pre]}", flush=True)
    if bad:
        print("MISSING:\n  " + "\n  ".join(bad), file=sys.stderr); sys.exit(1)
    if not check:
        open(path, "w").write("\n".join(lines))
    left = sum(TOKEN in ln for ln in lines)
    print(f"pinned {len(md5_of)} entries; {left} @PIN@ tokens left", flush=True)
    sys.exit(0 if left == 0 or check else 1)


if __name__ == "__main__":
    main()
