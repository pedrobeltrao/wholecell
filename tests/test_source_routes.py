"""config/source_routes.tsv and fetch_inputs.py --source (offline: file:// URLs and a local git repository, seconds):

    python tests/test_source_routes.py        (or pytest tests/test_source_routes.py)

  routes_table     the routes file parses; methods are known; url/tar_member/git_dir rows have what their method needs;
                   git_dir targets are folder prefixes; no two routes share a target
  fetch_excluded   every method against a fake EXCLUDED table: url, tar_member and git_dir downloads are installed when
                   their md5 matches; a download whose md5 differs is kept as <file>.download and reported; a manual row
                   is listed with its page and file; a second run finds everything in place and downloads nothing
  install_exdev    os.replace failing with EXDEV between folders (temp folder and data root on different file
                   systems): _install still puts the file, and a download whose md5 differs its .download, in place
  fetch_exdev      fetch_excluded with that os.replace: downloads are installed, the temp folders are hidden
                   <root>/.fetch_src_* folders, removed at the end
  exit_code        fetch_inputs.py --source (fake dataset, huggingface_hub replaced) exits 1 with a summary when a
                   required download fails, and 0 when only a browser-only file is missing
"""
import argparse
import errno
import hashlib
import importlib.util
import io
import os
import subprocess
import sys
import tarfile
import tempfile
import types

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
_spec = importlib.util.spec_from_file_location("fetch_inputs", os.path.join(REPO, "scripts", "fetch_inputs.py"))
FX = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(FX)


def _md5(b):
    return hashlib.md5(b).hexdigest()


def test_routes_table():
    R = FX.read_routes()
    assert len(R) >= 19 and list(R.columns) == ["target_root", "target_path", "method", "url", "member", "commit", "source"]
    assert set(R.method) <= {"url", "tar_member", "git_dir", "manual"}, set(R.method)
    assert not R.duplicated(["target_root", "target_path"]).any()
    for q in R.itertuples():
        assert q.url.startswith("https://"), q
        if q.method in ("tar_member", "git_dir", "manual"):
            assert q.member, q
        if q.method == "git_dir":
            assert q.target_path.endswith("/") and len(q.commit) == 40, q


def test_fetch_excluded():
    with tempfile.TemporaryDirectory() as t:
        src, root = os.path.join(t, "src"), os.path.join(t, "root")
        os.makedirs(src)
        good, bad = b"table v1\n", b"table v2\n"
        open(os.path.join(src, "a.xls"), "wb").write(good)
        open(os.path.join(src, "b.xls"), "wb").write(bad)            # the source changed since the paper builds
        with tarfile.open(os.path.join(src, "t.tar.gz"), "w:gz") as tf:
            for n, b in (("x.fa", b">x\nACGU\n"), ("y.fa", b">y\n")):
                ti = tarfile.TarInfo(n); ti.size = len(b); tf.addfile(ti, io.BytesIO(b))
        g = os.path.join(t, "repo")
        os.makedirs(os.path.join(g, "peaks")); os.makedirs(os.path.join(g, "other"))
        beds = {f"p{i}.bed": f"chrI\t{i}\t{i + 9}\n".encode() for i in range(3)}
        for n, b in beds.items():
            open(os.path.join(g, "peaks", n), "wb").write(b)
        open(os.path.join(g, "other", "big.bin"), "wb").write(b"0" * 100)
        run = lambda *c: subprocess.run(c, cwd=g, check=True, capture_output=True)
        run("git", "init", "-q"); run("git", "add", ".")
        run("git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "x")
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=g, capture_output=True, text=True).stdout.strip()
        routes = os.path.join(t, "routes.tsv")
        rows = [("d/a.xls", "url", f"file://{src}/a.xls", "", ""), ("d/b.xls", "url", f"file://{src}/b.xls", "", ""),
                ("d/x.fa", "tar_member", f"file://{src}/t.tar.gz", "x.fa", ""),
                ("d/peaks/", "git_dir", f"file://{g}", "peaks", commit),
                ("d/m.xlsx", "manual", "https://example.org/article", "mmc9.xlsx", "")]
        open(routes, "w").write("# test\ntarget_root\ttarget_path\tmethod\turl\tmember\tcommit\tsource\n" +
                                "".join(f"yeast_root\t{p}\t{m}\t{u}\t{mem}\t{c}\tsrc\n" for p, m, u, mem, c in rows))
        E = pd.DataFrame([dict(input="i", cell="yeast", target_root="yeast_root", target_path=p, bytes=str(len(b)),
                               md5=_md5(b), why="w", route="fetch from source: x")
                          for p, b in [("d/a.xls", good), ("d/b.xls", good), ("d/x.fa", b">x\nACGU\n"),
                                       ("d/m.xlsx", b"manual")] + [(f"d/peaks/{n}", b) for n, b in beds.items()]])
        FX.ROUTES = routes
        a = argparse.Namespace(source=True, with_optional=False)
        out = io.StringIO(); sys.stdout, so = out, sys.stdout
        try:
            FX.fetch_excluded(E, {"yeast_root": root}, a, {"yeast"})
        finally:
            sys.stdout = so
        txt = out.getvalue()
        d = os.path.join(root, "d")
        assert open(os.path.join(d, "a.xls"), "rb").read() == good
        assert open(os.path.join(d, "x.fa"), "rb").read() == b">x\nACGU\n"
        assert {n: open(os.path.join(d, "peaks", n), "rb").read() for n in beds} == beds
        assert not os.path.exists(os.path.join(d, "b.xls")) and os.path.exists(os.path.join(d, "b.xls.download"))
        assert "5 fetched" in txt and "md5 differs" in txt and "https://example.org/article" in txt and "mmc9.xlsx" in txt, txt
        out = io.StringIO(); sys.stdout = out
        try:
            FX.fetch_excluded(E, {"yeast_root": root}, argparse.Namespace(source=False, with_optional=False), {"yeast"})
        finally:
            sys.stdout = so
        txt = out.getvalue()
        assert "5 in place" in txt and "fetched" not in txt, txt


def _exdev_replace():
    """os.replace that fails with EXDEV between two folders (as across file systems), real within one folder"""
    real = os.replace

    def fake(src, dst):
        if os.path.dirname(os.path.abspath(src)) != os.path.dirname(os.path.abspath(dst)):
            raise OSError(errno.EXDEV, os.strerror(errno.EXDEV), src, None, dst)
        return real(src, dst)
    return real, fake


def test_install_exdev():
    with tempfile.TemporaryDirectory() as t:
        good, bad = b"table v1\n", b"table v2\n"
        dl = os.path.join(t, "tmp"); os.makedirs(dl)
        dst = os.path.join(t, "root", "d", "a.xls")
        real, FX.os.replace = _exdev_replace()
        try:
            open(os.path.join(dl, "x"), "wb").write(good)
            try:
                real(os.path.join(dl, "x"), os.path.join(t, "x"))      # the real one, unchanged
            except OSError:
                raise AssertionError("os.replace within one file system failed")
            open(os.path.join(dl, "x"), "wb").write(good)
            assert FX._install(os.path.join(dl, "x"), dst, _md5(good)) == "fetched"
            open(os.path.join(dl, "y"), "wb").write(bad)
            dst2 = os.path.join(t, "root", "e", "b.xls")
            assert "kept as" in FX._install(os.path.join(dl, "y"), dst2, _md5(good))
        finally:
            FX.os.replace = real
        assert open(dst, "rb").read() == good and open(dst2 + ".download", "rb").read() == bad
        assert not os.path.exists(dst2) and os.listdir(dl) == []
        assert sorted(os.listdir(os.path.dirname(dst))) == ["a.xls"]            # no .part file left


def test_fetch_exdev():
    with tempfile.TemporaryDirectory() as t:
        src, root = os.path.join(t, "src"), os.path.join(t, "root")
        os.makedirs(src)
        good = b"table v1\n"
        open(os.path.join(src, "a.xls"), "wb").write(good)
        routes = os.path.join(t, "routes.tsv")
        open(routes, "w").write("target_root\ttarget_path\tmethod\turl\tmember\tcommit\tsource\n"
                                f"yeast_root\td/a.xls\turl\tfile://{src}/a.xls\t\t\tsrc\n")
        E = pd.DataFrame([dict(input="i", cell="yeast", target_root="yeast_root", target_path="d/a.xls",
                               bytes=str(len(good)), md5=_md5(good), why="w", route="fetch from source: x")])
        FX.ROUTES = routes
        seen = []
        mk = tempfile.mkdtemp
        real, FX.os.replace = _exdev_replace()
        tf, FX.tempfile = FX.tempfile, types.SimpleNamespace(mkdtemp=lambda **kw: seen.append(mk(**kw)) or seen[-1])
        out = io.StringIO(); sys.stdout, so = out, sys.stdout
        try:
            failed = FX.fetch_excluded(E, {"yeast_root": root}, argparse.Namespace(source=True, with_optional=False), {"yeast"})
        finally:
            sys.stdout = so
            FX.os.replace = real
            FX.tempfile = tf
        assert failed == [] and "1 fetched" in out.getvalue(), out.getvalue()
        assert open(os.path.join(root, "d", "a.xls"), "rb").read() == good
        assert len(seen) == 1 and os.path.dirname(seen[0]) == root and os.path.basename(seen[0]).startswith(".fetch_src_")
        assert sorted(os.listdir(root)) == ["d"]                                # temp folder removed


def test_exit_code():
    with tempfile.TemporaryDirectory() as t:
        root, ds = os.path.join(t, "root"), os.path.join(t, "dataset")
        os.makedirs(ds)
        open(os.path.join(ds, "MANIFEST.tsv"), "w").write(
            "hf_path\tkind\tbytes\tmd5\tlicence\ttarget_root\ttarget_path\tcell\tgroup\n")
        open(os.path.join(ds, "EXCLUDED.tsv"), "w").write(
            "input\tcell\ttarget_root\ttarget_path\tbytes\tmd5\twhy\troute\n"
            f"i\tyeast\tyeast_root\td/a.xls\t3\t{_md5(b'abc')}\tw\tfetch from source: x\n"
            "m\tyeast\tyeast_root\td/m.xlsx\t3\tx\tw\tmanual\n")
        open(os.path.join(t, "site.yaml"), "w").write(f"data_root: {t}\nyeast_root: {root}\n")
        routes = os.path.join(t, "routes.tsv")
        hf = types.SimpleNamespace(hf_hub_download=lambda repo_id, f, **kw: os.path.join(ds, f))

        def run(rows):
            open(routes, "w").write("target_root\ttarget_path\tmethod\turl\tmember\tcommit\tsource\n" + "".join(
                f"yeast_root\t{p}\t{m}\t{u}\t{mem}\t\tsrc\n" for p, m, u, mem in rows))
            FX.ROUTES = routes
            saved = sys.modules.get("huggingface_hub"), sys.argv, os.environ.get("WHOLECELL_SITE"), sys.stdout
            sys.modules["huggingface_hub"] = hf
            sys.argv = ["fetch_inputs.py", "--cell", "yeast", "--excluded-only", "--source"]
            os.environ["WHOLECELL_SITE"] = os.path.join(t, "site.yaml")
            sys.stdout = out = io.StringIO()
            code = 0
            try:
                FX.main()
            except SystemExit as e:
                code = e.code
            finally:
                if saved[0] is None:
                    sys.modules.pop("huggingface_hub", None)
                else:
                    sys.modules["huggingface_hub"] = saved[0]
                sys.argv, sys.stdout = saved[1], saved[3]
                if saved[2] is None:
                    os.environ.pop("WHOLECELL_SITE", None)
                else:
                    os.environ["WHOLECELL_SITE"] = saved[2]
            return code, out.getvalue()

        manual = ("d/m.xlsx", "manual", "https://example.org/article", "mmc9.xlsx")
        code, txt = run([("d/a.xls", "url", f"file://{t}/no_such_file", ""), manual])
        assert code == 1 and "FAILED: 1 required input" in txt and "yeast_root/d/a.xls: download failed" in txt
        assert "no_such_file" in txt.split("FAILED")[1], txt
        assert "1 to download in a browser" in txt and "d/m.xlsx" not in txt.split("FAILED")[1], txt
        open(os.path.join(t, "b.xls"), "wb").write(b"abd")
        code, txt = run([("d/a.xls", "url", f"file://{t}/b.xls", ""), manual])   # md5 differs: kept as .download
        assert code == 1 and "md5 differs" in txt and os.path.exists(os.path.join(root, "d", "a.xls.download")), (code, txt)
        open(os.path.join(t, "a.xls"), "wb").write(b"abc")
        code, txt = run([("d/a.xls", "url", f"file://{t}/a.xls", ""), manual])   # only the browser file is missing
        assert code == 0 and "1 fetched" in txt and "FAILED" not in txt and "mmc9.xlsx" in txt, (code, txt)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn(); print(name, "OK", flush=True)
    print("source route tests OK")
