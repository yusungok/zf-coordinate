"""Download the two authors' data tables only, recording commits and hashes."""
import argparse
import hashlib
import subprocess
import json
import os
import sys
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
REPOS = {"griffiths": "Ryan-Rhys/The-Photoswitch-Dataset",
         "byadi": "icredd-cheminfo/Photoswitches"}


def get(url):
    req = Request(url, headers={"User-Agent": "azo-cloud-data-audit/1"})
    with urlopen(req, timeout=30) as response:
        return response.read()


def fetch(key):
    repo = REPOS[key]
    api = "https://api.github.com/repos/" + repo
    branch = json.loads(get(api))["default_branch"]
    commit = json.loads(get(api + "/commits/" + quote(branch, safe="")))["sha"]
    tree = json.loads(get(api + "/git/trees/" + commit + "?recursive=1"))
    files = [e["path"] for e in tree["tree"] if e["type"] == "blob"]
    if key == "griffiths":
        paths = [p for p in files if p.lower() == "dataset/photoswitches.csv"]
    else:
        paths = [p for p in files if Path(p).suffix.lower() in (".xls", ".xlsx")
                 and "photoswitch" in Path(p).stem.lower() and "data" in Path(p).stem.lower()]
    if len(paths) != 1:
        raise ValueError(f"Expected one source table in {repo}, found {paths}")
    path = paths[0]
    url = f"https://raw.githubusercontent.com/{repo}/{commit}/{quote(path)}"
    raw = get(url)
    if not raw or raw.startswith(b"version https://git-lfs"):
        raise ValueError("Missing data bytes or Git LFS pointer")
    folder = ROOT / "data" / "raw" / key / commit
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / Path(path).name
    for dest, content in [(target, raw), (folder / "source.json", json.dumps(
            dict(repo=repo, commit=commit, source_url=url, bytes=len(raw),
                 sha256=hashlib.sha256(raw).hexdigest()), indent=2).encode())]:
        import tempfile
        with tempfile.NamedTemporaryFile(dir=folder, delete=False) as tmp:
            tmp.write(content)
        os.replace(tmp.name, dest)
    print(target)


def write_atomic(folder, dest, content):
    import tempfile
    with tempfile.NamedTemporaryFile(dir=folder, delete=False) as tmp:
        tmp.write(content)
    os.replace(tmp.name, dest)


def from_clone(key, clone, commit, path, note=""):
    """Copy one blob out of a local git clone at an exact commit (used when the GitHub API is blocked)."""
    run = lambda *a: subprocess.run(["git", "-C", str(clone), *a], check=True, capture_output=True).stdout
    commit = run("rev-parse", commit + "^{commit}").decode().strip()
    remote = run("config", "--get", "remote.origin.url").decode().strip()
    if REPOS[key].lower() not in remote.lower():
        raise ValueError(f"{clone} is {remote}, not {REPOS[key]}")
    raw = run("show", f"{commit}:{path}")
    if not raw or raw.startswith(b"version https://git-lfs"):
        raise ValueError("Missing data bytes or Git LFS pointer")
    folder = ROOT / "data" / "raw" / key / commit
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / Path(path).name
    write_atomic(folder, target, raw)
    meta_path = folder / "source.json"
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else dict(
        repo=REPOS[key], commit=commit,
        commit_date=run("show", "-s", "--format=%cI", commit).decode().strip(),
        method="git clone (anonymous) + git show; GitHub API blocked in this environment", files=[])
    meta["files"] = [f for f in meta["files"] if f["path"] != path] + [dict(
        path=path, source_url=f"https://raw.githubusercontent.com/{REPOS[key]}/{commit}/{quote(path)}",
        bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), note=note)]
    write_atomic(folder, meta_path, json.dumps(meta, indent=2).encode())
    print(target)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=[*REPOS, "all"], default="all", nargs="?")
    parser.add_argument("--clone", type=Path, help="local clone to read instead of the GitHub API")
    parser.add_argument("--commit", default="HEAD")
    parser.add_argument("--path", action="append", help="repository path of a table (repeatable)")
    parser.add_argument("--note", default="")
    ns = parser.parse_args()
    if ns.clone:
        if ns.source == "all" or not ns.path:
            parser.error("--clone needs one source and at least one --path")
        for p in ns.path:
            from_clone(ns.source, ns.clone, ns.commit, p, ns.note)
        sys.exit(0)
    key = ns.source
    failed = False
    for source in REPOS if key == "all" else [key]:
        try:
            fetch(source)
        except (OSError, ValueError, KeyError) as error:
            failed = True
            print(f"{source}: {error}. Manual source links are in README.md.", file=sys.stderr)
    sys.exit(int(failed))
