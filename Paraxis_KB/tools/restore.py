"""Restore into a new sibling directory, never merge into a live project."""
import argparse
import hashlib
import json
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from datetime import datetime


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest().upper()


def restore(snapshot, scope):
    summary = json.loads((snapshot/"backup_summary.json").read_text("utf8"))
    if not summary.get("passed"):
        raise ValueError("incomplete snapshot")
    target = snapshot.parent / ("drill_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f"))
    target.mkdir()
    root = target/"Paraxis"
    report = {"snapshot":str(snapshot),"target":str(root),"scope":scope,"counts":{},"passed":False}

    def copy(record):
        src = (snapshot/record["destination_relative_path"]).resolve()
        dest = (root/record["source_relative_path"]).resolve()
        if not src.is_relative_to(layer_root) or not dest.is_relative_to(root.resolve()):
            raise ValueError(str(src))
        if digest(src) != record["source_sha256"] or record["source_sha256"] != record["destination_sha256"]:
            raise ValueError(str(src))
        dest.parent.mkdir(parents=True,exist_ok=True)
        if not dest.exists():
            shutil.copy2(src,dest)
        if dest.stat().st_size != record["bytes"] or digest(dest) != record["source_sha256"]:
            raise ValueError(str(dest))

    try:
        for name in ("A_KB","C_full_engineering" if scope=="full" else "B_key_research"):
            layer_root = (snapshot/name).resolve()
            manifest = layer_root/"backup_manifest.json"
            if summary.get("manifests") and digest(manifest)!=summary["manifests"][name]:
                raise ValueError(str(manifest))
            files = json.loads(manifest.read_text("utf8"))["files"]
            if len(files)!=summary["layers"][name] or len({x["source_relative_path"] for x in files})!=len(files):
                raise ValueError(name)
            with ThreadPoolExecutor(6) as pool:
                list(pool.map(copy,files))
            report["counts"][name] = len(files)
        report["passed"] = True
    except Exception as exc:
        report["error"] = repr(exc)
        raise
    finally:
        (target/"restore.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),"utf8")
        print(json.dumps(report,ensure_ascii=False))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("snapshot")
    parser.add_argument("--scope",choices=["full","key"],default="key")
    args = parser.parse_args()
    snapshot = Path(args.snapshot).resolve()
    if snapshot.parent != Path("D:/Paraxis_Backups").resolve():
        raise SystemExit("expected D:/Paraxis_Backups/<id>")
    restore(Path("\\\\?\\"+str(snapshot)),args.scope)
