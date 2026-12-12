"""Check a portable F1 directory using only the Python standard library."""
import hashlib
import json
from pathlib import Path


def verify(root):
    root = root.resolve()
    data = json.loads((root/"manifest.json").read_text("utf8"))
    errors = list(data["missing_dependencies"])
    seen = set()
    for row in data["files"]:
        name = row["package_relative_path"]
        p = (root/name).resolve()
        if (not p.is_relative_to(root/"sources") or name != "sources/"+row["source_relative_path"]
                or name in seen or not p.is_file()):
            errors.append("missing/duplicate/path: "+name)
            continue
        seen.add(name)
        if (p.stat().st_size != row["bytes"] or hashlib.sha256(p.read_bytes()).hexdigest().upper()
                != row["source_sha256"] or row["source_sha256"] != row["package_sha256"]):
            errors.append("identity: "+name)
    if not seen or len(seen)!=data["included_count"] or data["snapshot"] not in seen:
        errors.append("inventory")
    return dict(package=str(root),files=len(seen),errors=errors,passed=not errors)


if __name__=="__main__":
    result=verify(Path(__file__).resolve().parents[3])
    print(json.dumps(result,ensure_ascii=False))
    raise SystemExit(int(not result["passed"]))
