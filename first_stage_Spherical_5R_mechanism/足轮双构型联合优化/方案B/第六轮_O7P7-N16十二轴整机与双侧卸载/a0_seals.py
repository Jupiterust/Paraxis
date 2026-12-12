from pathlib import Path
import hashlib, json, sys, zipfile

base, output = map(Path, sys.argv[1:])
data = json.loads((output/"A0_传递依赖指纹预审.json").read_text(encoding="utf8"))
def sha(b):
    return hashlib.sha256(b).hexdigest().upper()

for row in data:
    if row["match"]:
        row["state"] = "manifest"
        continue
    path = Path(row["path"])
    level = path.parent
    while level != base and level.parent != base:
        level = level.parent
    archive = level.with_suffix(".zip")
    if archive.is_file():
        rel = path.relative_to(level).as_posix()
        with zipfile.ZipFile(archive) as z:
            for name in z.namelist():
                if name == rel or name.endswith("/"+rel):
                    got = sha(z.read(name))
                    row["versions"].append({"source": str(archive)+"::"+name,"digest":got})
                    row["match"] |= got == row["fingerprint"]
    row["state"] = "archive_same_bytes" if row["match"] else "unresolved"
    print(row["state"],path.name)
(output/"A0_传递依赖指纹.json").write_text(json.dumps(data,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
print("verified", sum(r["match"] for r in data), "of",len(data))
