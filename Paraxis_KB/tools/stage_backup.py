"""Archive one committed Paraxis milestone on D:. No git add, commit, push or research."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from uuid import uuid4

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path("D:/Paraxis_Backups")
REPOS = {"Paraxis": ".", "plan": "plan", "example": "plan/example1/RM2024_Reborn_LegWheel_Chassis"}


def git(*args, at=ROOT):
    return subprocess.check_output(["git", "-C", str(at), *args]).decode("utf8").strip()


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest().upper()


def require(condition, msg):
    if not condition:
        raise RuntimeError(msg)


def clean(head):
    require(git("rev-parse", "HEAD") == head, "HEAD changed")
    require(not git("status", "--porcelain", "-uall"), "pending changes, preserve and review scope")


def archive(label, check_remote):
    require(ROOT == Path("E:/Paraxis"), "only the live project")
    require(Path(git("rev-parse", "--show-toplevel")) == ROOT, "wrong git root")
    require(git("branch", "--show-current") == "main", "expected main")
    head = git("rev-parse", "HEAD")
    clean(head)
    disks = json.loads(subprocess.check_output([
        "powershell", "-NoProfile", "-Command",
        "Get-Partition -DriveLetter D,E | Select-Object DiskNumber,DriveLetter | ConvertTo-Json"
    ]))
    require(len({d["DiskNumber"] for d in disks}) == 2, "check disk independence")
    stamp = datetime.now().astimezone().strftime("%Y%m%dT%H%M%S%z")
    out = TARGET / f"git_{stamp}_{head[:12]}_{uuid4().hex[:6]}"
    out.mkdir()
    print(out, flush=True)
    result = dict(label=label, head=head, time=stamp, disks=disks, bundles={}, remote="unchecked")
    (out / "started.json").write_text(json.dumps(result, ensure_ascii=False), "utf8")
    try:
        for key, rel in REPOS.items():
            repo = ROOT / rel
            if key != "Paraxis" and not (repo / ".git").exists():
                result["bundles"][key] = {"status": "nested history absent"}
                continue
            target = out / (key + ".bundle")
            oid = git("rev-parse", "HEAD", at=repo)
            git("-c", "pack.threads=4", "bundle", "create", str(target), "--all", at=repo)
            git("bundle", "verify", str(target), at=repo)
            require(git("bundle", "list-heads", str(target), "HEAD", at=repo).split()[0] == oid,
                    "bundle HEAD mismatch")
            result["bundles"][key] = dict(path=rel, head=oid, bytes=target.stat().st_size,
                                           sha256=digest(target), verified=True)
            print("verified", target.name, flush=True)
        clean(head)
        with (out / "backup.log").open("x", encoding="utf8") as log:
            proc = subprocess.run([sys.executable, "-B", "-X", "utf8", str(ROOT/"Paraxis_KB/tools/backup.py")],
                                  cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
        require(proc.returncode == 0, "file backup failed, see backup.log")
        snapshot = Path((out/"backup.log").read_text("utf8").splitlines()[0])
        report = snapshot / "backup_summary.json"
        data = json.loads(report.read_text("utf8"))
        require(data["passed"] and data["restore_test"]["passed"], "file restore failed")
        for layer, identity in data["manifests"].items():
            require(digest(snapshot/layer/"backup_manifest.json") == identity, "manifest mismatch")
        result["snapshot"] = dict(path=str(snapshot), summary_sha256=digest(report), layers=data["layers"],
                                  restore_passed=True)
        clean(head)
        result["local_backup_passed"] = True
        if check_remote:
            require(git("remote", "get-url", "origin") == "https://github.com/Jupiterust/Paraxis.git",
                    "unexpected remote")
            remote = git("ls-remote", "--exit-code", "origin", "refs/heads/main").split()[0]
            result["remote"] = remote
            require(remote == head, "remote HEAD differs")
        result["passed"] = True
    except BaseException as exc:
        result.update(passed=False, error=str(exc))
        raise
    finally:
        tmp = out / "receipt.json.writing"
        tmp.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf8")
        tmp.replace(out / "receipt.json")
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("label")
    parser.add_argument("--check-remote", action="store_true", help="read origin/main after backup")
    args = parser.parse_args()
    archive(args.label, args.check_remote)
