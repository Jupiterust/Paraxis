from pathlib import Path
import hashlib
base=Path(__file__).resolve().parent
lines=(base/'release.sha256').read_text(encoding='utf-8').splitlines()
for line in lines:
    h,n=line.split('  ',1)
    p=(base.parent/n).resolve()
    if not p.is_relative_to(base.parent) or hashlib.sha256(p.read_bytes()).hexdigest()!=h:
        raise ValueError(n)
print('Release hashes OK',len(lines))
