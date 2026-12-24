"""Check the internal SHA-256 manifests once extracted. Uses the Python standard library only."""
import hashlib,sys
from pathlib import Path
def main():
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    base=Path(__file__).resolve().parents[1]
    stamps=sorted(base.glob('*-SHA256.txt'))
    if not stamps:raise FileNotFoundError('No extracted manifests. Run this check from an extracted package.')
    for m in stamps:
        rows=m.read_text(encoding='utf8').splitlines()
        for line in rows:
            src=(base.parent/line[66:]).resolve()
            assert src.is_relative_to(base.parent) and src.is_file(),src
            with src.open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==line[:64],src
        print(m.name,len(rows),'hashes verified')
if __name__=='__main__':main()
