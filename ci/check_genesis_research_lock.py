"""Verify the frozen GENESIS research files. Additions are permitted."""
import argparse, hashlib, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def blob_sha(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\x00" + data).hexdigest()
def check(root, manifest):
    errors = []
    for name, expected in manifest["files"].items():
        path = root / name
        if not path.is_file() or path.is_symlink():
            errors.append(f"Missing or replaced: {name}")
        elif blob_sha(path.read_bytes()) != expected:
            errors.append(f"Modified: {name}")
    return errors
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=ROOT / "research/recovered-20261209/RESEARCH-LOCK.json")
    args = ap.parse_args()
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    errors = check(ROOT, manifest)
    for error in errors:
        print(error)
    print(f"GENESIS lock: {len(manifest['files'])} files, {len(errors)} violations")
    raise SystemExit(bool(errors))
if __name__ == "__main__":
    main()
