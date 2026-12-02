"""Create a deterministic SHA-256 inventory of files tracked by Git. Run at repository root."""
import hashlib, pathlib, subprocess
root=pathlib.Path(subprocess.check_output(["git","rev-parse","--show-toplevel"],text=True).strip())
for name in sorted(subprocess.check_output(["git","ls-files","-z"],cwd=root).decode().split("\0")):
    if not name or name=="SHA256SUMS": continue
    p=root/name
    if not p.is_file(): raise SystemExit(f"Missing tracked file: {name}")
    print(hashlib.sha256(p.read_bytes()).hexdigest()+"  "+name)
