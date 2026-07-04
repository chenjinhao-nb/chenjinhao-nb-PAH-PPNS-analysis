from pathlib import Path
import csv
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
bad_suffixes = {".rds", ".rda", ".rdata", ".h5ad", ".h5", ".loom", ".mtx", ".gz", ".zip", ".rar", ".7z"}
bad_dirs = {"results", "data", "external_tools", "tools", "__pycache__"}
problems = []

git = shutil.which("git")
if git is None:
    raise SystemExit("git executable was not found on PATH; cannot compare tracked files with manifest.")

tracked = subprocess.check_output([git, "ls-files"], cwd=ROOT, text=True).splitlines()
tracked_set = {p.replace("\\", "/") for p in tracked}

for rel_text in tracked:
    path = ROOT / rel_text
    rel = path.relative_to(ROOT)
    parts = set(rel.parts)
    if parts & bad_dirs and path.name != ".gitkeep":
        problems.append(f"tracked-risk-dir-file\t{rel.as_posix()}")
    if path.suffix.lower() in bad_suffixes:
        problems.append(f"large-or-archive-suffix\t{rel.as_posix()}")
    if path.stat().st_size > 5_000_000:
        problems.append(f"file-over-5MB\t{rel.as_posix()}\t{path.stat().st_size}")

manifest = ROOT / "metadata" / "code_manifest.tsv"
if manifest.exists():
    with manifest.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    manifest_paths = {row.get("relative_path", "").replace("\\", "/") for row in rows if row.get("relative_path")}
    missing_from_git = sorted(manifest_paths - tracked_set)
    missing_from_manifest = sorted(tracked_set - manifest_paths)
    for path in missing_from_git:
        problems.append(f"manifest-points-to-untracked-file\t{path}")
    for path in missing_from_manifest:
        problems.append(f"tracked-file-missing-from-manifest\t{path}")
else:
    problems.append("missing-manifest\tmetadata/code_manifest.tsv")

if problems:
    print("Potential GitHub release problems:")
    print("\n".join(problems))
    raise SystemExit(1)
print("Integrity check passed: tracked files, manifest, and large-file exclusions look consistent.")
