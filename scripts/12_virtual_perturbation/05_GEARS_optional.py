from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "results" / "logs" / "GEARS_optional_log.txt"
LOG.parent.mkdir(parents=True, exist_ok=True)

lines = [
    "GEARS optional module",
    f"Python executable: {sys.executable}",
    "This template does not block the main R pipeline.",
]

try:
    import anndata  # noqa: F401
    import scanpy  # noqa: F401
    lines.append("scanpy/anndata available: TRUE")
except Exception as exc:
    lines.append(f"WARNING: scanpy/anndata unavailable: {exc}")

try:
    import gears  # type: ignore  # noqa: F401
    lines.append("gears available: TRUE")
except Exception as exc:
    lines.append(f"WARNING: gears unavailable or no trained perturbation model: {exc}")

lines.append("Interpretation: GEARS output would be computational perturbation evidence only, not real knockout validation.")
LOG.write_text("\n".join(lines), encoding="utf-8")
print(f"Wrote {LOG}")
