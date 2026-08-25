"""Merge the per-job manifests written by parallel scripts/run_scan.py runs."""
import glob, json, os, sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def main(pattern, out):
    merged = {}
    for path in sorted(glob.glob(pattern)):
        with open(path) as fh:
            merged.update(json.load(fh))
    with open(out, "w") as fh:
        json.dump(merged, fh, indent=2, sort_keys=True)
    print(f"merged {len(merged)} mass points into {out}")

if __name__ == "__main__":
    pattern = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "data/sim/scan_part_*.json")
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(REPO, "data/sim/scan_manifest_dirac.json")
    main(pattern, out)
