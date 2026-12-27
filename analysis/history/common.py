"""Shared by the small calculations behind frontier.jsonl. Reads the design; holds no second copy of a design number."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
def design(): return json.loads((ROOT / "design/knee.json").read_text())
def spec(): return json.loads((ROOT / "design/spec.json").read_text())
def out(name, d):
    (pathlib.Path(__file__).parent / f"{name}.json").write_text(json.dumps(d, indent=1) + "\n")
    print(json.dumps(d, indent=1))
