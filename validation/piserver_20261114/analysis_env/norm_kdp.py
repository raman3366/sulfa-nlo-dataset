"""kdp_models.json with the files-dict keys reduced to basenames and 'generated' dropped (for comparison)."""
import json, os, sys
d = json.load(open(sys.argv[1]))
d.pop("generated", None)
for m in d["models"].values():
    m["files"] = {os.path.basename(k): v for k, v in m["files"].items()}
json.dump(d, open(sys.argv[2], "w"), indent=1, sort_keys=True)
