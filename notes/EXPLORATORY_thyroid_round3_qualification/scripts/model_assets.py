"""Fetch or check pinned metadata. Never fetch weight shards or initiate inference."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
REV = "6212145e0131d3744171739ea5232afc6aaa7c76"
BASE = "https://huggingface.co/google/cellgemma-e4b/resolve/" + REV + "/"
DEFAULT = ["config.json", "generation_config.json", "tokenizer_config.json",
           "model.safetensors.index.json", "decoders/tahoe/mean_delta_global.json"]
ALLOWED = DEFAULT + ["tokenizer.json"]

def verify(name, files, raw):
    spec = files[name]
    if len(raw) != spec["size"]:
        raise ValueError("Wrong byte count for " + name)
    sha = hashlib.sha256(raw).hexdigest()
    if "lfs" in spec:
        matches = spec["lfs"]["sha256"] == sha
    else:
        header = b"blob " + str(len(raw)).encode() + b"\x00"
        matches = hashlib.sha1(header + raw).hexdigest() == spec["blobId"]
    if not matches:
        raise ValueError("Hash mismatch for " + name)
    obj = json.loads(raw)
    if name == "model.safetensors.index.json":
        indexed = set(obj["weight_map"].values())
        if indexed != {n for n in files if n.endswith(".safetensors")} or len(indexed) != 3:
            raise ValueError("Weight index mismatch")
        print("Index only. Three unverified weight files total",sum(files[n]["size"] for n in indexed),"bytes")
    if name == "generation_config.json" and (obj["top_k"], obj["top_p"]) != (64, 0.95):
        raise ValueError("Sampling configuration changed")
    if name == "decoders/tahoe/mean_delta_global.json" and sha != "a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407":
        raise ValueError("Tahoe delta mismatch")
    return sha

def main():
    p = argparse.ArgumentParser()
    p.add_argument("names", nargs="*")
    p.add_argument("--download", action="store_true", help="Retrieve and verify selected small files")
    p.add_argument("--cache", type=Path, default=ROOT / "work")
    args = p.parse_args()
    info = json.loads((ROOT / "evidence/model_manifest.json").read_text())
    if info["sha"] != REV:
        raise ValueError("Unexpected revision")
    files = {i["rfilename"]:i for i in info["files"]}
    for name in args.names or DEFAULT:
        if name not in ALLOWED or not 0 < files[name]["size"] <= 45_000_000:
            raise ValueError("Outside metadata check")
        target = args.cache / name
        try:
            if args.download:
                with urlopen(BASE + name, timeout=30) as response:
                    raw = response.read(files[name]["size"]+1)
            else:
                raw = target.read_bytes()
        except (URLError, OSError) as exc:
            raise SystemExit(f"{name} unavailable ({getattr(exc, 'reason', type(exc).__name__)})") from None
        digest = verify(name, files, raw)
        if args.download:
            target.parent.mkdir(exist_ok=True, parents=True)
            if target.exists() and target.read_bytes() != raw:
                raise FileExistsError("Refusing to overwrite differing metadata")
            if not target.exists():
                target.write_bytes(raw)
        print(name, len(raw), digest)

if __name__ == "__main__":
    main()
