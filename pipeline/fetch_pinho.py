"""Fetch Ricardo Pinho's ROMAN-1083E catalog (Hugging Face dataset rpinho1/roman-1083-ecl-moving-objects, CC BY 4.0)
into $RMA_WORK/pinho/ and check the files are the versions this analysis used.
Usage: fetch_pinho.py [--from-dir DIR]   (--from-dir copies local files instead of downloading)"""
import sys, os, shutil, hashlib; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import PINHO
import requests
URL = "https://huggingface.co/datasets/rpinho1/roman-1083-ecl-moving-objects/resolve/main/"
SHA256 = {"data.parquet": "0e83969985ed0433b7dca58e63901b49b91aa62e1d9c328e65127760973a3be6",
          "epoch_detections.parquet": "3be963169d0e92bf466d0f844c3c35acfc1ac0eb12dbb503c76f55b4cc661c17",
          "README.md": "4b7dddd3724a49e0bccc3cdd8e5e2f0f3f530f9625d60054d6ea2aabdf7f2229"}
os.makedirs(PINHO, exist_ok=True)
src = sys.argv[sys.argv.index("--from-dir") + 1] if "--from-dir" in sys.argv else None
bad = []
for f, h in SHA256.items():
    out = os.path.join(PINHO, f)
    if src:
        shutil.copy(os.path.join(src, f), out)
    elif not os.path.exists(out):
        r = requests.get(URL + f, timeout=120, headers={"User-Agent": "roman-1083-movers (research script)"}); r.raise_for_status()
        open(out, "wb").write(r.content)
    got = hashlib.sha256(open(out, "rb").read()).hexdigest()
    print(f, "OK" if got == h else f"DIFFERENT from the version used here (sha256 {got})")
    if got != h: bad.append(f)
if bad:
    print("Warning: Pinho's dataset has been updated since 2026-12-10; comparison numbers may differ.")
