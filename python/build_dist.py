"""Build PEP 427 wheel (.whl) and sdist (.tar.gz) for ardlflex into ardlflex/dist/ and verify install."""
import base64
import hashlib
import os
import subprocess
import tarfile
import tempfile
import zipfile

SRC = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex-python"
DIST = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\dist"
os.makedirs(DIST, exist_ok=True)

whl_path = os.path.join(DIST, "ardlflex-1.0.0-py3-none-any.whl")
dist_info = "ardlflex-1.0.0.dist-info"
readme = open(os.path.join(SRC, "README.md"), encoding="utf-8").read()

metadata = (
    "Metadata-Version: 2.1\n"
    "Name: ardlflex\n"
    "Version: 1.0.0\n"
    "Summary: Flexible Unified Time-Series, Panel, Nonlinear, IV, and Spatial ARDL Package\n"
    "Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D.\n"
    "Author-email: asumadusarkodiesamuel@yahoo.com\n"
    "Home-page: https://ardlflex.vercel.app\n"
    "License: MIT\n"
    "Requires-Python: >=3.9\n"
    "Requires-Dist: numpy>=1.21\n"
    "Requires-Dist: scipy>=1.8\n"
    "Requires-Dist: pandas>=1.4\n"
    "Requires-Dist: matplotlib>=3.5\n"
    "Description-Content-Type: text/markdown\n\n"
    + readme
)

wheel_meta = (
    "Wheel-Version: 1.0\n"
    "Generator: ardlflex-builder (1.0.0)\n"
    "Root-Is-Purelib: true\n"
    "Tag: py3-none-any\n"
)

records = []


def add_bytes(zf: zipfile.ZipFile, arcname: str, data: bytes) -> None:
    zf.writestr(arcname, data)
    h = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode("ascii")
    records.append(f"{arcname},sha256={h},{len(data)}")


with zipfile.ZipFile(whl_path, "w", zipfile.ZIP_DEFLATED) as zf:
    pkg_dir = os.path.join(SRC, "ardlflex")
    for fn in sorted(os.listdir(pkg_dir)):
        if fn.endswith(".py"):
            add_bytes(zf, f"ardlflex/{fn}", open(os.path.join(pkg_dir, fn), "rb").read())
    add_bytes(zf, f"{dist_info}/METADATA", metadata.encode("utf-8"))
    add_bytes(zf, f"{dist_info}/WHEEL", wheel_meta.encode("utf-8"))
    add_bytes(zf, f"{dist_info}/top_level.txt", b"ardlflex\n")
    records.append(f"{dist_info}/RECORD,,")
    zf.writestr(f"{dist_info}/RECORD", ("\n".join(records) + "\n").encode("utf-8"))

sdist_path = os.path.join(DIST, "ardlflex-1.0.0.tar.gz")
with tarfile.open(sdist_path, "w:gz") as tf:
    for root, dirs, files in os.walk(SRC):
        dirs[:] = [d for d in dirs if d not in ("__pycache__", ".git", "dist", "build")]
        for fn in sorted(files):
            if fn.endswith((".py", ".toml", ".md")) and fn != "build_dist.py":
                full = os.path.join(root, fn)
                rel = os.path.relpath(full, SRC).replace("\\", "/")
                tf.add(full, arcname=f"ardlflex-1.0.0/{rel}")

with tempfile.TemporaryDirectory() as td:
    r = subprocess.run(["python", "-m", "pip", "install", "--no-deps", "--target", td, whl_path], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    code = f'import sys; sys.path.insert(0, r"{td}"); import ardlflex as af; print("PY_WHL_INSTALL_OK", af.__version__, hasattr(af, "plot_rcp"), hasattr(af, "flex_causality"))'
    r2 = subprocess.run(["python", "-c", code], capture_output=True, text=True)
    assert r2.returncode == 0, r2.stderr
    print(r2.stdout.strip())

print("DIST_FILES:", [(f, os.path.getsize(os.path.join(DIST, f))) for f in sorted(os.listdir(DIST))])
