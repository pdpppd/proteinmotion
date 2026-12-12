"""Build the Rust extension for an editable checkout or a platform wheel."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODULE = "_trace.pyd" if sys.platform == "win32" else "_trace.abi3.so"


def build_extension(editable=False):
    crate = ROOT / "rust"
    target = crate / "target"
    subprocess.run(
        ["cargo", "build", "--locked", "--release", "--features", "extension", "--target-dir", str(target)],
        cwd=crate,
        check=True,
        env={**os.environ, "PYO3_PYTHON": sys.executable},
    )
    library = {"win32": "_trace.dll", "darwin": "lib_trace.dylib"}.get(sys.platform, "lib_trace.so")
    artifact = target / "release" / library
    if editable:
        destination = ROOT / "src" / "proteinmotion" / MODULE
        # Replace atomically, since an active interpreter may have the old image mapped.
        temporary = destination.with_suffix(".tmp")
        shutil.copy2(artifact, temporary)
        temporary.replace(destination)
    return artifact


if __name__ == "__main__":
    build_extension(editable=True)
