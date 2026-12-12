"""Bundle the stable-ABI Rust extension alongside Hatch's Python and skill resources."""

import platform
import runpy
import sys
import sysconfig
from pathlib import Path

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class TraceBuild(BuildHookInterface):
    def initialize(self, version, build_data):
        script = runpy.run_path(str(Path(self.root) / "scripts" / "build_trace.py"))
        library = script["build_extension"](editable=version == "editable")
        if version == "editable":
            return
        system = sysconfig.get_platform().replace("-", "_").replace(".", "_")
        if sys.platform == "darwin":
            # Rust's arm64 deployment target starts at 11.0. Keep x86_64 separate.
            system = f"macosx_11_0_{platform.machine()}"
        build_data["tag"] = f"cp311-abi3-{system}"
        build_data["pure_python"] = False
        build_data["force_include"][str(library)] = f"proteinmotion/{script['MODULE']}"
