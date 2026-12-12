"""Time warm RGBA reads of the same heme close-up, including scene evaluation.

Run from a checkout with a ray-query GPU. --eevee also runs the existing
Blender integration. Renderers use different lighting and sampling techniques.
"""

import argparse
import json
import statistics
import time
from pathlib import Path

import numpy as np
from PIL import Image

from proteinmotion import EEVEEOptions, RustRenderer
from proteinmotion.cli import load_scene
from proteinmotion.eevee import EEVEE
from proteinmotion.renderer import Renderer
from proteinmotion.studio import StudioRenderer


def benchmark(output, width, height, count, eevee):
    path = Path(__file__).resolve().parents[1] / "examples" / "trace_heme.py"
    scene = load_scene(path, width=width, height=height).build()
    cases = [
        ("native", Renderer, dict(supersampling=scene._supersampling())),
        ("studio-legacy", StudioRenderer, dict(supersampling=scene._supersampling())),
        ("studio-1x", StudioRenderer, dict(supersampling=1)),
        ("preview", RustRenderer, dict(mode="preview")),
        ("base", RustRenderer, dict(mode="base")),
        ("cinematic", RustRenderer, dict(mode="cinematic", options=scene.trace)),
    ]
    if eevee:
        cases.append(("eevee", EEVEE, dict(options=EEVEEOptions(samples=32, supersampling=1))))
    output.mkdir(parents=True, exist_ok=True)
    report = dict(width=width, height=height, frames=count, scene=path.name, results={})
    for label, cls, kwargs in cases:
        with cls(width, height, **kwargs) as renderer:
            scene.render_frame(3.9, renderer=renderer)
            durations = []
            for t in np.linspace(4, 6, count):
                start = time.perf_counter()
                pixels = scene.render_frame(float(t), renderer=renderer)
                durations.append(time.perf_counter() - start)
                if pixels[:, :, :3].std() < 5:
                    raise RuntimeError(f"Blank frame with {label} at {t}")
            Image.fromarray(pixels).save(output / f"{label}.png")
            report["results"][label] = dict(
                device=renderer.adapter_info,
                options=str(kwargs),
                mean_ms=1000 * statistics.mean(durations),
                median_ms=1000 * statistics.median(durations),
                fps=count / sum(durations),
            )
            print(label, report["results"][label], flush=True)
            (output / "timings.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("work/trace-benchmark"))
    parser.add_argument("--width", type=int, default=960)
    parser.add_argument("--height", type=int, default=540)
    parser.add_argument("--frames", type=int, default=12)
    parser.add_argument("--eevee", action="store_true")
    args = parser.parse_args()
    if args.frames < 2:
        parser.error("--frames must be at least 2")
    benchmark(args.output, args.width, args.height, args.frames, args.eevee)
