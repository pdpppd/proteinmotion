"""Render a headless sequence of timestamped frames for human or agent review."""

import json
import math
from importlib.resources import files
from pathlib import Path
from time import perf_counter

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .annotations import Annotation


def storyboard(scene, output, times=None, columns=3, renderer="preview", look=None):
    """Write a PNG contact sheet and matching JSON manifest with pixel locations."""
    output = Path(output)
    if output.suffix.lower() != ".png":
        raise ValueError("Use a .png output for inspect")
    if columns < 1:
        raise ValueError("Columns must be positive")
    start = perf_counter()
    scene.build()
    if times is None:
        times = [0.0] if not scene.duration else [scene.duration * (i + 0.5) / 6 for i in range(6)]
    if not times or any(not math.isfinite(t) or not 0 <= t <= scene.duration for t in times):
        raise ValueError(f"Use times between 0 and {scene.duration:g} seconds")
    columns = min(columns, len(times))
    rows = math.ceil(len(times) / columns)
    w, h = scene.width, scene.height
    bar, gap = 32, 4
    size = (columns * (w + gap) - gap, rows * (h + bar + gap) - gap)
    sheet = Image.new("RGB", size, "#131e2c")
    draw = ImageDraw.Draw(sheet)
    font = ImageFont.truetype(str(files("proteinmotion").joinpath("fonts/SourceSans3-Semibold.otf")), 17)
    backend, look, _ = scene._render_settings(renderer, look, None)
    trace = scene._trace_options(backend, None)
    frames = []
    with scene._gpu_renderer(backend, look, trace, "rgba") as gpu:
        for i, t in enumerate(times):
            objects = scene.seek(t)
            gpu.set_time(t)
            pixels = gpu.render(objects, scene.camera, scene.background)
            x = i % columns * (w + gap)
            y = i // columns * (h + bar + gap)
            sheet.paste(Image.fromarray(pixels), (x, y))
            draw.text((x + 10, y + h + 5), f"{t:06.3f} s", font=font, fill="#b7e9e6")
            annotations = sum(isinstance(obj, Annotation) for obj in objects)
            frames.append(
                dict(
                    time=t,
                    box=[x, y, x + w, y + h],
                    geometry=len(objects) - annotations,
                    annotations=annotations,
                    cutaway=bool(scene.camera.cutaway_geometry() is not None),
                    uniform=bool(np.all(pixels == pixels[0, 0])),
                )
            )
        mode = gpu.adapter_info.get("renderer", backend)
    output.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(output, compress_level=1)
    report = dict(
        scene=type(scene).__name__,
        mode=mode,
        duration=scene.duration,
        width=w,
        height=h,
        image=str(output),
        frames=frames,
        seconds=round(perf_counter() - start, 4),
    )
    output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    return report
