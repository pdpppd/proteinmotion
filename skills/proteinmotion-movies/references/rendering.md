# GPU rendering and review

## Fast checks

`inspect` renders selected frames in one process without a window or video encoder. The command defaults to Preview even when a scene requests Cinematic. The PNG and JSON have the same stem. The JSON `frames[].box` is measured from the top left, with the right and bottom edges excluded. Use the reported boxes to locate each shot. Counts describe scene objects and cannot establish whether a label is readable.

For a motion check, `render --mode preview` normally fits within 640 × 640 at up to 15 fps. Explicit dimensions and frame rates override these CLI defaults. Python exports keep the scene dimensions and rate. For interactive orbit and scrubbing, install `"proteinmotion[preview]>=0.16.0"` and use `proteinmotion preview movie/film.py ProteinMovie`. Window camera changes are temporary.

To reuse GPU resources in Python, build the scene at the review size and keep the renderer open.

```python
from proteinmotion import RustRenderer

scene = ProteinMovie(width=640, height=360, fps=15).build()
with RustRenderer(scene.width, scene.height, mode="preview") as gpu:
    frames = [scene.render_frame(t, renderer=gpu) for t in (1, 5, 8)]
```

## Base and Cinematic

Use `--mode base --lighting soft --material medium --effects clean` for a shaded export. In Python, set `renderer = "base"` and `look = StudioLook(lighting="soft", material="medium", effects="clean")` on the scene class. Base defaults to 4× MSAA. Increasing `--supersampling` multiplies both dimensions and increases memory use quadratically. Check changing molecular surfaces in Base because Preview deforms a coarser mesh. The compatibility names `studio` and `trace` select Base and Cinematic respectively.

For depth of field, choose Cinematic and give the camera a focus target. This example uses the bundled 1UBQ selection. Place it inside `construct()` after adding and framing the protein `p`.

```python
from proteinmotion import FocusPull, TraceOptions

self.renderer = "cinematic"
self.trace = TraceOptions(samples=32, bounces=1, denoise=True)
helix = p.select(chain="A", residue_range=(23, 34), atoms="CA")
self.camera.set_focus(p, fstop=18)
self.play(FocusPull(self.camera, helix, fstop=5.6), run_time=2)
```

`FocusPull` moves the focus plane. `Focus` changes camera framing. The focus target follows motion by default. A lower f-stop increases blur. Use `self.camera.set_focus(None)` for a pinhole view. Text and callouts remain sharp. Check a moving foreground edge and a small ligand before committing to a long export.

```bash
proteinmotion still movie/film.py ProteinMovie --time 5 --mode cinematic --samples 16 -o movie/light.png
proteinmotion render movie/film.py ProteinMovie --mode cinematic --samples 64 --bounces 2 --width 1280 --height 720 --fps 30 -o movie/cinematic.mp4
```

Use these commands with a scene that sets focus if blur is intended. Cinematic uses `--samples` to control image noise. Increase samples for noisy silhouettes or translucent surfaces. `--bounces 0` keeps direct light and shadows. Verify a short motion sequence for flicker. The [rendering guide](https://pdpppd.github.io/proteinmotion/docs/rendering/) lists more lighting controls.

## GPU and encoder diagnostics

Run `proteinmotion doctor --check-encoders` in the rendering environment. On Apple silicon use native arm64 Python, Metal and VideoToolbox. On Linux and Windows with NVIDIA, check the Vulkan adapter and NVENC. For a headless job, use the GPU assigned to the job. Choose a reported adapter with `--gpu-backend Vulkan --gpu-adapter "TITAN RTX"` when appropriate. Identical names cannot distinguish cards. NVENC also depends on the CUDA devices visible to the job.

A missing Cinematic device means hardware ray queries are unavailable through that driver or adapter. Check Base and Preview separately. For an encoder error, try `--codec libx264` to retain the same GPU rendering with software H.264 encoding. Use `--codec h264_nvenc` or `--codec h264_videotoolbox` to require the corresponding hardware encoder.

For an existing Blender workflow, `--renderer eevee` uses a separate Blender 4.5+ installation. Select it with `--blender` or `PROTEINMOTION_BLENDER`. EEVEE approximates opacity groups as composited layers. Inspect overlapping fades. See the [EEVEE guide](https://pdpppd.github.io/proteinmotion/docs/eevee/).
