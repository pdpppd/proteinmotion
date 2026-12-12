"""Public mode selection, fast headless inspection and real raster regressions."""

import json
import sys
from pathlib import Path

import av
import numpy as np
import pytest
from PIL import Image

from proteinmotion import NucleicAcid, ProteinScene, Reveal, Rotate, RustRenderer, StudioLook, Text, cli
from proteinmotion.camera import Camera
from proteinmotion.inspect_movie import storyboard
from proteinmotion.preview import preview_size

DATA = Path(__file__).parents[1] / "examples" / "data"


@pytest.mark.parametrize(
    "size,expected",
    [
        ((1920, 1080), (640, 360)),
        ((1080, 1920), (360, 640)),
        ((320, 240), (320, 240)),
        ((100, 100), (100, 100)),
    ],
)
def test_preview_size(size, expected):
    assert preview_size(*size) == expected


@pytest.mark.parametrize("mode", ["preview", "base", "cinematic"])
def test_cli_modes(tmp_path, monkeypatch, mode):
    path = tmp_path / "movie.py"
    path.write_text(
        "from proteinmotion import ProteinScene\nclass Movie(ProteinScene):\n    renderer='cinematic'\n"
    )
    calls = []

    def capture(scene, output, **kwargs):
        calls.append((scene.width, scene.height, scene.fps, kwargs["renderer"]))

    monkeypatch.setattr(ProteinScene, "render", capture)
    args = ["proteinmotion", "render", str(path), "-o", "out.mp4", "--mode", mode]
    monkeypatch.setattr(sys, "argv", args)
    cli.main()
    assert calls == [(640, 360, 15, mode) if mode == "preview" else (1920, 1080, 30, mode)]
    args.extend(["--width", "800", "--height", "600", "--fps", "24"])
    cli.main()
    assert calls[-1] == (800, 600, 24, mode)


def test_bad_settings_fail_early(tmp_path):
    for settings in [
        dict(mode="film"),
        dict(mode="base", msaa=3),
        dict(mode="preview", supersampling=2),
        dict(mode="cinematic", look=StudioLook()),
    ]:
        with pytest.raises(ValueError):
            RustRenderer(**settings)
    for t in ([-1], [0.5], [np.nan], []):
        with pytest.raises(ValueError, match="times"):
            storyboard(ProteinScene(), tmp_path / "x.png", t)
    assert not list(tmp_path.iterdir())


@pytest.mark.gpu
@pytest.mark.parametrize("mode", ["preview", "base"])
def test_reuse_seek_and_uploads(protein, mode):
    s = ProteinScene(width=301, height=201)
    s.add(protein, Text("Orbit", font_size=50))
    s.camera.frame(protein, aspect=301 / 201)
    s.play(Rotate(protein, angle=1), run_time=1)
    with RustRenderer(s.width, s.height, mode=mode) as r:
        a = s.render_frame(0, renderer=r)
        uploaded = r._assets[protein].gpu.uploads
        b = s.render_frame(0.7, renderer=r)
        assert a.shape == (201, 301, 4)
        assert a[:, :, :3].std() > 5 and np.any(a != b)
        assert r._assets[protein].gpu.uploads == uploaded
        np.testing.assert_array_equal(s.render_frame(0, renderer=r), a)
        protein.set_opacity(0.4)
        faded = r.render([protein], s.camera, s.background)
        assert np.any(faded != a)
        protein.set_opacity(0)
        np.testing.assert_array_equal(
            r.render([protein], s.camera, s.background), r.render([], s.camera, s.background)
        )
        assert r._engine.mesh_builds == 0
    with pytest.raises(RuntimeError, match="closed"):
        r.render([], s.camera, s.background)


@pytest.mark.gpu
@pytest.mark.parametrize("mode,style", [("preview", "molecular"), ("base", "molecular"), ("base", "density")])
def test_animated_surface_and_cutaway(protein, mode, style):
    p = protein.surface(update="deform")
    region = p.select(residues=24)
    s = ProteinScene(width=240, height=160).add(p)
    s.camera.focus(region, margin=3, aspect=1.5, follow=False)
    s.play(Reveal(s.camera, region, shape="tunnel"), run_time=1)
    with RustRenderer(240, 160, mode=mode, look=StudioLook(surface_mode=style)) as r:
        a = s.render_frame(0, renderer=r)
        uploaded = r._assets[p].gpu.uploads
        b = s.render_frame(1, renderer=r)
        assert np.abs(a.astype(int) - b).sum() > 10000
        assert r._assets[p].gpu.uploads == uploaded
        np.testing.assert_array_equal(a, s.render_frame(0, renderer=r))


@pytest.mark.gpu
@pytest.mark.parametrize("mode", ["preview", "base"])
def test_nucleotides_and_queue(mode, tmp_path):
    p = NucleicAcid.from_file(DATA / "1bna.cif").center().cartoon()
    s = ProteinScene(width=258, height=144, fps=10)
    s.add(p)
    s.camera.frame(p)
    s.play(Rotate(p, angle=1.5), run_time=0.5)
    with RustRenderer(258, 144, mode=mode, msaa=1) as r:
        a = s.render_frame(0, renderer=r)
        frames = [r.enqueue(s.seek(i / 10), s.camera, s.background) for i in range(5)]
        assert frames[:2] == [None, None]
        frames = frames[2:] + list(r.drain())
        np.testing.assert_array_equal(a, frames[0])
        assert a[:, :, :3].std() > 5 and np.any(a != frames[-1])
    report = s.render(tmp_path / "dna.mp4", renderer=mode, codec="libx264", progress=False)
    assert report["adapter"]["renderer"] == mode
    with av.open(report["output"]) as movie:
        assert [f.time for f in movie.decode(video=0)] == pytest.approx([0, 0.1, 0.2, 0.3, 0.4])


@pytest.mark.gpu
def test_inspect_cli(tmp_path, monkeypatch, capsys):
    path = tmp_path / "scene.py"
    path.write_text(
        "from proteinmotion import ProteinScene, Text\nclass Movie(ProteinScene):\n    renderer='cinematic'\n    def construct(self):\n        self.wait(1)\n        self.add(Text('Ready',font_size=80))\n        self.wait(1)\n"
    )
    dest = tmp_path / "review" / "frames.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "proteinmotion",
            "inspect",
            str(path),
            "--times",
            "1.5",
            "0",
            "1.5",
            "--columns",
            "2",
            "-o",
            str(dest),
        ],
    )
    cli.main()
    report = json.loads(capsys.readouterr().out)
    assert report == json.loads(dest.with_suffix(".json").read_text())
    assert report["mode"] == "preview"
    assert [f["uniform"] for f in report["frames"]] == [False, True, False]
    with Image.open(dest) as sheet:
        first, _, last = [np.asarray(sheet.crop(frame["box"])) for frame in report["frames"]]
        assert first.shape == (360, 640, 3)
        np.testing.assert_array_equal(first, last)


@pytest.mark.gpu
def test_supersampling_and_studio_alias(protein):
    scene = ProteinScene(width=180, height=128, renderer="studio", supersampling=2).add(protein)
    scene.camera = Camera().frame(protein)
    a = scene.render_frame()
    assert a.shape == (128, 180, 4)
    assert a[:, :, :3].std() > 5
    np.testing.assert_array_equal(a, scene.render_frame(renderer="base"))


@pytest.mark.gpu
def test_repeated_gpu_discovery():
    """Batch exports should not exhaust the Vulkan loader or lose the GPU."""
    import os

    from proteinmotion import _trace

    backend = os.getenv("PROTEINMOTION_GPU_BACKEND", "auto")
    adapter = os.getenv("PROTEINMOTION_GPU_ADAPTER", "")
    device = _trace.probe(backend, adapter, False)
    if not device:
        pytest.skip("Requires Metal or Vulkan")
    for _ in range(64):
        assert _trace.probe(backend, adapter, False) == device
