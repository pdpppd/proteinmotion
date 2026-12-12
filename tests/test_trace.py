"""Checks for the Rust backend, including actual ray visibility and first-frame bounds."""

from dataclasses import replace
from pathlib import Path

import av
import numpy as np
import pytest

from proteinmotion import (
    NucleicAcid,
    Protein,
    ProteinScene,
    Reveal,
    Rotate,
    Text,
    TraceOptions,
    TraceRenderer,
)
from proteinmotion.camera import Camera
from proteinmotion.cli import load_scene
from proteinmotion.mesh import MeshObject
from proteinmotion.trace import _camera, trace_device


@pytest.mark.parametrize(
    "option",
    [
        {"samples": 0},
        {"samples": True},
        {"samples": 4097},
        {"bounces": -1},
        {"bounces": 9},
        {"roughness": 0},
        {"denoise": 1},
        {"exposure": np.nan},
        {"sky": -1},
        {"rim": np.inf},
    ],
)
def test_options(option):
    with pytest.raises(ValueError, match=next(iter(option))):
        TraceOptions(**option)


def test_scene_default_and_overrides(monkeypatch):
    import proteinmotion.trace as trace

    s = ProteinScene()
    monkeypatch.setattr(trace, "trace_device", lambda: pytest.fail("Base should not probe ray queries"))
    assert s._render_settings(None, None, None)[0] == "base"
    assert s._render_settings("native", None, None)[0] == "native"
    s.supersampling = 2
    assert s._render_settings("auto", None, None)[0] == "base"
    assert s._render_settings("trace", None, None)[0] == "cinematic"
    with pytest.raises(ValueError, match="TraceOptions"):
        s.render_frame(renderer="native", trace=TraceOptions())


def test_lens_plane():
    c = Camera()
    c.theta = c.phi = 0
    c.distance = 20

    def params():
        return _camera(c, 160, 90, [0, 0, 0], TraceOptions())

    assert params()[15] == 0
    c.set_focus([10, 0, 5], fstop=2)
    first = params()
    assert first[11] == pytest.approx(15)
    c.set_focus([0, 0, 5], fstop=4)
    assert params()[11] == pytest.approx(15)
    assert params()[15] == pytest.approx(first[15] / 2)


def test_frame_rejects_bad_indices():
    from proteinmotion import _trace

    frame = _trace.Frame()
    matrix = np.eye(4)[:3].ravel().tolist()
    with pytest.raises(ValueError):
        frame.mesh(matrix, bytes(36), np.array([0, 1, 2], np.uint32).tobytes(), bytes(4), 0)
    with pytest.raises(ValueError):
        frame.atoms(matrix, bytes(32), np.array([0, 1], np.uint32).tobytes(), 0.1, True)
    with pytest.raises(ValueError):
        frame.overlay(0, bytes(16), bytes(71))


@pytest.fixture
def gpu():
    if not trace_device():
        pytest.skip("Needs a Metal or Vulkan ray-query device")


@pytest.mark.gpu
def test_new_mesh_and_reuse(gpu, protein):
    camera = Camera().frame(protein, aspect=1.5).zoom(1.4)
    bg = [0.04, 0.08, 0.16]
    with TraceRenderer(301, 201, options=TraceOptions(samples=8)) as r:
        blank = r.render([], camera, bg)
        assert blank.shape == (201, 301, 4)
        assert (blank == [10, 20, 41, 255]).all()
        for style in ("cartoon", "ball_and_stick", "ribbon", "surface"):
            getattr(protein, style)()
            first = r.render([protein], camera, bg)
            assert (first[:, :, 3] == 255).all()
            assert np.count_nonzero(first[:, :, 0] != blank[:, :, 0]) > 500
            builds = r._engine.mesh_builds
            np.testing.assert_array_equal(first, r.render([protein], camera, bg))
            protein.rotate(0.3)
            turned = r.render([protein], camera, bg)
            assert np.any(turned != first)
            assert builds == r._engine.mesh_builds
        camera.set_focus(protein, residues=12, fstop=1.2)
        blurred = r.render([protein], camera, bg)
        assert np.abs(turned.astype(float) - blurred).mean() > 1
        labelled = r.render([protein, Text("Focus", font_size=60)], camera, bg)
        assert np.any(blurred != labelled)
        protein.set_opacity(0)
        np.testing.assert_array_equal(blank, r.render([protein], camera, bg))
    with pytest.raises(RuntimeError, match="closed"):
        r.render([], camera, bg)


class Square(MeshObject):
    def __init__(self, radius):
        super().__init__()
        self.radius = radius

    def mesh_data(self):
        return dict(
            vertices=np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]]) * self.radius,
            faces=[[0, 1, 2], [0, 2, 3]],
            normals=np.tile([0.0, 0.0, 1.0], (4, 1)),
            colors=np.full((4, 3), 0.8),
        )


@pytest.mark.gpu
def test_shadow_is_cast_by_geometry_outside_camera_ray(gpu):
    camera = Camera()
    camera.theta = camera.phi = camera.depth_cue = 0
    camera.distance = 15
    plane = Square(6)
    # At z=2 the center-to-key ray crosses (-1.44, 1.88), well off the optical axis.
    blocker = Square(0.65).shift([-1.44, 1.88, 2])
    options = TraceOptions(samples=4, bounces=0, rim=0, sky=0, softness=0, denoise=False)
    with TraceRenderer(120, 120, options=options) as renderer:

        def center(objects):
            return renderer.render(objects, camera, [0, 0, 0])[59:61, 59:61, :3].mean()

        assert center([plane]) > 120
        assert center([plane, blocker]) < 5
        blocker.shift([2, 0, 0])
        assert center([plane, blocker]) > 120
        # 33 samples needs two dispatches. A lost batch makes the image nearly black.
        renderer.options = replace(options, samples=33)
        assert center([plane]) > 120


@pytest.mark.gpu
def test_gpu_export_queue_and_dna(gpu, tmp_path):
    p = NucleicAcid.from_file(Path(__file__).parents[1] / "examples/data/1bna.cif").cartoon().center()
    s = ProteinScene(width=258, height=144, fps=10, renderer="trace", trace=TraceOptions(samples=4))
    s.add(p)
    s.camera.frame(p)
    s.play(Rotate(p, 1.0), run_time=0.5)
    with TraceRenderer(s.width, s.height, options=s.trace, readback_format="nv12") as r:
        still = s.render_frame(0, renderer=r)
        assert still.shape == (216, 258)
        frames = [r.enqueue(s.seek(i / 10), s.camera, s.background) for i in range(5)]
        assert frames[:2] == [None, None]
        frames = frames[2:] + list(r.drain())
        np.testing.assert_array_equal(still, frames[0])
        assert np.any(frames[-1] != still)
    report = s.render(tmp_path / "dna.mp4", codec="libx264", progress=False)
    assert report["adapter"]["renderer"] == "cinematic"
    with av.open(report["output"]) as movie:
        decoded = list(movie.decode(video=0))
        assert len(decoded) == 5
        assert [frame.time for frame in decoded] == pytest.approx(np.arange(5) * 0.1)
        assert decoded[0].to_ndarray(format="rgb24").std() > 10


@pytest.mark.gpu
def test_lens_denoiser_against_reference(gpu):
    path = Path(__file__).parents[1] / "examples" / "trace_heme.py"
    scene = load_scene(path, width=320, height=180).build()
    with TraceRenderer(scene.width, scene.height, options=scene.trace) as renderer:

        def render(samples, denoise):
            renderer.options = replace(scene.trace, samples=samples, denoise=denoise)
            return scene.render_frame(5, renderer=renderer)[:, :, :3].astype(float)

        raw = render(12, False)
        filtered = render(12, True)
        reference = render(192, False)
        assert np.mean((filtered - reference) ** 2) < np.mean((raw - reference) ** 2)
        np.testing.assert_array_equal(render(12, True), filtered)


@pytest.mark.gpu
def test_cutaway_tunnel_uses_shared_cylinder(gpu):
    path = Path(__file__).parents[1] / "examples/data/4hhb.cif"
    protein = Protein.from_file(path).cartoon(color="chain").center()
    heme = protein.select(chain="B", resname="HEM")
    scene = ProteinScene(width=288, height=192)
    scene.add(protein)
    scene.camera.theta, scene.camera.phi = 0.4, 0.2
    scene.camera.focus(heme, margin=2.5, aspect=1.5, follow=False)
    scene.play(Reveal(scene.camera, heme, window=1.4, shape="tunnel"), run_time=1)
    with TraceRenderer(scene.width, scene.height, options=TraceOptions(samples=4)) as r:
        closed = scene.render_frame(0, renderer=r)
        builds = r._engine.mesh_builds
        opened = scene.render_frame(1, renderer=r)
        assert np.abs(opened.astype(int) - closed).sum() > 10000
        scene.camera.cutaway_rings = 1.0
        rings = r.render([protein], scene.camera, scene.background)
        assert np.any(opened != rings)
        assert r._engine.mesh_builds == builds
        np.testing.assert_array_equal(scene.render_frame(0, renderer=r), closed)
