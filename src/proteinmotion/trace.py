"""Python scene adapter for the Rust renderer. All geometry is in ångströms."""

import os
from dataclasses import dataclass
from functools import lru_cache
from weakref import WeakKeyDictionary

import numpy as np

from .annotations import Annotation
from .geometry import atom_colors, atom_metadata, residue_colors, secondary_weights, segments, state_data
from .math3d import look_at
from .styling import atom_weights, current_tints


def raster_device():
    """Report the Metal or Vulkan adapter for Preview and Base."""
    return _probe(
        os.getenv("PROTEINMOTION_GPU_BACKEND", "auto"), os.getenv("PROTEINMOTION_GPU_ADAPTER", ""), False
    )


def trace_device():
    """Report the matching ray-query adapter without creating pipelines."""
    return _probe(os.getenv("PROTEINMOTION_GPU_BACKEND", "auto"), os.getenv("PROTEINMOTION_GPU_ADAPTER", ""))


@lru_cache(maxsize=8)
def _probe(backend, adapter, ray=True):
    try:
        from . import _trace
    except ImportError:
        return None
    return _trace.probe(backend, adapter, ray)


@dataclass(frozen=True)
class TraceOptions:
    """Samples per pixel, indirect bounces, lighting and lens-independent controls."""

    samples: int = 32
    bounces: int = 1
    denoise: bool = True
    roughness: float = 0.38
    exposure: float = 0.0  # Stops relative to the default exposure
    key: float = 1.35
    rim: float = 1.65
    sky: float = 1.0
    softness: float = 0.36

    def __post_init__(self):
        for name, low, high in (("samples", 1, 4096), ("bounces", 0, 8)):
            n = getattr(self, name)
            if type(n) is not int or not low <= n <= high:
                raise ValueError(f"{name} must be an integer from {low} to {high}")
        if type(self.denoise) is not bool:
            raise ValueError("denoise must be a boolean")
        for name, low, high in (
            ("roughness", 0.1, 1),
            ("exposure", -16, 16),
            ("key", 0, 100),
            ("rim", 0, 100),
            ("sky", 0, 100),
            ("softness", 0, 2),
        ):
            x = getattr(self, name)
            if isinstance(x, bool) or not isinstance(x, (int, float)) or not low <= x <= high:
                raise ValueError(f"{name} must be between {low} and {high}")


def _floats(data):
    return np.asarray(data, dtype=np.float32).tobytes()


def _indices(data):
    return np.asarray(data, dtype=np.uint32).tobytes()


def _camera(camera, width, height, background, options, frame=None):
    """Uniform shared by trace.wgsl and display.wgsl, Rust appends projected bounds."""
    eye = camera.eye
    right, up, back = look_at(eye, camera.target)[:3, :3]
    tangent = np.tan(camera.fov / 2)
    # Match the existing film camera's 24 mm sensor height and 1.2 mm per scene Å.
    # Intersect the central ray with the focal plane, including off-axis targets.
    focus, aperture = camera.distance, 0
    if camera.dof:
        focus = max(1e-4, np.dot(camera.focus_point - eye, -back))
        aperture = 24 / (4 * 1.2 * tangent * camera.fstop)
    center, keep, radius, outer, axis = camera.cutaway_geometry() or (np.zeros(3), 0, 0, 0, np.zeros(3))
    if frame is not None and camera.cutaway_tunnel and outer > 0:
        frame.tunnel(
            center,
            axis,
            [
                keep * camera.cutaway_surface_keep,
                outer,
                radius * camera.cutaway_opening,
                camera.cutaway_wall,
                camera.cutaway_rings,
            ],
        )
    return [
        width,
        height,
        options.samples,
        options.bounces,
        *eye,
        tangent,
        *-back,
        focus,
        *right,
        aperture,
        *up,
        options.roughness,
        *background,
        2.0**options.exposure,
        camera.distance - camera.radius * 1.05,
        camera.distance + camera.radius * 1.5,
        camera.depth_cue,
        float(options.denoise),
        *center,
        keep,
        *axis,
        radius * camera.cutaway_opening,
        camera.cutaway_surface_keep,
        camera.cutaway_softness,
        camera.cutaway_band,
        float(camera.cutaway_tunnel),
        *camera.cutaway_rim,
        0,
        options.key,
        options.rim,
        options.sky,
        options.softness,
    ]


def _overlays(frame, annotations, camera, width, height):
    """Draw panels, leaders and text in order with the shared panel and text shaders."""
    layouts = [(root, root.layout(camera, width, height)) for root in annotations]
    for root, layout in layouts:
        if layout.triangles is not None:
            frame.overlay(0, _floats([width, height, root.opacity, 0]), _floats(layout.triangles))
    for root, layout in layouts:
        for line in layout.leaders:
            points = line.points
            pairs = points if points.ndim == 3 else np.stack((points[:-1], points[1:]), axis=1)
            strokes = np.zeros((len(pairs), 8), np.float32)
            strokes[:, :4] = pairs.reshape(-1, 4)
            strokes[:, 5] = 1
            params = [
                width,
                height,
                0,
                0,
                1,
                root.opacity * line.opacity,
                0.5,
                0,
                1,
                0,
                0,
                line.width,
                *line.color,
                1,
            ]
            frame.overlay(1, _floats(params), _floats(strokes))
    for root, layout in layouts:
        for placement in layout.text:
            text = placement.text
            opacity = root.opacity * placement.opacity * (text.opacity if text is not root else 1)
            params = _floats(
                [
                    width,
                    height,
                    *placement.origin,
                    height / 1080,
                    opacity,
                    root.text_progress,
                    root._lag_ratio,
                    root.glyph_count,
                    placement.glyph_offset,
                    root._reverse,
                    root._stroke_width,
                    *text.color,
                    1,
                ]
            )
            if root.text_progress > 0:
                frame.overlay(2, params, _floats(text.geometry.fill))
            if 0 < root.text_progress < 1:
                frame.overlay(1, params, _floats(text.geometry.strokes))


class RustRenderer:
    """Persistent Metal/Vulkan renderer. Reuse for a sequence of stills or an entire movie."""

    def __init__(
        self,
        width=1920,
        height=1080,
        *,
        mode="base",
        options=None,
        look=None,
        msaa=4,
        supersampling=1,
        readback_format="rgba",
    ):
        if mode not in ("preview", "base", "cinematic"):
            raise ValueError("mode must be preview, base or cinematic")
        if options is not None and mode != "cinematic":
            raise ValueError("TraceOptions require Cinematic mode")
        if look is not None and mode == "cinematic":
            raise ValueError("StudioLook requires Base mode")
        if msaa not in (1, 4) or supersampling not in (1, 2, 3, 4):
            raise ValueError("Invalid msaa or supersampling factor")
        if supersampling != 1 and mode != "base":
            raise ValueError("Supersampling requires Base mode")
        self.mode = mode
        self.time = 0.0
        raster = None
        if mode != "cinematic":
            from .looks import StudioLook
            from .studio import molecular_shader

            if look is not None and not isinstance(look, StudioLook):
                raise TypeError("look must be a StudioLook")
            self.look = (look or StudioLook()).validate()
            preview = mode == "preview"
            raster = (
                molecular_shader(self.look, preview=preview, density=self.look.surface_mode == "density"),
                preview,
                1 if preview else msaa,
                supersampling,
            )

        if options is not None and not isinstance(options, TraceOptions):
            raise TypeError("trace must be a TraceOptions instance")
        if readback_format not in ("rgba", "nv12"):
            raise ValueError("readback_format must be rgba or nv12")
        if any(type(x) is not int or x <= 0 for x in (width, height)):
            raise ValueError("Image dimensions must be positive integers")
        if readback_format == "nv12" and (width % 2 or height % 2):
            raise ValueError("Video requires even width and height")
        try:
            from . import _trace
        except ImportError as exc:
            raise RuntimeError(
                "The Rust renderer is missing. From a checkout run python scripts/build_trace.py."
            ) from exc
        self.width, self.height = width, height
        self.options = options or TraceOptions()
        self.nv12 = readback_format == "nv12"
        self._engine = _trace.Engine(
            width,
            height,
            self.nv12,
            os.getenv("PROTEINMOTION_GPU_BACKEND", "auto"),
            os.getenv("PROTEINMOTION_GPU_ADAPTER", ""),
            raster,
        )
        self.adapter_info = dict(device=self._engine.name, backend_type=self._engine.backend, renderer=mode)
        self._frame = _trace.Frame
        self._pending = 0
        self._surfaces = WeakKeyDictionary()
        self._bases = WeakKeyDictionary()
        self._guides = WeakKeyDictionary()
        self._assets = WeakKeyDictionary()

    def set_time(self, time):
        """Set the deterministic grain clock for a still or a seek."""
        if not np.isfinite(time) or time < 0:
            raise ValueError("Render time must be finite and nonnegative")
        self.time = float(time)

    def _molecule(self, frame, p):
        xyz, tint, opacity = p.positions, current_tints(p), p.atom_opacities
        transform = p.model_matrix[:3].ravel().tolist()
        if sum(p.representation[:2]) > 0:
            # These arrays are immutable snapshots by the same convention as Renderer.
            key = (p.topology, p._a, p._b, getattr(p, "_secondary", None))
            cached = self._guides.get(p)
            if cached is None or any(a is not b for a, b in zip(cached[0], key)):
                secondary = secondary_weights(p)
                a = state_data(p.topology, p._a, secondary=secondary)
                b = a if p._a is p._b else state_data(p.topology, p._b, a[:, 4:7], secondary)
                cached = self._guides[p] = key, _floats(np.column_stack((a[:, 4:], b[:, 4:])))
            atoms = np.column_stack((xyz, p.atom_progress, tint, opacity))
            frame.cartoon(
                transform,
                _floats(segments(p)),
                _floats(atoms),
                cached[1],
                [*p.representation[:2], p.ribbon_width],
            )
            if any(r.is_nucleic for r in p.topology.residues) and np.any(p.base_style > 0):
                from .nucleic import BaseGeometry

                if p not in self._bases or not self._bases[p].matches(p):
                    self._bases[p] = BaseGeometry(p)
                for i, weight in enumerate(p.base_style):
                    if weight > 0 and len(self._bases[p].parts[i][1]):
                        v, faces, colors, alpha, normals = self._bases[p].evaluate(p, i)
                        frame.mesh(
                            transform,
                            _floats(np.column_stack((v, normals, colors))),
                            _indices(faces),
                            _floats(alpha),
                            1,
                        )
        weights = atom_weights(p)
        if np.any(weights > 0):
            colors = atom_colors(p) * (1 - tint[:, 3:]) + tint[:, :3]
            radii = atom_metadata(p)[:, 3] * p.atom_scale
            atoms = np.column_stack((xyz, radii, colors, opacity * weights))
            frame.atoms(
                transform,
                _floats(atoms),
                _indices(p.topology.bonds),
                p.bond_radius,
                bool(getattr(p, "_draw_atoms", True)),
            )
        if p.surface_opacity > 0:
            from .surface import build_surface

            options = p._surface_options
            cached = self._surfaces.get(p)
            if (
                cached is None
                or cached[0] is not options
                or (options.update == "rebuild" and not np.array_equal(cached[1], xyz))
            ):
                reference = options.reference if options.update == "deform" else xyz
                mesh = build_surface(p, options, reference)
                buffers = (
                    _floats(mesh.vertices),
                    _indices(mesh.neighbors),
                    _floats(mesh.weights),
                    _indices(mesh.faces),
                )
                cached = self._surfaces[p] = options, mesh.reference, buffers
            base = (
                atom_metadata(p)[:, :3]
                if p.color_scheme == "element"
                else residue_colors(p)[[a.residue_index for a in p.topology.atoms]]
            )
            colors = base * (1 - tint[:, 3:]) + tint[:, :3]
            data = np.column_stack((xyz - cached[1], colors, opacity * p.surface_opacity))
            frame.surface(transform, *cached[2], _floats(data))
        if hasattr(p, "_glow"):
            glow = p._glow()
            if glow is not None:
                frame.glow(_floats(glow))

    def _submit(self, objects, camera, background):
        if self._engine is None:
            raise RuntimeError("Rust renderer is closed")
        camera.update_tracking()
        frame = self._frame()
        annotations, geometry = [], []
        for obj in objects:
            if isinstance(obj, Annotation):
                annotations.append(obj)
                if hasattr(obj, "_geometry_objects"):
                    geometry.extend(
                        g
                        for g in obj._geometry_objects(camera, self.width, self.height)
                        if not isinstance(g, Annotation)
                    )
            else:
                geometry.append(obj)
        _overlays(frame, annotations, camera, self.width, self.height)
        if self.mode == "cinematic":
            self._trace_frame(frame, geometry, camera, background)
        else:
            from .raster import submit_raster

            submit_raster(self, frame, geometry, camera, background)
        self._pending += 1

    def _trace_frame(self, frame, geometry, camera, background):
        for obj in geometry:
            if hasattr(obj, "mesh_data"):
                mesh = obj.mesh_data()
                data = np.column_stack((mesh["vertices"], mesh["normals"], mesh["colors"]))
                frame.mesh(
                    obj.model_matrix[:3].ravel().tolist(),
                    _floats(data),
                    _indices(mesh["faces"]),
                    _floats(np.full(len(mesh["faces"]), obj.opacity)),
                    2 * int(obj.unlit),
                )
            else:
                self._molecule(frame, obj)
        params = _camera(camera, self.width, self.height, background, self.options, frame)
        self._engine.submit(frame, params)

    def _read(self):
        pixels = np.frombuffer(self._engine.read(), np.uint8)
        self._pending -= 1
        if self.nv12:
            return pixels.reshape(self.height * 3 // 2, -1)[:, : self.width]
        return pixels.reshape(self.height, -1, 4)[:, : self.width].copy()

    def render(self, objects, camera, background):
        if self._pending:
            raise RuntimeError("Drain pending video frames before rendering a still")
        self._submit(objects, camera, background)
        return self._read()

    def enqueue(self, objects, camera, background):
        self._submit(objects, camera, background)
        return self._read() if self._pending == 3 else None

    def drain(self):
        while self._pending:
            yield self._read()

    def close(self):
        self._engine = None
        self._pending = 0
        self._surfaces.clear()
        self._bases.clear()
        self._guides.clear()
        self._assets.clear()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


class TraceRenderer(RustRenderer):
    """Compatibility constructor for the Cinematic path tracer."""

    def __init__(self, width=1920, height=1080, *, options=None, readback_format="rgba"):
        super().__init__(width, height, mode="cinematic", options=options, readback_format=readback_format)
