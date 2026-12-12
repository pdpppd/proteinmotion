"""Incremental scene uploads for the Rust Preview and Base renderers.

Each cache entry belongs to a weakly held scene object. Array references are
retained alongside their keys because the timeline uses immutable snapshots.
Only new coordinates, appearance tracks or meshes cross the Python/Rust
boundary. Camera, model and tween uniforms are sent on every frame.
"""

from dataclasses import replace

import numpy as np

from .geometry import packed_metadata, secondary_weights, segments, state_data, studio_cartoon_segments
from .renderer import camera_data
from .trace import _floats, _indices


class _Asset:
    def __init__(self, renderer, obj):
        self.gpu = renderer._engine.asset()
        self.topology = getattr(obj, "topology", None)
        self.mesh = self.surface = self.bases = self.reference = None
        self.surface_key = self.surface_palette = self.base_palette = None
        self.secondary = self.metadata = self.controls = self.appearance = self.shape = None
        self.palette = self.radius = None
        self.keys = [None, None]
        self.coords = [None, None]
        self.preview = renderer.mode == "preview"
        self.classic = renderer.look.cartoon_style == "classic"
        self.field = renderer.look if not self.preview and renderer.look.surface_mode == "density" else None
        self.field_key = None
        if self.topology is not None:
            self.nucleic = any(r.is_nucleic for r in self.topology.residues)
            self.gpu.upload(3, _indices(self.topology.bonds))

    def density(self, obj, cutaway):
        mesh = obj.mesh_data()
        if self.mesh is not mesh:
            data = np.column_stack((mesh["vertices"], mesh["normals"], mesh["colors"]))
            self.gpu.mesh(7, _floats(data), _indices(mesh["faces"]))
            self.mesh = mesh
        u = np.zeros(28, np.float32)
        u[:16] = obj.model_matrix.T.ravel()
        u[17], u[26] = obj.opacity, float(obj.unlit)
        return self.gpu.draws(7, u.tobytes(), cutaway or obj.opacity < 1)

    def tracks(self, p, palette):
        secondary = p._secondary is not self.secondary and not np.array_equal(self.secondary, p._secondary)
        if secondary or palette != self.palette or p._metadata_override is not self.metadata:
            self.gpu.upload(2, _floats(packed_metadata(p)))
            self.metadata = p._metadata_override
        if p._controls is not self.controls:
            self.gpu.upload(5, _floats(p._controls))
            self.controls = p._controls
            self.fading = bool(np.any(self.controls[:, 4:6] != 1))
        if p._appearance is not self.appearance:
            self.gpu.upload(6, _floats(p._appearance))
            self.appearance = p._appearance
            self.detail = bool(np.any(self.appearance[:, 16:18] > 0))
            self.translucent = bool(np.any(self.appearance[:, 12:14] != 1))
        if (
            secondary
            or self.radius != p.backbone_radius
            or palette != self.palette
            or (p._cartoon_scale is not self.shape and not np.array_equal(p._cartoon_scale, self.shape))
        ):
            self.gpu.upload(4, _floats(studio_cartoon_segments(p) if self.classic else segments(p)))
            self.radius, self.shape, self.palette = p.backbone_radius, p._cartoon_scale, palette
        self.secondary = p._secondary
        if secondary:
            self.keys = [None, None]
        packed = None
        for i, (key, xyz) in enumerate(((p._key_a, p._a), (p._key_b, p._b))):
            if key == self.keys[i]:
                continue
            if i == 0 or key != p._key_a or packed is None:
                packed = state_data(p.topology, xyz, self.reference, secondary_weights(p))
                if self.reference is None:
                    self.reference = packed[:, 4:7].copy()
            self.gpu.upload(i, packed.tobytes())
            self.coords[i], self.keys[i] = xyz, key

    def shell(self, p, palette):
        from .surface import build_surface, surface_buffers, surface_options

        options = p._surface_options
        if options is None:
            options = p._surface_options = surface_options(reference=p.positions)
        # Preview binds a coarse shell to the atoms once, including through
        # trajectories. Its fixed reference must be independent of seek order.
        deform = options.update == "deform" or self.preview
        key = (options,) if deform else (options, p._key_a, p._key_b, p._mix, id(p._controls))
        if key != self.surface_key:
            xyz = options.reference if deform and options.reference is not None else p.positions
            if self.preview:
                options = replace(options, resolution=max(1.35, options.resolution))
            self.surface = build_surface(p, options, xyz=xyz)
            self.surface_key = key
            self.surface_refs = p._a, p._b, p._controls
            self.surface_palette = None
        if palette != self.surface_palette:
            data, ref = surface_buffers(p, self.surface)
            self.gpu.mesh(2, data.tobytes(), _indices(self.surface.faces), ref.tobytes())
            self.surface_palette = palette

    def nucleotides(self, p, palette):
        from .nucleic import BaseGeometry

        if self.bases is None or not self.bases.matches(p):
            self.bases = BaseGeometry(p)
            self.base_palette = None
        if self.base_palette != palette:
            for i, (_, faces, _) in enumerate(self.bases.parts):
                self.gpu.mesh(3 + i, _floats(self.bases.colored_rows(p, i)), _indices(faces))
            self.base_palette = palette

    def grid(self, p, palette, camera, aspect, partial):
        from .geometry import atom_metadata
        from .studio import grid_bounds, grid_colors

        look = self.field
        key = (
            *self.keys,
            p._mix,
            id(p._controls),
            id(p._appearance),
            p._color_mix,
            p._opacity_mix,
            palette,
            p._surface_options,
            look.surface_inflation,
            look.surface_blobbiness,
            look.surface_voxels,
        )
        inputs = None
        if self.field_key != key:
            xyz = p.positions
            radii = atom_metadata(p)[:, 3]
            spacing, dims, origin = grid_bounds(p, look, xyz, radii)
            self.grid_origin = [*origin, spacing]
            self.grid_dims = dims
            splat = np.zeros(12, np.float32)
            splat[:4] = self.grid_origin
            splat[4:8].view(np.uint32)[:] = [*dims, len(xyz)]
            splat[8:10] = [look.surface_inflation, look.surface_blobbiness]
            inputs = (splat.tobytes(), _floats(np.column_stack((xyz, radii))), grid_colors(p).tobytes())
        # GridSurface in studio_surface.wgsl builds rays directly from the
        # camera basis. The inverse projection slot is reserved.
        u = np.zeros(60, np.float32)
        u[:16] = p.model_matrix.T.ravel()
        u[16:32] = np.linalg.inv(p.model_matrix).T.ravel()
        u[48:52] = self.grid_origin
        u[52:56] = [*self.grid_dims, 1]
        u[56:60] = [p.surface_opacity * p.opacity, np.tan(camera.fov / 2), aspect, -camera.cutaway_band]
        draw = self.gpu.density(u.tobytes(), inputs, partial or u[56] < 1)
        self.field_key = key
        self.field_refs = p._controls, p._appearance, p._a, p._b
        return draw

    def molecule(self, p, cutaway, camera, aspect):
        palette = str(p.color_scheme)
        self.tracks(p, palette)
        cartoon, ribbon, ball = p.representation
        backbone = cartoon + ribbon
        u = np.empty(28, np.float32)
        u[:16] = p.model_matrix.T.ravel()
        u[16:20] = [p._mix, p.opacity, p.atom_scale, p.bond_radius]
        u[20:24] = [cartoon / max(backbone, 1e-8), p.ribbon_width, p.size, getattr(p, "_draw_atoms", True)]
        u[24:] = [p._color_mix, p._opacity_mix, p._detail_mix, ball]
        draws = []
        partial = cutaway or self.translucent or self.fading

        def part(i, fraction):
            u[17] = p.opacity * fraction
            draws.extend(self.gpu.draws(i, u.tobytes(), partial or u[17] < 1 or (i == 0 and ball < 1)))

        if backbone > 0:
            part(1, backbone)
            if self.nucleic and np.any(p.base_style > 0):
                self.nucleotides(p, palette)
                for i, weight in enumerate(p.base_style):
                    if weight > 0:
                        part(i + 3, backbone * weight)
        if ball > 0 or self.detail:
            part(0, 1)
        if p.surface_opacity > 0:
            if self.field is not None:
                draws.append(self.grid(p, palette, camera, aspect, partial))
            else:
                self.shell(p, palette)
                part(2, p.surface_opacity)
        return draws


def submit_raster(renderer, frame, objects, camera, background):
    w, h = renderer.width, renderer.height
    view, _, cutaway, _ = camera_data(camera, w / h, background, True)
    draws, glows = [], []
    for obj in objects:
        if hasattr(obj, "_sync"):
            obj._sync()
        asset = renderer._assets.get(obj)
        if asset is None or asset.topology is not getattr(obj, "topology", None):
            asset = renderer._assets[obj] = _Asset(renderer, obj)
        if hasattr(obj, "mesh_data"):
            draws.extend(asset.density(obj, cutaway))
        else:
            draws.extend(asset.molecule(obj, cutaway, camera, w / h))
        if hasattr(obj, "_glow"):
            glow = obj._glow()
            if glow is not None:
                glows.append(_floats(glow))

    look = renderer.look
    near = max(0.05, camera.distance - camera.radius * 4)
    far = camera.distance + camera.radius * 8 + 100
    tick = (int(renderer.time * look.grain_fps) + look.grain_seed) % (2**24)
    post = _floats(
        [
            w,
            h,
            look.ambient_occlusion,
            0,
            1 / far,
            1 / near - 1 / far,
            np.tan(camera.fov / 2),
            look.vignette,
            *background,
            look.knee,
            look.bloom,
            look.bloom_threshold,
            look.bloom_radius,
            look.halation,
            *look.halation_color,
            look.halation_threshold,
            look.grain,
            look.grain_size,
            tick,
            look.halation_radius,
        ]
    )
    renderer._engine.rasterize(frame, view.tobytes(), post, draws, b"".join(glows))
