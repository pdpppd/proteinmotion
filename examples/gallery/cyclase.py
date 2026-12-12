"""A 20-second tour of mammalian adenylyl cyclase, PDB 1CJK.

1CJK contains the catalytic fragments VC1 (chain A) and IIC2 (chain B),
and Gs alpha (chain C). The enzyme makes cAMP from ATP. This structure
contains the analog Rp-ATP alpha S, not a captured chemical reaction.
Camera and representation changes only. The opening is a viewing cutaway.
The surface is a voxel approximation. Omit waters and buffer molecules.
Coordinates and ligand identities: https://www.rcsb.org/structure/1CJK
Mechanism: https://pmc.ncbi.nlm.nih.gov/articles/PMC5156327/
"""

import tempfile
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import gemmi
import numpy as np
from scipy.interpolate import PchipInterpolator

from proteinmotion import Distance, Protein, ProteinScene, Text, TraceOptions
from proteinmotion.annotations import Annotation, AnnotationLayout, Leader, Placement, project_region
from proteinmotion.math3d import color, rotation
from proteinmotion.styling import set_detail

DATA = Path(__file__).resolve().parents[1] / "data"
C1, C2, GS = "#34c8bb", "#818fea", "#ffa565"
GOLD, RED, BLUE, MG, MN = "#ffbe47", "#ff485e", "#6494ff", "#92fb90", "#f197ed"
INK = "#060c17"
OPTIONS = TraceOptions(samples=20, bounces=1, key=1.68, rim=2.4, sky=0.67, softness=0.30, roughness=0.35)


def structure():
    q = Protein.from_file(DATA / "1cjk.cif")
    # Do not draw metal contacts as covalent bonds.
    ions = q.select(ions=True).atom_indices
    bonds = q.topology.bonds
    topo = replace(q.topology, bonds=bonds[~np.isin(bonds, ions).any(axis=1)])
    p = Protein(topo, q.positions).cartoon(atom_scale=0.30, bond_radius=0.135)
    p.select(resname=["MES", "CL"]).hide_atoms()
    for chain, c in zip("ABC", (C1, C2, GS)):
        p.select(chain=chain, polymer=True).set_color(c)
    for name, c in (("TAT", GOLD), ("FOK", "#f89b81"), ("GSP", "#fff0ce")):
        for element, rgb in [("C", c), ("O", RED), ("N", BLUE), ("P", "#ff8a22"), ("S", "#ffe269")]:
            a = p.select(resname=name, element=element, required=False)
            if a is not None:
                a.set_color(rgb)
    p.select(resname="MG").set_color(MG)
    p.select(resname="MN").set_color(MN)
    return p


def pose(p, theta, phi, roll, at):
    p.orientation = rotation(roll, (0, 0, 1)) @ rotation(phi, (1, 0, 0)) @ rotation(-theta)
    p.position = -p.orientation @ np.array(at)


def lens(c, distance, framepos=(0.5, 0.5), fstop=10, focus=(0, 0, 0), fog=0.25):
    c.theta = c.phi = 0.0
    c.distance = distance
    c.radius = distance * 0.32
    c.target = c.composition_offset(framepos)
    c.depth_cue = fog
    c.set_focus(focus, fstop=fstop)


def cut(c, site, opening=1.0, size=1.6):
    # A straight aperture along the view axis. It stays open at the lens even
    # as the lens crosses the outer surface. Suppress the decorative depth rings.
    c.cutaway_tunnel = True
    c._cutaway_axis = site.protein.orientation.T @ np.array([0.0, 0.0, 1.0])
    c.cutaway_wall = 0.0
    c.cutaway_rings = 1e5
    c._cutaway_target = site
    c.cutaway_opening = opening
    c.cutaway_window = size
    c.cutaway_softness = 0.095
    c.cutaway_padding = 0.6
    c.cutaway_band = 1.2
    c.cutaway_surface_keep = 0.18
    c.cutaway_rim = color("#aaffef")


def ease(t, a, b):
    u = min(1.0, max(0.0, (t - a) / (b - a)))
    return u * u * (3 - 2 * u)


def surface():
    # Use just the two catalytic domains to define the cut shell. Avoid
    # including the ligand, additives or G protein in the solvent contour.
    model = gemmi.read_structure(str(DATA / "1cjk.cif"))
    model.setup_entities()
    model.remove_ligands_and_waters()
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "protein.pdb"
        model.write_pdb(str(path))
        p = Protein.from_file(path, chains=["A", "B"])
    p.surface(kind="ses", resolution=0.58, probe_radius=1.4)
    p.select(chain="A").set_color("#269590")
    p.select(chain="B").set_color("#6677ca")
    return p


# Seconds, yaw, pitch, roll, aim (Å), distance (Å), composition, f-stop and fog.
KEYS = np.array(
    [
        [0, 1.99, 0.35, 0.06, 37, -6, 43, 167, 0.653, 0.50, 6.2, 0.29],
        [3.2, 2.31, 0.51, 0.04, 37, -6, 43, 152, 0.61, 0.49, 7, 0.22],
        [4.4, 2.45, 0.64, 0, 37, -6, 43, 142, 0.50, 0.49, 7.2, 0.19],
        [6.1, 2.58, 0.82, -0.04, 37, -6, 43, 134, 0.488, 0.494, 7.4, 0.21],
        [7.9, 2.86, 0.52, 0.14, 55, -13, 55, 96, 0.555, 0.52, 8.7, 0.28],
        [8.8, 2.96, 0.37, 0.39, 56, -12, 55, 77, 0.56, 0.52, 9.6, 0.22],
        [10.6, 3.08, 0.16, 0.89, 56.5, -12.5, 55.5, 47, 0.56, 0.50, 12, 0.21],
        [12.5, 3.18, -0.07, 1.1, 56.5, -12.5, 55.5, 29, 0.52, 0.49, 14, 0.19],
        [14.0, 3.38, -0.14, 1.22, 56.5, -12, 55.9, 25, 0.49, 0.51, 15, 0.18],
        [15.8, 3.66, -0.06, 1.27, 55.9, -10.9, 58.7, 18, 0.515, 0.52, 21, 0.23],
        [17.7, 3.96, 0.04, 1.23, 55.75, -10.85, 58.7, 15, 0.525, 0.52, 25, 0.24],
        [20, 4.20, 0.19, 1.12, 55.65, -10.72, 58.65, 13.8, 0.54, 0.51, 27, 0.30],
    ]
)
TRACK = PchipInterpolator(KEYS[:, 0], KEYS[:, 1:])


class Cyclase(ProteinScene):
    renderer = "cinematic"
    trace = OPTIONS

    def construct(self):
        self.background = color(INK)
        self.p = p = structure()
        self.shell = surface()
        self.analog = p.select(chain="A", resname="TAT")
        self.mg = p.select(chain="A", residues=581)
        self.mn = p.select(chain="A", residues=582)
        self.site = self.analog | self.mg | self.mn
        self.ions = self.mg | self.mn
        self.asp = p.select(chain="A", residues=[396, 440]).side_chains()
        self.asp.set_color("#77d8ca")
        self.asp.filter(element="O").set_color("#ff6674")
        self.dashes = []
        for ion, name in [(self.mg, "OD1"), (self.mn, "OD2")]:
            for rid in [396, 440]:
                oxygen = p.select(chain="A", residues=rid, atoms=name)
                length = np.linalg.norm(oxygen.positions[0] - ion.positions[0])
                assert 1.9 < length < 2.6
                self.dashes.append(
                    Distance(
                        ion,
                        oxygen,
                        mode="3d",
                        show_distance=False,
                        radius=0.033,
                        dash_count=7,
                        dash_ratio=0.60,
                        color="#ecfff6",
                    )
                )
        self.metal_distance = float(np.linalg.norm(self.mg.positions[0] - self.mn.positions[0]))
        self.hud = Titles(self)
        self.wait(20)

    def seek(self, time):
        self.build()
        t = min(20.0, max(0.0, time))
        a, b, g, x, y, z, d, u, v, f, fog = TRACK(t)
        p, c = self.p, self.camera
        pose(p, a, b, g, [x, y, z])
        # Matched movement of the surface and the ribbon model in world space.
        pose(self.shell, a, b, g, [x, y, z])
        focus = (1 - ease(t, 5, 8)) * np.zeros(3) + ease(t, 5, 8) * self.analog.world_positions.mean(0)
        focus = focus * (1 - ease(t, 13.1, 16.3)) + self.ions.world_positions.mean(0) * ease(t, 13.1, 16.3)
        focus[2] += 1.65 * ease(t, 10.8, 11.95) * (1 - ease(t, 12, 13.84))
        focus[2] += 17 * ease(t, 6.4, 7.8) * (1 - ease(t, 8.35, 9.9))
        f += 6 * ease(t, 2.5, 4.3) * (1 - ease(t, 6.6, 8)) + 19 * ease(t, 10, 12) * (1 - ease(t, 14, 16))
        lens(c, d, (u, v), f, focus, fog)
        cut(c, self.site, ease(t, 8.25, 10.35), 1.28 + 0.45 * ease(t, 10.35, 13.1))
        set_detail(self.asp, ease(t, 14.2, 15.1))
        body = [p]
        shell = ease(t, 6.7, 7.62) * (1 - ease(t, 10.66, 11.43))
        if shell > 0.0:
            self.shell.surface_opacity = shell
            body.append(self.shell)
        if t > 15:
            for dash in self.dashes:
                dash.opacity = ease(t, 15, 15.8)
                body.append(dash)
        self.hud.t = t
        return body + [self.hud]


@lru_cache(maxsize=96)
def face(s, size, c, bold):
    return Text(s, font_size=size, color=c, font="semibold" if bold else "regular")


WHITE = "#fbfaf6"
SOFT = "#d9e3ed"
AQUA = "#6feadd"
LILAC = "#b2bcff"
AMBER = "#ffc187"


class Titles(Annotation):
    """Screen-space type and live region callouts in 1080p design pixels."""

    glyph_count = 1

    def __init__(self, scene):
        super().__init__()
        p = scene.p
        self.domains = [p.select(chain=ch, residues=r, atoms="CA") for ch, r in zip("ABC", (523, 1056, 178))]
        self.base = scene.analog.filter(atoms="C6")
        self.phosphate = scene.analog.filter(atoms="PA")
        self.mg, self.mn = scene.mg, scene.mn
        self.separation = scene.metal_distance
        self.t = 0

    def layout(self, camera, width, height):
        scale = height / 1080
        texts, lines, tris = [], [], []
        t = self.t

        def window(start, stop, d=0.4):
            return ease(t, start, start + d) * (1 - ease(t, stop - d, stop))

        def rect(x, y, w, h, shade, alpha, axis="x"):
            if max(alpha) <= 0:
                return
            rgb = color(shade)
            a, b = alpha
            vertices = [
                (x, y, a),
                (x + w, y, b if axis == "x" else a),
                (x + w, y + h, b),
                (x, y + h, a if axis == "x" else b),
            ]
            for i in (0, 1, 2, 0, 2, 3):
                u, v, k = vertices[i]
                tris.append([u * scale, v * scale, *rgb, k])

        def txt(words, x, y, size, c, alpha, bold=True):
            if alpha <= 0:
                return
            glyph = face(words, size, c, bold)
            texts.append(Placement(glyph, np.array([x, y]) * scale, 0, alpha))

        def line(points, c, w, alpha):
            if alpha > 0:
                lines.append(Leader(scale * np.array(points), color(c), w * scale, alpha))

        def pin(region, words, sub, x, y, shade, start, stop, side=1, size=51):
            a = window(start, stop, 0.38)
            if a <= 0:
                return
            anchor = project_region(region, camera, 1920, 1080)
            if anchor is None:
                return
            w = face(words, size, shade, True).geometry.width
            h = face(words, size, shade, True).geometry.height
            if sub:
                w = max(w, face(sub, 35, SOFT, False).geometry.width)
            u = x + w + 23 if side > 0 else x - 23
            v = y + h / 2
            elbow = np.array([u + side * 54, v])
            to = elbow - anchor
            to /= max(0.001, np.linalg.norm(to))
            gap = 14
            pt = anchor + gap * to
            head = pt + (elbow - pt) * ease(t, start, start + 0.42)
            route = [pt, head, head + np.array([-side * 54 * ease(t, start + 0.31, start + 0.48), 0])]
            angles = np.linspace(0, 2 * np.pi, 32)
            ring = anchor + np.column_stack([np.cos(angles), np.sin(angles)]) * gap
            for c, wid, opacity in [(INK, 6, 0.5), (shade, 2.5, 1)]:
                line(route, c, wid, opacity * a)
                line(ring, c, wid, opacity * a)
            line([anchor, anchor + 0.01], WHITE, 7, a)
            visible = a * ease(t, start + 0.12, start + 0.5)
            txt(words, x, y + 8 * (1 - visible), size, shade, visible)
            if sub:
                txt(sub, x, y + h + 16, 35, SOFT, visible, False)

        if t < 3.7:
            a = window(-0.6, 3.54, 0.5)
            rect(0, 0, 830, 1080, INK, (0.38 * a, 0))
            rect(118, 271, 79, 4, AQUA, (a, a))
            txt("PDB  1CJK", 220, 260, 33, AQUA, a)
            txt("Adenylyl", 110, 335 + 15 * (1 - a), 139, WHITE, a)
            txt("cyclase", 110, 475 + 15 * (1 - a), 139, WHITE, a)
            b = window(0.2, 3.48, 0.55)
            txt("From ATP to cyclic AMP", 115, 689 + 18 * (1 - b), 48, SOFT, b, False)
        if 3.25 < t < 6.9:
            pin(self.domains[0], "C1 domain", None, 108, 290, AQUA, 3.28, 6.72)
            pin(self.domains[1], "C2 domain", None, 108, 865, LILAC, 3.57, 6.72)
            pin(self.domains[2], "Gαs", "Activator", 1610, 228, AMBER, 3.93, 6.58, -1, 56)
        if 7 < t < 11.9:
            a = window(7.1, 11.68, 0.54)
            rect(0, 0, 470, 1080, INK, (0.94 * a, 0.82 * a))
            rect(470, 0, 390, 1080, INK, (0.82 * a, 0))
            rect(111, 309, 76, 4, AQUA, (a, a))
            txt("CUTAWAY", 210, 298, 32, AQUA, a)
            txt("The active site", 106, 369 + 12 * (1 - a), 76, WHITE, a)
            b = window(7.39, 11.6, 0.55)
            txt("C1 and C2 form the pocket", 110, 482, 40, SOFT, b, False)
            txt("where ATP binds.", 110, 539, 40, SOFT, b, False)
        if 11 < t < 15.5:
            a = window(11.28, 15.2, 0.48)
            rect(0, 0, 634, 1080, INK, (0.94 * a, 0))
            rect(1260, 0, 460, 1080, INK, (0, 0.9 * a))
            rect(1720, 0, 200, 1080, INK, (0.9 * a, 0.96 * a))
            pin(self.base, "ATP analog", "ATPαS", 1560, 845, GOLD, 11.23, 14.37, -1, 52)
            pin(self.phosphate, "Phosphates", None, 108, 340, AMBER, 11.78, 15.09, 1, 48)
        if t > 15:
            a = window(15.02, 20, 0.38)
            rect(0, 0, 550, 1080, INK, (0.86 * a, 0))
            rect(1250, 0, 670, 1080, INK, (0, 0.96 * a))
            pin(self.mn, "Mn²⁺", "Manganese", 110, 209, MN, 15.15, 19.94, 1, 62)
            pin(self.mg, "Mg²⁺", "Magnesium", 1518, 722, MG, 15.47, 19.94, -1, 62)
            b = window(16.2, 19.95, 0.46)
            rect(0, 710, 1920, 370, INK, (0, 0.85 * b), "y")
            txt(f"{self.separation:.2f} Å", 108, 815, 72, WHITE, b)
            txt("between the two metal ions", 110, 920, 38, SOFT, b, False)
        return AnnotationLayout(texts, lines, triangles=np.array(tris) if tris else None)
