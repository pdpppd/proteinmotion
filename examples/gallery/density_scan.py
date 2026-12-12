"""Through the density of a turn (1UBQ).

Sweep a plane across the 2mFo–DFc map around ubiquitin residues 7–11. A translucent contour
surrounds the atomic model at 1.4 σ.
"""

from pathlib import Path

from proteinmotion import ColorScale, DensityMap, FadeIn, FadeOut, Protein, ProteinScene, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class DensityScan(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ubq.cif").center().ball_and_stick(atom_scale=0.23, bond_radius=0.095)
        turn = p.select(residues=(7, 11))
        (~turn).set_opacity(0.015)
        local = DensityMap.from_file(DATA / "1ubq.ccp4").crop(turn, padding=1.9)
        mesh = local.isosurface(1.4, opacity=0.31, color="#55c9d8", follow=p)
        scale = ColorScale(-0.5, 2.1, colors=("#111349", "#336684", "#ffcc57"))
        plane = local.slice("x", 0.05, scale=scale, opacity=0.8, follow=p, resolution=100)
        c = self.camera
        c.theta, c.phi = 0.64, 0.37
        c.frame(turn, margin=1.18, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(FadeIn(mesh), c.animate.orbit(0.7), run_time=2)
        self.play(FadeIn(plane), run_time=0.8)
        self.play(plane.animate.set_slice(0.94), run_time=4)
        self.play(FadeOut(plane), c.animate.orbit(0.54), run_time=1.7)
