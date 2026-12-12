"""Bending a central helix (1CLL).

A procedural displacement bends calmodulin and returns it to its deposited coordinates. This
demonstration of a deformation is illustrative.
"""

from pathlib import Path

from proteinmotion import Deform, Morph, Protein, ProteinScene, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Bend(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#bea5fb")
        c = self.camera

        p.select(residues=(65, 92)).set_color("#ffb350")

        def curve(xyz):
            result = xyz.copy()
            height = xyz[:, 1] - xyz[:, 1].mean()
            result[:, 0] += 0.018 * height**2
            return result

        rest = p.positions.copy()
        c.theta, c.phi = -0.5, 0.23
        c.frame(p, margin=1.05, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(Deform(p, curve), c.animate.orbit(0.7), run_time=3.2)
        self.play(c.animate.orbit(0.61), run_time=1.5)
        self.play(Morph(p, rest, align=False), c.animate.orbit(0.31), run_time=2.8)
