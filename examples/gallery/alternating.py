"""Stripes across a sheet (1PGA).

Alternate two colors along the last sixteen residues of protein G. See how successive side
chains point to opposite faces.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, SetOpacity, ShowSideChains, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Alternating(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#8f93b4")
        c = self.camera

        hairpin = p.select(residues=(41, 56))
        p.select(residues=list(range(41, 57, 2))).set_color("#ffa454")
        p.select(residues=list(range(42, 57, 2))).set_color("#46dbbf")
        c.theta, c.phi = 0.14, 0.6
        c.frame(hairpin, margin=1.11, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(SetOpacity(~hairpin, 0.16), ShowSideChains(hairpin, residue_delay=0.1), run_time=2.5)
        self.play(c.animate.orbit(2.9, -0.48).zoom(1.28), run_time=5)
