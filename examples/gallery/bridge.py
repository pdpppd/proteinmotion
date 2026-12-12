"""Crossing calmodulin (1CLL).

Start in the N-terminal lobe, follow the central helix, then pull back until all four calcium
sites share the frame.
"""

from pathlib import Path

from proteinmotion import Focus, Protein, ProteinScene, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Bridge(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#4bccbc")
        c = self.camera

        p.select(residues=(65, 92)).set_color("#ffaf6d")
        p.select(ions=True).set_color("#ffe26f")
        c.theta, c.phi = 0.34, -0.28
        c.frame(p.select(residues=(5, 47)), margin=0.86, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(c.animate.orbit(0.46, 0.2), run_time=1.8)
        self.focus(p.select(residues=(65, 92)), margin=0.84, run_time=2.5)
        self.focus(p.select(residues=(101, 147)), margin=1.05, run_time=2.5)
        self.play(Focus(c, p, margin=0.94), run_time=2.3)
