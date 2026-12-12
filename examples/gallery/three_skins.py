"""One fold, three scales (1PGA).

Exchange a ribbon for the atomic model and then the solvent envelope of protein G. The camera
keeps the fold in register as each layer changes.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Representation, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class ThreeSkins(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="dramatic", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#53d3bb")
        c = self.camera
        c.theta, c.phi = 0.65, 0.17
        c.frame(p, margin=0.95, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(c.animate.orbit(0.37), run_time=1.5)
        self.play(Representation(p, "ball_and_stick"), c.animate.orbit(0.28), run_time=1.6)
        self.play(c.animate.orbit(0.53, 0.12), run_time=1.5)
        self.play(
            Representation(p, "surface", kind="ses", grid_spacing=0.5), c.animate.orbit(0.42), run_time=2
        )
        self.play(c.animate.orbit(0.75), run_time=2)
