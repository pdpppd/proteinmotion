"""Two surface definitions (1CLL).

Compare the van der Waals envelope of calmodulin with a solvent-excluded surface. A quarter turn
exposes the grooves between the lobes.
"""

from pathlib import Path

from proteinmotion import FadeIn, FadeOut, Protein, ProteinScene, Representation, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Relief(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#f1a264")
        c = self.camera
        c.theta, c.phi = -0.4, 0.18
        c.frame(p, margin=1.05, screen_position=(0.57, 0.5))
        self.add(p)

        for kind, label in (("vdw", "Van der Waals"), ("ses", "Solvent-excluded")):
            title = Text(label, font_size=48, font="semibold", position=(0.045, 0.07))
            self.play(
                FadeIn(title), Representation(p, "surface", kind=kind, grid_spacing=0.57), run_time=1.45
            )
            self.play(c.animate.orbit(0.78, -0.12), run_time=2.25)
            self.play(FadeOut(title), Representation(p, "cartoon"), run_time=0.9)
