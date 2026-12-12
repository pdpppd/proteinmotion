"""Opening the kinase (1AKE → 4AKE).

Reverse the usual view of lid closure. Superpose the CORE and interpolate from the closed
crystal structure to the open one.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StructureMorph, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Unclasp(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ake.cif", chains="A").center().cartoon(color="#7d9db8")
        c = self.camera

        q = Protein.from_file(DATA / "4ake.cif", chains="A").cartoon()
        fixed = p.select(residues=[*range(1, 30), *range(60, 122), *range(160, 215)])
        p.select(residues=(122, 159)).set_color("#43dabd")
        p.select(residues=(30, 59)).set_color("#fe9757")
        c.theta, c.phi = 1.45, -0.2
        c.frame(p, margin=0.94, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(c.animate.orbit(0.47), run_time=1.6)
        self.play(StructureMorph(p, q, align=fixed), c.animate.orbit(-0.6, 0.42), run_time=5)
        self.play(c.animate.orbit(-0.42), run_time=1.5)
