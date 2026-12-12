"""An illustrative morph between two adenylate kinase structures.

The CORE domains of 4AKE and 1AKE are aligned. The gold LID and cyan
NMP-binding domain move toward Ap5A. Only the endpoints are experimental.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StructureMorph, TraceOptions, domain_motion
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Hinge(ProteinScene):
    renderer = "cinematic"
    trace = TraceOptions(samples=16, roughness=0.41, key=1.85, rim=2.5, sky=0.7)

    def construct(self):
        start = Protein.from_file(DATA / "4ake.cif", chains="A").cartoon(color="#a090d9")
        end = Protein.from_file(DATA / "1ake.cif", chains="A").cartoon()
        core = start.select(residues=[*range(1, 30), *range(60, 122), *range(160, 215)])
        lid = start.select(residues=(122, 159))
        lid.set_color("#ffb244")
        start.select(residues=(30, 59)).set_color("#38daca")
        swing = domain_motion(start, end, moving=lid, fixed=core)
        self.background = color("#170f20")
        self.add(start.center())
        self.camera.look_along(swing.axis, start)
        self.camera.frame(start, margin=0.94)
        self.camera.set_focus(start, fstop=18)
        self.play(self.camera.animate.orbit(-0.25), run_time=1)
        self.play(
            StructureMorph(start, end, align=core), self.camera.animate.orbit(0.45).zoom(1.13), run_time=5
        )
        self.play(self.camera.animate.orbit(0.21), run_time=1)
