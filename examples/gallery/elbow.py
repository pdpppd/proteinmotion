"""Around the RNA elbow (1EHZ).

Travel from the anticodon loop to the opposite end of yeast transfer RNA. The last three
nucleotides form the CCA tail.
"""

from pathlib import Path

from proteinmotion import Focus, FocusPull, NucleicAcid, ProteinScene, StudioLook, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Elbow(ProteinScene):
    renderer = "cinematic"
    look = StudioLook(lighting="soft", material="medium", effects="clean")
    trace = TraceOptions(samples=20, bounces=1, roughness=0.32, key=1.86, rim=2.65, sky=0.70, softness=0.34)

    def construct(self):
        self.background = color("#0d1422")
        self.camera.depth_cue = 0.22
        rna = NucleicAcid.from_file(DATA / "1ehz.cif").center()
        rna.cartoon(bases="rings", backbone_radius=0.67, base_thickness=0.58)
        rna.select(polymer=True).set_color("#76b4ca")
        rna.select(ions=True).hide_atoms()
        loop = rna.select(residues=(32, 38))
        tail = rna.select(residues=(74, 76))
        loop.set_color("#ff9259")
        tail.set_color("#bfed6a")
        rna.rotate(-0.65, axis=(0, 1, 0)).rotate(0.49, axis=(0, 0, 1))
        c = self.camera
        c.theta, c.phi = -0.35, 0.13
        c.frame(loop, margin=1.06)
        c.set_focus(loop, fstop=9)
        self.add(rna)
        self.play(c.animate.orbit(0.51, -0.18), run_time=2)
        self.play(Focus(c, rna, margin=0.86), FocusPull(c, rna, fstop=14), run_time=3)
        self.play(c.animate.orbit(0.8, 0.28), run_time=2)
        self.play(Focus(c, tail, margin=1.66), FocusPull(c, tail, fstop=15), run_time=3)
        self.play(c.animate.orbit(0.58, -0.31), run_time=2)
