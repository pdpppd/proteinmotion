"""The left-handed helix (2DCG).

A Z-DNA six-base-pair duplex turns past the lens. Follow the zigzag backbone to the two spermine
molecules, then pull focus onto one of them.
"""

from pathlib import Path

from proteinmotion import Focus, FocusPull, NucleicAcid, ProteinScene, StudioLook, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class LeftTurn(ProteinScene):
    renderer = "cinematic"
    look = StudioLook(lighting="soft", material="medium", effects="clean")
    trace = TraceOptions(samples=20, bounces=1, roughness=0.32, key=1.86, rim=2.65, sky=0.70, softness=0.34)

    def construct(self):
        self.background = color("#121427")
        self.camera.depth_cue = 0.22
        dna = NucleicAcid.from_file(DATA / "2dcg.cif").center()
        dna.cartoon(bases="rings", backbone_radius=0.74, base_thickness=0.64, atom_scale=0.36)
        dna.select(resname="DC").set_color("#60c3ed")
        dna.select(resname="DG").set_color("#ff956a")
        dna.select(resname="SPM", element="C").set_color("#fbd254")
        target = dna.select(resname="SPM", residues=15)
        dna.rotate(-0.68, axis=(0, 0, 1))
        self.add(dna)
        c = self.camera
        c.theta, c.phi = -0.62, 0.36
        c.frame(dna, margin=1.04)
        c.set_focus(dna.select(residues=3), fstop=15)
        self.play(c.animate.orbit(1.25, -0.47).zoom(1.3), run_time=4)
        self.play(Focus(c, target, margin=1.05), FocusPull(c, target, fstop=10), run_time=4)
        self.play(c.animate.orbit(-0.63, 0.27), run_time=3)
