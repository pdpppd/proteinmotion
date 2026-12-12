"""Three residues, one patch (2K39).

Watch Leu8, Ile44 and Val70 move together on the ubiquitin surface across a subset of NMR
conformations. Residue labels follow their anchors.
"""

from pathlib import Path

from proteinmotion import (
    FadeOut,
    Focus,
    PlayTrajectory,
    Protein,
    ProteinScene,
    SetOpacity,
    ShowSideChains,
    StudioLook,
    Text,
    Write,
    linear,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Trio(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2k39.cif").center().cartoon(color="#80cabb")
        c = self.camera

        core = p.select(residues=(1, 70), atoms="CA")
        p.trajectory = p.trajectory.aligned(indices=core.atom_indices)

        a = p.select(residues=[8, 44, 70])
        a.set_color("#ffb54e")
        c.theta, c.phi = c.clearest_view(a)
        c.frame(p, margin=1.04, screen_position=(0.67, 0.5))
        self.add(p)

        title = Text("A shared face", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Ubiquitin    /    2K39", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        labels = p.label_residues(residues=[8, 44, 70], font_size=45, color="#ffd48b")
        self.play(Focus(c, a, margin=1.37), ShowSideChains(a), SetOpacity(~a, 0.23), run_time=2.3)
        self.play(Write(labels), run_time=1.1)
        self.play(PlayTrajectory(p, start=5, end=40), c.animate.orbit(-0.54), run_time=6.5, rate_func=linear)
        self.play(FadeOut(labels), SetOpacity(~a, 1), Focus(c, p, margin=0.96), run_time=2.2)
