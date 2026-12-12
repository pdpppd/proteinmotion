"""Reading three bases (1EHZ).

Find residues 34–36 of yeast phenylalanine tRNA. A ring view gives way to the atoms of this
anticodon triplet.
"""

from pathlib import Path

from proteinmotion import (
    BaseStyle,
    FadeOut,
    Focus,
    NucleicAcid,
    ProteinScene,
    SetOpacity,
    ShowAtoms,
    StudioLook,
    Text,
    Write,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class ReadingFrame(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1ehz.cif").cartoon(bases="rings").center()
        c = self.camera

        p.select(ions=True).hide_atoms()
        p.select(polymer=True).set_color("#6abacc")
        a = p.select(residues=(34, 36))
        a.set_color("#ffbe58")
        c.theta, c.phi = -0.47, 0.15
        c.frame(p, margin=1.11, screen_position=(0.67, 0.5))
        self.add(p)

        title = Text("Three bases", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("tRNA-Phe    /    1EHZ", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        self.play(Focus(c, a, margin=1.39, screen_position=(0.60, 0.48)), SetOpacity(~a, 0.25), run_time=2.5)

        note = a.callout("34 – 36", font_size=50, position=(0.065, 0.29), color="#ffd480")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)

        self.play(BaseStyle(p, "none"), ShowAtoms(a, residue_delay=0.35), run_time=2)
        self.play(c.animate.orbit(1.35, -0.27), run_time=3)
