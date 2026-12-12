"""A polyamine across DNA (2DCG).

Track one spermine molecule in Z-DNA. The slabs give way to atom detail around nucleotides
within 3.5 Å of the ligand.
"""

from pathlib import Path

from proteinmotion import (
    BaseStyle,
    FadeOut,
    Focus,
    NucleicAcid,
    ProteinScene,
    ShowAtoms,
    StudioLook,
    Text,
    Write,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Steps(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "2dcg.cif").cartoon(bases="slabs").center()
        c = self.camera

        a = p.select(resname="SPM", residues=15)
        a.filter(element="C").set_color("#ffc64b")
        neighbors = p.select(within=3.5, of=a, polymer=True)
        c.theta, c.phi = -1.33, 0.24
        c.frame(p, margin=1.2, screen_position=(0.66, 0.5))
        self.add(p)

        title = Text("A long reach", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Z-DNA    /    2DCG", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        note = a.callout("Spermine", font_size=50, position=(0.065, 0.29), color="#ffd480")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)

        self.play(
            Focus(c, neighbors | a, margin=1.09),
            BaseStyle(p, "none"),
            ShowAtoms(neighbors, residue_delay=0.16),
            run_time=3.5,
        )
        self.play(c.animate.orbit(1.75, -0.49), run_time=4)
