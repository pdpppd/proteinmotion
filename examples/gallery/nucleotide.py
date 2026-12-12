"""The activator’s nucleotide (1CJK).

Isolate Gαs from the cyclase complex, then enter its nucleotide pocket. The model shows a bound
GTP analogue and a magnesium ion.
"""

from pathlib import Path

from proteinmotion import (
    FadeOut,
    Focus,
    Protein,
    ProteinScene,
    SetOpacity,
    ShowSideChains,
    StudioLook,
    Text,
    Write,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Nucleotide(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cjk.cif", chains="C").center().cartoon(color="#638ec9")
        c = self.camera

        p.select(resname="CL").hide_atoms()
        a = p.select(resname="GSP")
        a.filter(element="C").set_color("#ffb442")
        ion = p.select(resname="MG")
        ion.set_color("#78ff96")
        neighbors = p.select(polymer=True, within=3.7, of=a)
        c.theta, c.phi = c.clearest_view(a)
        c.frame(p, margin=1.13, screen_position=(0.67, 0.5))
        self.add(p)

        title = Text("The activator", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Gαs    /    1CJK", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        self.play(Focus(c, a | ion, margin=1.44), SetOpacity(~(a | ion | neighbors), 0.13), run_time=2.8)

        note = a.callout("GTP analogue", font_size=50, position=(0.065, 0.29), color="#ffd480")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)

        self.play(ShowSideChains(neighbors, residue_delay=0.05), c.animate.orbit(-0.4), run_time=2)
        self.play(c.animate.orbit(0.91, 0.24), run_time=3)
