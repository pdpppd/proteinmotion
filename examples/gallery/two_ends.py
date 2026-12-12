"""From end to end (1BNA).

Trace an entire DNA strand from C1 to G12, pausing at the A–T core of the duplex. End labels
follow the selected bases.
"""

from pathlib import Path

from proteinmotion import Colorize, FadeOut, Focus, NucleicAcid, ProteinScene, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class TwoEnds(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1bna.cif").cartoon(bases="rings").center()
        c = self.camera

        p.rotate(1.39, axis=(1, 0, 0)).rotate(-0.33, axis=(0, 0, 1))
        p.select(chain="A").set_color("#54d2cf")
        p.select(chain="B").set_color("#867fb9")
        c.theta, c.phi = 0.43, 0.2
        c.frame(p, margin=0.94, screen_position=(0.5, 0.5))
        self.add(p)

        for number, name in ((1, "C1"), (6, "A6"), (12, "G12")):
            base = p.select(chain="A", residues=number)
            label = base.callout(name, position=(0.075, 0.29), font_size=69, color="#ffe085")
            self.play(Colorize(base, "#ffaf4c"), Focus(c, base, margin=1.66), run_time=1.9)
            self.play(Write(label), run_time=0.75)
            self.play(c.animate.orbit(0.27), run_time=1.55)
            self.play(FadeOut(label), run_time=0.5)
        self.focus(p, margin=0.85, run_time=2)
