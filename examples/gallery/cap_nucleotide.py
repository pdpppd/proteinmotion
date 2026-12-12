"""An ADP in the chamber wall (1AON).

Isolate chain A of GroEL. Trace the side chains within 4 Å of the deposited nucleotide in a
single subunit.
"""

from pathlib import Path

from proteinmotion import Focus, Protein, ProteinScene, SetOpacity, ShowSideChains, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class CapNucleotide(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1aon.cif", chains="A").center().cartoon(color="#50bbb2")
        c = self.camera

        guest = p.select(resname="ADP")
        shell = p.select(polymer=True, within=4, of=guest)
        guest.set_color("#ffac49")
        shell.set_color("#aecddd")
        shell.filter(element="O").set_color("#ff586b")
        c.theta, c.phi = c.clearest_view(guest)
        c.frame(p, margin=1.04)
        self.add(p)
        self.play(Focus(c, shell | guest, margin=0.92), run_time=2.4)
        self.play(SetOpacity(~(shell | guest), 0.14), ShowSideChains(shell, residue_delay=0.05), run_time=1.7)
        self.play(c.animate.orbit(1.37, 0.16).zoom(1.14), run_time=3.5)
