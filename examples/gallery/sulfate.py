"""The sulfate neighbor (1NCX).

Look beyond the two cadmium sites of troponin C. The side chains surrounding sulfate appear in
isolation.
"""

from pathlib import Path

from proteinmotion import Focus, Protein, ProteinScene, SetOpacity, ShowSideChains, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Sulfate(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ncx.cif", chains="A").center().cartoon(color="#a797d1")
        c = self.camera

        guest = p.select(resname="SO4")
        shell = p.select(polymer=True, within=4.2, of=guest)
        guest.set_color("#ffbd55")
        shell.set_color("#aecddd")
        shell.filter(element="O").set_color("#ff586b")
        c.theta, c.phi = c.clearest_view(guest)
        c.frame(p, margin=1.04)
        self.add(p)
        self.play(Focus(c, shell | guest, margin=0.94), run_time=2.4)
        self.play(SetOpacity(~(shell | guest), 0.14), ShowSideChains(shell, residue_delay=0.05), run_time=1.7)
        self.play(c.animate.orbit(-1.2, 0.16).zoom(1.14), run_time=3.5)
