"""Two sensors side by side (1CLL · 1NCX).

Turn calmodulin and troponin C together. The same drawing convention reveals how the positions
of the metal sites differ in the two structures.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Rotate, ShowSideChains, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class HingedMirror(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#56c2cf")
        c = self.camera

        q = Protein.from_file(DATA / "1ncx.cif").center().cartoon(color="#f49163")
        p.shift((-39, 0, 0))
        q.shift((39, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.75, screen_position=(0.5, 0.54))
        self.add(p, q)
        for m, x, name in [(p, 0.25, "Calmodulin"), (q, 0.75, "Troponin C")]:
            m.select(ions=True).set_color("#ffed80")
            self.add(Text(name, position=(x, 0.06), font_size=48, font="semibold", align="center"))
        self.play(Rotate(p, 2.1), Rotate(q, 2.1), run_time=4)
        a, b = [m.select(within=3, of=m.select(ions=True), polymer=True) for m in (p, q)]
        self.play(ShowSideChains(a), ShowSideChains(b), run_time=2)
        self.play(Rotate(p, 2.8), Rotate(q, 2.8), run_time=6)
