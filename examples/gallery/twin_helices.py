"""Two helix handednesses (1BNA · 2DCG).

Compare the right-handed B-DNA dodecamer with a shorter left-handed Z-DNA duplex. The same
rotation is applied to both.
"""

from pathlib import Path

from proteinmotion import BaseStyle, NucleicAcid, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class TwinHelices(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1bna.cif").cartoon(bases="rings").center()
        c = self.camera

        q = NucleicAcid.from_file(DATA / "2dcg.cif").cartoon(bases="rings").center()
        q.select(resname="SPM").hide_atoms()
        q.select(ions=True).hide_atoms()
        for m, shift, shade in [(p, -26, "#4dcabd"), (q, 26, "#ff9763")]:
            m.select(polymer=True).set_color(shade)
            m.rotate(1.55, axis=(1, 0, 0)).shift((shift, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.735, screen_position=(0.5, 0.46))
        self.add(p, q)
        for name, x in (("B-DNA", 0.25), ("Z-DNA", 0.75)):
            self.add(Text(name, position=(x, 0.86), align="center", font_size=46))
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(BaseStyle(p, "slabs"), BaseStyle(q, "slabs"), run_time=1.7)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=5)
