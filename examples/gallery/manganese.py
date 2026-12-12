"""A metal near the RNA elbow (1EHZ).

Zoom to manganese 530 in yeast tRNA. Phosphate groups within 5 Å of this deposited ion appear
over the ladder model.
"""

from pathlib import Path

from proteinmotion import Focus, NucleicAcid, ProteinScene, ShowAtoms, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Manganese(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1ehz.cif").cartoon(bases="ladder").center()
        c = self.camera

        ion = p.select(resname="MN", residues=530)
        ion.set_color("#ffbe43")
        near = p.select(within=5, of=ion, atoms=["P", "OP1", "OP2", "O5'", "O3'"])
        c.theta, c.phi = c.clearest_view(ion)
        c.frame(p, margin=0.87)
        self.add(p)
        self.play(Focus(c, near | ion, margin=1.05), run_time=3)
        self.play(ShowAtoms(near), c.animate.orbit(-0.63), run_time=2.3)
        self.play(c.animate.orbit(-0.95, 0.34), run_time=2.5)
