"""A single side-chain pivot (1PGA).

Turn the first side-chain torsion of Trp43 in protein G. The full rotation illustrates an axis
and can intersect neighboring atoms.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, RotateTorsions, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class ChiOne(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#6fa8bc")
        c = self.camera

        w = p.select(residues=43)
        w.show_atoms()
        w.set_color("#fcbb60")
        (~w).set_opacity(0.15)
        c.theta, c.phi = c.clearest_view(w)
        c.frame(w, margin=1.05)
        self.add(p)
        flag = w.torsion_marker("chi1", radius=1.6, color="#92e9ce")
        self.play(Write(flag), run_time=1.2)
        self.play(RotateTorsions(w, chi1=360), c.animate.orbit(0.56), run_time=5.6)
