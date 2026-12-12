"""Hemoglobin in two states (2DN2 · 2DN1).

Anchor one pair of subunits and watch the other pair turn. The motion interpolates between deoxy
and oxy crystal structures.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StructureMorph, StudioLook, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class OxygenShift(ProteinScene):
    renderer = "cinematic"
    look = StudioLook(lighting="soft", material="medium", effects="clean")
    trace = TraceOptions(samples=20, bounces=1, roughness=0.32, key=1.86, rim=2.65, sky=0.70, softness=0.34)

    def construct(self):
        self.background = color("#081424")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2dn2.cif").cartoon()
        q = Protein.from_file(DATA / "2dn1.cif", assembly="1").cartoon()
        q.select(resname="MBN").hide_atoms()
        for chain, shade in zip("ABCD", ("#8bb7d1", "#4d83b1", "#fe815a", "#ffc15e")):
            p.select(chain=chain, polymer=True).set_color(shade)
        fixed = p.select(chain=["A", "B"])
        p.center()
        self.add(p)
        c = self.camera
        c.theta, c.phi = 1.8, 0.18
        c.frame(p, margin=1.01)
        c.set_focus(p, fstop=14)
        self.play(c.animate.orbit(-0.61, 0.22), run_time=3)
        self.play(StructureMorph(p, q, align=fixed), c.animate.orbit(-0.22, -0.06).zoom(1.18), run_time=5)
        self.play(c.animate.orbit(-0.63, -0.28).zoom(1.16), run_time=3)
