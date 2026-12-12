"""A turn on the map (Built peptide).

Change ψ first, then φ at the center of an idealized alanine chain. Track the point on a
Ramachandran plot.
"""

from proteinmotion import FadeOut, Protein, ProteinScene, RamachandranPlot, SetTorsions, StudioLook, Write
from proteinmotion.math3d import color


class PhiPsi(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.build("AAAAAAAAA", "helix").cartoon()
        mid = p.select(residues=5)
        p.select(atoms=["N", "CA", "C", "O"]).show_atoms()
        mid.set_color("#ffc658")
        plot = RamachandranPlot(p, highlight=mid, position=(0.61, 0.16), size=(0.35, 0.67)).with_panel()
        c = self.camera
        c.theta, c.phi = 0.4, -0.11
        c.frame(p, margin=1.1, screen_position=(0.3, 0.5))
        self.add(p)

        self.add(plot)
        for angle, value in (("psi", 126), ("phi", -117)):
            flag = mid.torsion_marker(angle, radius=1.6, color="#ffb752")
            self.play(Write(flag), run_time=0.6)
            self.play(SetTorsions(mid, anchor="n", **{angle: value}), run_time=2.5)
            self.play(FadeOut(flag), run_time=0.6)
