"""Eighteen steps (Built peptide).

Wind the first half of a short alanine chain into a helix. Follow the boundary between the
extended and helical segments as the second half turns.
"""

from proteinmotion import Colorize, Protein, ProteinScene, SetTorsions, StudioLook
from proteinmotion.math3d import color


class Stride(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.build("AAAAAAAAAAAAAAAAAA", "strand").cartoon(color="#6390bd")
        c = self.camera
        p.select(atoms=["C", "CA", "N", "O"]).show_atoms()
        c.theta, c.phi = -0.3, 0.16
        c.frame(p, margin=0.86, screen_position=(0.5, 0.5))
        self.add(p)

        for block, shade in (((1, 9), "#42cabb"), ((10, 18), "#ff9965")):
            part = p.select(residues=block)
            self.play(Colorize(part, shade), run_time=1)
            self.play(SetTorsions(part, conformation="helix", stagger=0.65), run_time=3.7)
            self.focus(p, margin=0.93, run_time=1.7)
        self.play(c.animate.orbit(1.5), run_time=3)
