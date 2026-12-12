"""Unwinding a helix (Built peptide).

Release an idealized 13-residue alanine helix into extended strand geometry. The torsion changes
are prescribed for illustration.
"""

from proteinmotion import Protein, ProteinScene, SetTorsions, StudioLook
from proteinmotion.math3d import color


class HelixRelease(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.build("AAAAAAAAAAAAA", "helix").cartoon(color="rainbow")
        p.select(atoms=["CA", "C", "N", "O"]).show_atoms()
        c = self.camera
        c.theta, c.phi = -0.45, 0.12
        c.frame(p, margin=1.06, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(c.animate.orbit(0.69), run_time=1.7)
        self.play(SetTorsions(p, conformation="strand", stagger=0.6), c.animate.zoom(0.49), run_time=5.2)
        self.focus(p, margin=0.92, run_time=1.5)
