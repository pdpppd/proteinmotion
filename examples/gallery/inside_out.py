"""From the inside out (1PGA).

Start with the single tryptophan in protein G. Add a shell of neighboring residues, restore the
rest of the fold and finish at its surface.
"""

from pathlib import Path

from proteinmotion import (
    Focus,
    HideSideChains,
    Protein,
    ProteinScene,
    Representation,
    SetOpacity,
    ShowSideChains,
    StudioLook,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class InsideOut(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#4fb9b2")
        c = self.camera

        a = p.select(residues=43)
        shell = p.select(within=5, of=a, polymer=True) - a
        a.set_color("#ff9e53")
        a.show_atoms()
        (~a).set_opacity(0.025)
        c.theta, c.phi = c.clearest_view(a)
        c.frame(a, margin=1.23)
        self.add(p)
        self.play(c.animate.orbit(1.02, 0.18), run_time=2.6)
        self.play(SetOpacity(shell, 1), ShowSideChains(shell), Focus(c, a | shell, margin=0.93), run_time=3)
        self.play(c.animate.orbit(0.94, -0.4), run_time=2.5)
        self.play(
            SetOpacity(p, 1, scope="residues"), HideSideChains(shell), Focus(c, p, margin=1.1), run_time=2.2
        )
        self.play(Representation(p, "surface", kind="ses", grid_spacing=0.53), run_time=1.5)
        self.play(c.animate.orbit(0.93, 0.24), run_time=2.6)
