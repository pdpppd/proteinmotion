"""Backbone stitches (1PGA).

Trace hydrogen bonds donated by residues 23–36 in protein G. The model estimates backbone
hydrogen positions and draws the contacts in gold.
"""

from pathlib import Path

from proteinmotion import HydrogenBonds, Protein, ProteinScene, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Stitches(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().ball_and_stick(atom_scale=0.26, bond_radius=0.11)
        helix = p.select(residues=(23, 36))
        (~helix).set_opacity(0.04)
        (helix - p.select(atoms=["N", "C", "O", "CA"])).set_opacity(0.16)
        bonds = HydrogenBonds(p, donors=helix.filter(atoms="N"), hydrogens="backbone")
        paths = bonds.highlight(mode="3d", color="#ffbd37", dash_count=5, radius=0.14)
        c = self.camera
        c.theta, c.phi = -1.2, 0.4
        c.frame(helix, margin=0.78, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(Write(paths), c.animate.orbit(0.32), run_time=2)
        self.play(c.animate.orbit(2.3, -0.66).zoom(1.23), run_time=5.2)
