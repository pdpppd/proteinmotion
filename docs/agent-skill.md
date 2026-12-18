# Use with an AI agent

The ProteinMotion Movies skill helps an agent create and review molecular videos. From 0.16.1 it uses headless Preview sheets for fast iteration, Base for shaded exports and Cinematic for ray-traced light and focus pulls. It covers scene timing, representations, residue colors, labels, camera movement, trajectories, morphs, and interaction measurements. It includes a starter script and a ubiquitin structure.

Use the skill with an AI agent that can read local files and run Python commands. Agents with skill support can load it from their skills directory. Other agents can read `SKILL.md` directly.

[Skill source](https://github.com/pdpppd/proteinmotion/tree/main/skills/proteinmotion-movies) · [Download the 0.16.1 skill ZIP](https://github.com/pdpppd/proteinmotion/releases/download/v0.16.1/proteinmotion-movies-0.16.1.zip)

## Install the skill

First, [install ProteinMotion](getting-started.md). Then choose the full destination folder for your agent:

```bash
proteinmotion install-skill --path /path/to/skills/proteinmotion-movies
```

Replace the path with a location your agent reads. You can also extract the ZIP there. Keep `SKILL.md`, `references/`, and `assets/` together so the relative links work. Follow your agent's instructions for loading a new skill.

For an agent that reads instructions directly, give it the path to `SKILL.md` and ask it to use those instructions for the task.

### Codex setup

The default destination is `${CODEX_HOME:-~/.codex}/skills/proteinmotion-movies`:

```bash
proteinmotion install-skill
```

Start a new Codex conversation, then use `$proteinmotion-movies` in your request. The included `agents/openai.yaml` supplies Codex display metadata; the instructions and examples are in the shared Markdown files.

### Update an existing installation

Upgrading the Python package updates the bundled skill. Refresh the installed copy separately. Review any edits to bundled files before using `--force`. For a pip installation and the default Codex location use

```bash
python -m pip install --upgrade "proteinmotion>=0.16.1"
proteinmotion install-skill --force
```

For another destination pass its existing path.

```bash
proteinmotion install-skill --path /path/to/skills/proteinmotion-movies --force
```

The installer keeps additional files you have added to the folder.

## Describe the video

Give the agent the input file paths and the feature you want to show. Include chain IDs, residue numbers, duration, and output size when relevant. Ask for both the video and its Python script.

For example, ask for a review before an expensive render.

> Use $proteinmotion-movies to make a 20-second tour. Show a Preview contact sheet and check callouts at the cutaway. Render the final movie in Cinematic with a focus pull toward the ligand.

Other examples include these requests.

> Use the ProteinMotion Movies skill to make a 15-second video from my PDB file. Show a cartoon, highlight chain A residues 35–48, add a label, then switch to ball-and-stick.

> Animate my XTC trajectory. Keep the camera centered on residues 50–90 and show the distance between the two atoms I selected.

> Make a 20-second video of the heme pocket in my structure. Hide the glycerol, focus on the heme, and grow the side chains within 4 Å of it one residue at a time.

> Morph calmodulin into troponin C using contact-map matching. Fade unmatched residues, then rotate troponin C to show the final structure.

The skill instructs the agent to inspect the input structure, write a scene, render it, and check the framing and labels. It also explains how to describe interpolated states, inferred hydrogens, and approximate electrostatic calculations.

## Skill files

| File | Purpose |
|---|---|
| `SKILL.md` | Setup, scene creation, rendering, and review instructions |
| `references/rendering.md` | GPU selection, Preview, Base, Cinematic, focus and encoding |
| `references/torsions-and-secondary-structure.md` | Torsion angles, Ramachandran plots and DSSP |
| `references/animation.md` | Timing, styling, trajectories, and morphs |
| `references/ligands-and-side-chains.md` | Ligands, ions, side chains, and binding-site storyboards |
| `references/cutaways-and-threading.md` | Cutaways, depth tunnels, and threading animations |
| `references/annotations-and-interactions.md` | Labels, selectors, region tools, and measurements |
| `references/nucleic-acids.md` | DNA and RNA base styles, selections, and surfaces |
| `references/data-visualization.md` | Residue values, synchronized plots, and density maps |
| `assets/film.py` | Starter scene used by `proteinmotion init` |
| `assets/1ubq.cif` | Ubiquitin structure for the starter scene |
| `agents/openai.yaml` | Codex display metadata |
