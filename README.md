# CompChemX

CompChemX is the platform. CCX Draw is the 2D drawing tool, CCX Dock is the docking tool and CCX NMR Sim predicts NMR spectra and CCX NMR Read reads and processes NMR FIDs. CCX Protein views protein structure and builds homology models.

Browser-based chemistry tools. Static files only: no build step, no server code, nothing leaves the browser. Dark by default with an orange accent; every page has a light/dark switch that is remembered (`localStorage`, key `cp-theme`).

| Tool | Folder | What it does |
|---|---|---|
| Home | `index.html` | Landing page with a card for each tool |
| CCX Draw | `draw/` | 2D chemical structure editor: offline IUPAC names, SMILES in and out, 3D view |
| CCX Dock | `dock/` | Draw → 3D → minimise → define pocket → dock; kcal/mol or kJ/mol, pose images, score breakdown, seed repeats, drug-likeness. `dock/test/benchmark.js` redocks a list of complexes and reports pose success and score-versus-experiment correlation (see the header of the script) |
| CCX NMR Sim | `nmr/` | Draw → predicted 1H, 13C, DEPT-135, COSY, HSQC and HMBC spectra: shifts, multiplets, integrals, correlation tables, peak report, CSV and PNG export |
| CCX NMR Read | `nmrread/` | Bruker or JCAMP-DX FID, or Bruker 2D ser (acqus optional) → processed 1D spectrum or 2D contour map (FT, phasing, baseline, referencing), peaks, integrals, ACS-style report, expansions, solvent suppression, PDF, SVG and PNG export |
| CCX Protein | `protein/` | PDB file or ID → primary, secondary (DSSP-style) and tertiary structure, a molecular surface coloured by hydrophobicity or electrostatics, and template-based homology models (PDB download) |
| CCX Print | `print/` | PDB, SDF or a Dock pose → ligand in its bound pose → to-scale ball-and-stick model (single piece or Molymod-style kit) with colour schemes → printability checks → STL, 3MF, PLY, pose matrix |
| CCX Shape | `shape/` | Draw → Lewis structure with resonance, VSEPR geometry and shape, polarity, and a 3D electron-domain viewer |
| Changelog, Reference and Citation | `changelog/` | What changed (add an entry with every release), the references, and how to cite our work |
| Shared | `shared/` | `theme.js`, `nav.js`, `versions.js` and one copy of three.js r128 |

## Run locally

```
npm run serve        # or: python3 -m http.server 8000
```

Open http://localhost:8000. Pages must be served over http: opening files from disk will not work, because Dock loads Draw and its examples with `fetch`.

## Publish with GitHub Pages

See `PUBLISHING.md`. In short: upload the files through the GitHub website, then Settings → Pages → "Deploy from a branch" → `main` → `/ (root)`. `.nojekyll` is included. Links are relative, so it also works under `https://<user>.github.io/<repo>/`.

## Version numbers

The platform has one version number, in `shared/versions.js`. Add a matching entry to `changelog/index.html` with every release. The home page shows the number next to the title; individual tools carry none. Each tool is marked Stable or Beta on its home-page card (`status` in the `TOOLS` list in `index.html`).

## Adding a tool

1. Put it in its own folder with an `index.html`.
2. In `<head>` add `<script src="../shared/theme.js"></script>`; before `</body>` add `<script src="../shared/nav.js"></script>` (adds a "Home" link and, if the page has no theme button of its own, a theme switch).
3. Define colours as CSS variables with the dark values on `:root` and the light values on `:root[data-theme="light"]`.
4. Add an entry to `TOOLS` in the root `index.html`, and a version for it in `shared/versions.js` (the key is the folder name).

## Notes per tool

**CCX Draw** has offline IUPAC naming (`draw/iupac.js` is the source, inlined into `index.html`; rebuild the inlined copy if you edit it; tests in `draw/test/`), SMILES in and out (`draw/smilesin.js`, also inlined) and a 3D view (`draw/mol3d.js`, inlined, using three.js and `dock/chem.js` for the 3D model). It is your single-file editor, with three small edits: the theme is dark by default and shared (`cp-theme` instead of its own key), it repaints when another page changes the theme, and the palette is the shared one. If you replace `draw/index.html` with a newer version, re-apply those edits. Dock only needs the editor to keep exposing `molfile()`.

**CCX Dock** loads `../draw/index.html` into an iframe and reads the drawing through `molfile()`. Files: `chem.js` (molfile parsing, 3D build, UFF-style minimisation, conformer search), `dock.js` (Vina-style scoring, grid maps, Monte Carlo + BFGS, pocket detection), `viewer.js` (three.js viewer), `props.js` (drug-likeness: Lipinski, Veber, Egan, TPSA, MLOGP, ESOL, SwissADME-style radar; estimates only), `app.js` (interface, console, AutoDock-GPU job sheet), `data/` (1IEP example). Units are Å and kcal/mol (kJ/mol on request). The scoring terms and weights are AutoDock Vina's (unchanged since 1.0; 1.2.7 is the current release). Grid maps are used for the search, then every kept pose is re-optimised and scored with exact pair sums, because trilinear maps under-resolve the sharp gauss1 term and read about 7 % too weak. Checked against Vina 1.2.7 on 1IEP/imatinib: crystal pose -12.53 vs -12.51 kcal/mol, redock top -13.3 vs -13.26 kcal/mol (`dock/test/vina.test.js`). Scores are still estimates: receptor/ligand preparation and search differ from Vina's. Use it for exploration and ranking. Run `npm test` for the chemistry and docking tests.

**CCX Shape** loads `../draw/index.html` the same way and reads `molfile()`. `shape.js` is a plain, node-testable module (`node shape/test/shape.test.js`): molfile → graph with implicit hydrogens, Lewis lone pairs and formal charges, resonance by electron pushing, VSEPR tables, and a domain-repulsion 3D builder (ring systems use `dock/chem.js`). `viewer.js` is the three.js view and `app.js` the page. VSEPR is a model for main-group molecules: the angles are textbook-level, not computed, and transition-metal complexes are out of scope.

**CCX Protein** is a standalone page (no Draw). `pdb.js` parses and writes PDB and assigns secondary structure with the Kabsch and Sander hydrogen-bond rules; `align.js` is a BLOSUM62 Gotoh aligner; `homology.js` builds a model from a template chain; `surface.js` makes a Gaussian molecular surface (surface nets) with hydrophobicity and screened-Coulomb colouring; `cartoon.js` builds the ribbon mesh; `viewer.js` is the three.js view. All are plain modules that run in node: `node protein/test/protein.test.js`. The test structures in `protein/test/fixtures` come from the Biopython test suite.

**CCX NMR Sim** loads `../draw/index.html` the same way as Dock and reads `molfile()`. `nmr.js` is a plain, node-testable module (`node nmr/test/nmr.test.js`): molfile → graph, ring and aromaticity perception, symmetry classes, 1H/13C increment tables, first-order multiplets and the Lorentzian synthesis. `app.js` is the page. It is an empirical predictor (about ±0.3 ppm for 1H, ±5 ppm for 13C on ordinary organics); it does not do second-order effects, diastereotopic splitting or conformers.

## Third-party code

- three.js r128 (MIT), `shared/vendor/three.min.js`.
- Fonts (IBM Plex) load from Google Fonts.

## Licence

MIT for the code written for this repo, copyright Caleb Kam (see `LICENSE`). Third-party code keeps its own licence.

Saved drawings keep their old browser storage keys (`bondline.*`), so drawings made before the rename are still there.

## Renaming

Every product name is set in `shared/brand.js`. Change `platform` there to rename the whole platform (tool names follow, for example "NewName Draw"); change a word under `tools` to rename a tool. Pages, tab titles, the home cards, the changelog and the docking job sheet pick it up. Folder names (`draw/`, `dock/`), URLs and the keys in `shared/versions.js` stay as they are, so links do not break. The README, PUBLISHING.md and the old changelog entries are plain text and are not renamed automatically.
