# BIO-jinx
Here are conditions 
A browser-based bioinformatics toolkit focused on coding and interactive tools:
w
- Python console powered by Pyodide, with Biopython and Pandas.
- CSV analysis using real Pandas DataFrames.
- In-app Linux-style file commands for the included FASTA and CSV fixtures.
- DNA/RNA analysis, IUPAC-aware validation, reverse complement, overlapping motif search, and codon translation.
- Advanced sequence QC: IUPAC base counts, canonical-base GC%, ambiguity fraction, and Shannon entropy.
- Windowed GC-skew analysis with configurable window and step sizes.
- Six-frame, complete ATG-to-stop ORF screening with strand/frame, 1-based coordinates, protein translations, and CSV export. Ambiguous sequences are rejected for this operation.
- ya
- FASTA/FASTQ QC with read-length range, N50, duplicate identifiers, N counts, and FASTQ mean Phred plus Q20/Q30 fractions.
- Pandas data audit with dtypes, missingness, duplicate rows, unique counts, descriptive statistics, numeric correlations, and categorical counts.
- Biopython global pairwise-alignment example in the Python console.
- Seeded, iteration-configurable 2D hydrophobic-polar lattice search. This remains an educational toy model, not a structure predictor.
- Animated overview particles and persistent color, theme, density, and motion settings.
- Configurable global/local pairwise alignment in the browser (linear gap model), with a Biopython affine-gap helper in `biojinx.py`.
- Heuristic primer-pair candidate screening with explicit limitations; not a substitute for Primer3 or genome-wide specificity checks.
- Restriction-site mapping for 12 common enzymes with recognition and cut coordinates.
- Protein sequence profiling: estimated molecular mass, approximate pI, GRAVY, aliphatic index, and amino-acid composition in the browser; Biopython helper additionally calculates instability index and aromaticity.
- BLAST XML interpretation for hit identity, query coverage, E-value, and bit score. The browser tool reads existing NCBI XML and does not submit queries.
- Timestamped JSON research-report export combining available analysis outputs and settings. 

The interface contains no course or lesson content. Tools are integrated into
the application code; no external sandbox service is used. The Pyodide runtime
and packages download from the CDN on first use, so Python requires an internet
connection for initial startup. The Linux-style terminal is implemented in the
app and reads bundled sample files. Protein folding is an educational lattice model, not molecular dynamics or a real structure prediction. ORF calls are screening candidates, not gene annotations; sequence QC metrics do not establish sample quality on their own. The browser tools do not perform adapter trimming, read mapping, variant calling, differential expression, or validated clinical analysis.

## Research-tool scope and limitations

Pairwise browser alignment uses a linear gap penalty and is intended for small sequence comparisons (up to 500 symbols per sequence); the Python helper uses Biopython affine-gap alignment. Primer candidates use a fast Wallace-rule Tm approximation and basic sequence filters; validate them with Primer3, genome-wide specificity analysis, and wet-lab optimization before experimental use. Restriction maps cover a curated enzyme subset and do not model methylation or buffer conditions. Protein estimates assume an unmodified linear sequence. BLAST interpretation summarizes the supplied XML; hit similarity alone does not establish function or orthology.

## Run locally

Do not open `index.html` directly. The Python worker and service worker need
the app to be served over localhost. Install Node.js/npm, extract the ZIP, then
launch the included helper:

- Windows: double-click `start.bat`.
- macOS/Linux: run `./start.sh` from the extracted project directory.

The helper installs the declared npm dependencies if needed and opens the app
in your browser at the local Vite address.

```sh
npm install
npm start
```

Build the static app with `npm run build`.

## Install as a browser app

Open the deployed Cloudflare Pages HTTPS site in Chrome, Edge, or another
supported browser. When the browser offers installation, use **Install app**
in the header or the browser's install menu. The app can then open in its own
window and works from the app launcher.

GitHub Actions validates the production build and Python test suite on pushes and
pull requests. A successful push to `main` is then deployed to the Cloudflare Pages
project `bio-jinx`. Configure these GitHub Actions secrets before enabling automatic
deployment:

- `CLOUDFLARE_API_TOKEN`: a Cloudflare API token with **Account → Cloudflare Pages → Edit** permission.
- `CLOUDFLARE_ACCOUNT_ID`: the Cloudflare account ID that owns the Pages project.

The project must already exist in the same Cloudflare account. The workflow deploys
only after validation succeeds; pull requests and non-`main` branches are not
published to production. The separate dependency audit runs on dependency changes
and weekly. Tag a release as `v1.0.1` (for example) to create a clean source ZIP and
GitHub release.

In a supported browser, use the app's **Install** button or the browser menu. On
iPhone or iPad, use **Share → Add to Home Screen**.

The standalone `biojinx` module also provides FASTA/FASTQ parsing, sequence summaries, motif search, six-frame ORF screening, pairwise alignment, protein-property analysis, restriction-site mapping, BLAST XML parsing, and an optional NCBI BLAST submission helper. Install
the Python dependencies in your environment to use it:

```sh
python -m pip install -r requirements.txt
python biojinx.py --help
```

## Labs added in this version

- **Restriction lab:** 58 enzymes with ambiguity codes, linear or circular maps, fragment sizes, virtual gel, mutation-diagnostic enzyme finder, and site-specific query.
- **Mutation screener:** every single-letter change in a coding sequence, effect type, a transparent 0-100 heuristic score with adjustable weights, heatmap, top-10 list, CSV export, and a saved mutation library (browser storage, JSON import/export).
- **Gene and RNA lab:** six-frame translation, Kozak context, rough splice-site screening, codon usage, and base-pair-maximisation RNA folding (up to 300 nt).
- **Structure viewer:** loads PDB (RCSB) or AlphaFold models, or your own .pdb file, and shows a rotatable 3D C-alpha backbone, a 2D contact map, secondary structure, and a CSV dataset. It does not predict structures.

Scores and screens are for teaching and first-pass screening. Validate important results with established tools (Ensembl VEP, AlphaMissense, ViennaRNA, Primer3, NEBcutter).

## Build and deploy

Run `npm ci`, then `npm run build`. Files in `public/` are copied to `dist/` unchanged. Pushing to `main` deploys to Cloudflare through GitHub Actions, which needs the `CLOUDFLARE_API_TOKEN` repository secret.

## Licences

See [LICENSE](LICENSE) and [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).


## PROTEIN GALAXY

PROTEIN GALAXY is an integrated division within BIO-jinx. It connects the existing protein profile, hydropathy, structure viewer, 3D structure analysis, mutation screener and research-report tools through a dedicated division landing page.

### Current additions in this release
- Division landing page with six sections and navigation to existing protein capabilities.
- Folding & Dynamics comparison for user-supplied multi-MODEL PDB coordinate frames: frame-wise C-alpha RMSD to frame 1, radius of gyration, and per-position coordinate fluctuation summaries. Frames are not assigned a physical time scale; this does not run molecular dynamics.
- Stability & Mutation sequence-context screener: one-based substitution mapping, residue-class/polarity change and Kyte-Doolittle hydropathy delta, with JSON export. It does not predict ΔΔG or pathogenicity.
- Existing 3D Structure Analysis provides the initial structural-integrity workflow, including coarse Ramachandran analysis, Shrake–Rupley SASA, interaction candidates and C-alpha superposition. Its geometry checks are exploratory and are not a MolProbity/Phenix validation replacement.

### Planned, not yet implemented
Validated bond geometry and rotamer validation; trajectory formats beyond multi-MODEL PDB; hydrogen-bond persistence and conformational clustering; validated structure-aware ΔΔG estimation; full mmCIF support; integrated project-level shared identifiers and linked reports. Review all third-party software/model licences before commercial redistribution.
