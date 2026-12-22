# BIO-jinx

A browser-based bioinformatics toolkit focused on coding and interactive tools:

- Python console powered by Pyodide, with Biopython and Pandas.
- CSV analysis using real Pandas DataFrames.
- In-app Linux-style file commands for the included FASTA and CSV fixtures.
- DNA/RNA analysis, overlapping motif search, and codon translation.
- FASTA/FASTQ parser with record, GC, and Phred-quality summaries.
- Colored 2D hydrophobic-polar protein-folding toy simulation.
- Animated overview particles and persistent color, theme, density, and motion settings.

The interface contains no course or lesson content. Tools are integrated into
the application code; no external sandbox service is used. The Pyodide runtime
and packages download from the CDN on first use, so Python requires an internet
connection for initial startup. The Linux-style terminal is implemented in the
app and reads bundled sample files. Protein folding is an educational lattice
model, not molecular dynamics or a real structure prediction.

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

## Deploy to Cloudflare Pages

Use `npm run build` as the build command and `dist` as the build output
directory. The Wrangler configuration declares the Pages output directory and
project name (`bio-jinx`). To deploy manually, authenticate Wrangler with
Cloudflare and run:

```sh
npm run deploy
```

This builds the app and runs `wrangler pages deploy dist --project-name=bio-jinx`.

## Install as a browser app

Open the deployed GitHub Pages or HTTPS site in Chrome, Edge, or another
supported browser. When the browser offers installation, use **Install app**
in the header or the browser's install menu. The app can then open in its own
window and works from the app launcher.

The GitHub Actions workflow builds and publishes the app to GitHub Pages when
changes are pushed to `main`. In a supported browser, use the app's **Install**
button or the browser menu. On iPhone or iPad, use **Share → Add to Home Screen**.

The standalone `biojinx` module also provides FASTA/FASTQ parsing,
sequence summaries, motif search, and an optional NCBI BLAST helper. Install
Biopython in your Python environment to use it:

```sh
python -m pip install biopython
python biojinx.py --help
```
