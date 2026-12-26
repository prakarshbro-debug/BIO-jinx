# Third-party licenses and credits

BIO-jinx's own source code is covered by the `LICENSE` file in this repository.
This file lists the third-party software, data and published methods that the app
loads or implements. It is a good-faith inventory, not legal advice. Update it
whenever you add, remove or re-pin a component.

**What is and is not bundled**

- The files in this repository (`index.html`, `bio-extra.js`, `sw.js`, the web
  manifest and icons) contain no third-party JavaScript libraries, web fonts or
  stylesheets. The page uses system fonts.
- The Python console and Pandas data lab download Pyodide, Biopython, pandas and
  their dependencies from the jsDelivr CDN on first use. They are loaded
  unmodified and are not copied into this repository. The service worker caches
  them in the visitor's browser only.
- Structure data (PDB files and AlphaFold models) is fetched from the data
  providers only when a user presses a Fetch button. It is not stored on the
  BIO-jinx host.

If you ever copy Pyodide or any package below into this repository, or modify
it, add its full license text next to it and keep its copyright notices.

## Software loaded at run time

Exact versions are whichever ones `py-worker.mjs` requests. Record them here
when you pin them.

| Component | Used for | License | Where to read it |
| --- | --- | --- | --- |
| Pyodide (CPython compiled to WebAssembly) | Python console runtime | MPL-2.0 | https://github.com/pyodide/pyodide |
| Biopython | Biopython modules in the Python console | Biopython License Agreement or BSD 3-Clause (dual) | https://github.com/biopython/biopython/blob/master/LICENSE.rst |
| pandas | Pandas data lab, Python console | BSD 3-Clause | https://github.com/pandas-dev/pandas/blob/main/LICENSE |
| NumPy (pandas dependency) | Numerical arrays inside pandas | BSD 3-Clause | https://github.com/numpy/numpy/blob/main/LICENSE.txt |
| python-dateutil, pytz, six (pandas dependencies) | Date handling inside pandas | Check each package's license in the Pyodide distribution | https://pyodide.org |
| CPython standard library (inside Pyodide) | Python language runtime | PSF License | https://docs.python.org/3/license.html |

## Data fetched on request

| Source | Used for | License and terms | Required credit |
| --- | --- | --- | --- |
| RCSB Protein Data Bank (https://www.rcsb.org) | PDB entries in the structure viewer | CC0 1.0 (public domain dedication) for archive data; see https://www.rcsb.org/pages/policies | Not required. Cite the PDB entry's primary publication when you publish results. |
| AlphaFold Protein Structure Database (EMBL-EBI and Google DeepMind, https://alphafold.ebi.ac.uk) | Predicted models fetched by UniProt ID | CC BY 4.0 | Required. Credit the AlphaFold Protein Structure Database and cite Jumper et al. 2021 and Varadi et al. 2022 (below). |

## Published tables and methods implemented in the app

These are scientific methods and published tables, not code copied from the
papers. Cite them when you use the matching BIO-jinx output in your own work.

- **BLOSUM62 substitution matrix** (mutation impact screener, protein
  alignment): Henikoff S, Henikoff JG. Amino acid substitution matrices from
  protein blocks. *Proc Natl Acad Sci USA* 1992;89(22):10915-10919.
- **Kyte-Doolittle hydropathy and GRAVY**: Kyte J, Doolittle RF. A simple
  method for displaying the hydropathic character of a protein. *J Mol Biol*
  1982;157(1):105-132.
- **Nearest-neighbour primer Tm**: SantaLucia J Jr. A unified view of polymer,
  dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc Natl
  Acad Sci USA* 1998;95(4):1460-1465.
- **Global alignment**: Needleman SB, Wunsch CD. *J Mol Biol* 1970;48(3):443-453.
- **Local alignment**: Smith TF, Waterman MS. *J Mol Biol* 1981;147(1):195-197.
- **Affine gap penalties**: Gotoh O. An improved algorithm for matching
  biological sequences. *J Mol Biol* 1982;162(3):705-708.
- **RNA base-pair maximisation** (Nussinov-style, no stacking energies):
  Nussinov R, Pieczenik G, Griggs JR, Kleitman DJ. *SIAM J Appl Math*
  1978;35(1):68-82.
- **AlphaFold**: Jumper J, et al. Highly accurate protein structure prediction
  with AlphaFold. *Nature* 2021;596:583-589. Varadi M, et al. AlphaFold Protein
  Structure Database: massively expanding the structural coverage of
  protein-sequence space with high-accuracy models. *Nucleic Acids Res*
  2022;50(D1):D439-D444.

## Maintenance checklist

1. Pin the Pyodide, Biopython and pandas versions in `py-worker.mjs` and write
   them in the table above.
2. Keep the "Credits and licenses" panel on the Overview page of `index.html`
   in step with this file.
3. Keep the `LICENSE` file for BIO-jinx itself at the repository root.
