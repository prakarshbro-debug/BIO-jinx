BioPython Academy
=================

A static, browser-based learning course with 20 lessons, quizzes, local
progress saving, and an in-browser Python workspace powered by Pyodide.

Run locally
-----------

Serve this directory over HTTP (service workers do not work from file URLs):

    python3 -m http.server 8000

Open http://localhost:8000/ in a modern browser. The first Python run requires
an internet connection to download Pyodide and Biopython. The Python worker
tries the jsDelivr primary and mirror CDNs. Python code runs in a browser
worker; lesson progress, quiz answers and editor contents are saved only in
the current browser's local storage.

GitHub Pages
------------

To publish the static site, open the repository's Settings > Pages, choose
Deploy from a branch, select the main branch and the root folder, then save.
The configured project URL is:

    https://prakarshbro-debug.github.io/BIOPYTHON-Kit/

The site must be published over HTTPS for install and service-worker features.
The first runtime setup still needs network access; the service worker caches
the app shell, not the Pyodide CDN runtime.
Here we are trying our best 

Files
-----

- index.html: course content, quizzes, progress and Python workspace
- py-worker.mjs: ES-module worker that loads Pyodide 314.0.8 and Biopython
- biopython_toolkit.py: reusable FASTA/FASTQ parsing, DNA/RNA composition,
  motif-search and optional NCBI BLAST API helpers
- sw.js: app-shell service worker and cache version
- manifest.webmanifest and icon.svg: installable web-app metadata and icon

Python module
-------------

The standalone `biopython_toolkit.py` module requires Biopython. It can parse
FASTA/FASTQ files and report sequence length and GC percentage:

    python biopython_toolkit.py sequences.fasta --motif ATG

Its `blast_search()` function submits a query to NCBI BLAST over the network;
this is an explicit API call and is not run by the local analysis command.
