BioPython Academy — Pyodide worker fix

Files in this package:
- py-worker.mjs: new ES-module Web Worker that loads Pyodide 0.314.8 and Biopython which is really we are trying to work worth to use it. 
we are continuously working
- sw.js: updated app-shell service worker; cache version v4 includes py-worker.mjs.
- index-worker-patch.txt: exact changes needed in the existing index.html.

Repository placement:
Put py-worker.mjs, index.html and sw.js together in the repository root.

Important:
The GitHub repository update attempt was blocked by repository integration
permissions, so these files have not been committed to GitHub automatically.
You need to apply the index.html patch and upload the two replacement files.

The first run still requires an internet connection to download the Pyodide
runtime and Biopython package. The service worker caches the local worker file,
not the external Pyodide CDN runtime.
