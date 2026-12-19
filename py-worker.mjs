/* BioPython Academy — Pyodide module worker.
 * Started by index.html with:
 *   new Worker(new URL("./py-worker.mjs", document.baseURI), { type: "module" })
 *
 * Pyodide 0.314.x ships as an ES module (pyodide.mjs). Classic workers +
 * importScripts are no longer a supported bootstrap path.
 */

"use strict";

const PYODIDE_VERSION = "314.0.8";

// Primary CDN + fallbacks. Prepend a self-hosted base (e.g. "./vendor/pyodide/")
// if you later vendor Pyodide into the repo.
const CDN_BASES = [
  `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`,
  `https://fastly.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`,
  `https://gcore.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`
];

let pyodide = null;
let initializationPromise = null;
let busy = false;

function send(type, details = {}) {
  self.postMessage({ type, ...details });
}

async function loadPyodideModule() {
  let lastError = null;
  for (const base of CDN_BASES) {
    try {
      const mod = await import(`${base}pyodide.mjs`);
      if (mod && typeof mod.loadPyodide === "function") {
        return { loadPyodide: mod.loadPyodide, base };
      }
    } catch (error) {
      lastError = error;
      console.warn("[py-worker] CDN failed:", base, error);
    }
  }
  throw lastError || new Error("Pyodide could not be loaded from any CDN.");
}

async function initialize() {
  if (pyodide) return pyodide;

  if (!initializationPromise) {
    initializationPromise = (async () => {
      send("status", { message: "Downloading Python runtime…" });
      const { loadPyodide, base } = await loadPyodideModule();

      const runtime = await loadPyodide({ indexURL: base });

      send("status", { message: "Loading Biopython package…" });
      await runtime.loadPackage("biopython");

      runtime.setStdout({
        batched(text) {
          send("stdout", { text });
        }
      });
      runtime.setStderr({
        batched(text) {
          send("stderr", { text });
        }
      });

      pyodide = runtime;
      send("ready", {
        pythonVersion: runtime.runPython("import sys; sys.version.split()[0]"),
        biopythonVersion: runtime.runPython("import Bio; Bio.__version__")
      });
      return runtime;
    })().catch(error => {
      initializationPromise = null;
      throw error;
    });
  }

  return initializationPromise;
}

self.addEventListener("message", async event => {
  const data = event.data || {};
  if (data.type !== "run" || busy) return;

  busy = true;
  try {
    const runtime = await initialize();
    send("started");

    const result = await runtime.runPythonAsync(String(data.code ?? ""));
    if (result !== undefined && result !== null) {
      let value;
      try {
        value = typeof result.toString === "function"
          ? result.toString()
          : String(result);
      } finally {
        if (typeof result.destroy === "function") result.destroy();
      }

      if (value && value !== "None") {
        send("result", { text: value });
      }
    }
  } catch (error) {
    send("python-error", {
      text: error && error.message ? error.message : String(error)
    });
  } finally {
    busy = false;
    send("done");
  }
});

send("boot");