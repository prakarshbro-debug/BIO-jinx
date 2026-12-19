/* BioPython Academy — Pyodide module worker.
 * Must be started by index.html with new Worker(url, { type: "module" }).
 */
import { loadPyodide } from "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/pyodide.mjs";

"use strict";

const PYODIDE_BASE = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/";
let pyodide = null;
let initializationPromise = null;
let busy = false;

function send(type, details = {}) {
  self.postMessage({ type, ...details });
}

async function initialize() {
  if (pyodide) return pyodide;

  if (!initializationPromise) {
    initializationPromise = (async () => {
      send("status", { message: "Downloading Python runtime…" });
      const runtime = await loadPyodide({ indexURL: PYODIDE_BASE });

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
