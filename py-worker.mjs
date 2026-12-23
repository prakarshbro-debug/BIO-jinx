
let runtime;
let loading;

async function initialize() {
  if (runtime) return runtime;
  if (loading) return loading;

  loading = (async () => {
    self.postMessage({
      type: "status",
      message: "Downloading Python runtime..."
    });

    const { loadPyodide } = await import(
      "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.mjs"
    );

    const pyodide = await loadPyodide({
      indexURL: "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/"
    });

    pyodide.setStdout({
      batched: text =>
        self.postMessage({ type: "stdout", text })
    });

    pyodide.setStderr({
      batched: text =>
        self.postMessage({ type: "stderr", text })
    });

    self.postMessage({
      type: "status",
      message: "Loading Biopython and Pandas..."
    });

    await pyodide.loadPackage(["biopython", "pandas"]);

    runtime = pyodide;

    const pythonVersion = pyodide.runPython(
      "import sys; sys.version.split()[0]"
    );

    const biopythonVersion = pyodide.runPython(
      "import Bio; Bio.__version__"
    );

    const pandasVersion = pyodide.runPython(
      "import pandas; pandas.__version__"
    );

    self.postMessage({
      type: "ready",
      pythonVersion: String(pythonVersion),
      biopythonVersion: String(biopythonVersion),
      pandasVersion: String(pandasVersion)
    });

    return runtime;
  })();

  try {
    return await loading;
  } finally {
    loading = undefined;
  }
}

self.addEventListener("message", async event => {
  if (event.data?.type !== "run") return;

  self.postMessage({ type: "started" });

  try {
    const pyodide = await initialize();

    const result = await pyodide.runPythonAsync(
      event.data.code || ""
    );

    if (result !== undefined && result !== null) {
      self.postMessage({
        type: "result",
        text: String(result)
      });

      result.destroy?.();
    }

  } catch (error) {
    self.postMessage({
      type: "python-error",
      text: error?.message || String(error)
    });

  } finally {
    self.postMessage({ type: "done" });
  }
});
