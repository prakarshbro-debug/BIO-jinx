# Third-Party Licenses

BIO-jinx's own code is covered by [LICENSE](LICENSE) (BJ-PL-1.0). The components below belong to their respective authors and remain under their own licences, which BIO-jinx's licence does not override.

## Loaded at runtime (downloaded from jsDelivr / the Pyodide distribution)

| Component | Version | Licence | Source |
|---|---|---|---|
| Pyodide | 0.27.7 | MPL-2.0 | https://github.com/pyodide/pyodide |
| CPython (within Pyodide) | bundled | PSF-2.0 | https://github.com/python/cpython |
| Biopython | bundled with Pyodide 0.27.7 | Biopython License Agreement or BSD-3-Clause (varies by file) | https://github.com/biopython/biopython |
| pandas | bundled with Pyodide 0.27.7 | BSD-3-Clause | https://github.com/pandas-dev/pandas |
| NumPy | bundled with Pyodide 0.27.7 | BSD-3-Clause (includes other bundled notices) | https://github.com/numpy/numpy |
| python-dateutil | bundled with Pyodide 0.27.7 | Apache-2.0 / BSD-3-Clause | https://github.com/dateutil/dateutil |
| pytz | bundled with Pyodide 0.27.7 | MIT | https://github.com/stub42/pytz |
| six | bundled with Pyodide 0.27.7 | MIT | https://github.com/benjaminp/six |

## Python helper (`requirements.txt`)

| Component | Version | Licence |
|---|---|---|
| Biopython | >=1.83,<2 | Biopython License Agreement or BSD-3-Clause (varies by file) |

## Build and deployment tools (npm, development only)

These are used to build and deploy. The list comes from `package-lock.json` and includes optional platform-specific packages, not all of which are installed on every machine.

Direct: `@cloudflare/vite-plugin`, `vite`, `wrangler`

| Package | Version | Licence |
|---|---|---|
| @cloudflare/kv-asset-handler | 0.5.1 | MIT OR Apache-2.0 |
| @cloudflare/unenv-preset | 2.16.2 | MIT OR Apache-2.0 |
| @cloudflare/vite-plugin | 1.72.3 | MIT |
| @cloudflare/workerd-darwin-64 | 1.20261210.1 | Apache-2.0 |
| @cloudflare/workerd-darwin-64 | 1.20261217.1 | Apache-2.0 |
| @cloudflare/workerd-darwin-arm64 | 1.20261210.1 | Apache-2.0 |
| @cloudflare/workerd-darwin-arm64 | 1.20261217.1 | Apache-2.0 |
| @cloudflare/workerd-linux-64 | 1.20261210.1 | Apache-2.0 |
| @cloudflare/workerd-linux-64 | 1.20261217.1 | Apache-2.0 |
| @cloudflare/workerd-linux-arm64 | 1.20261210.1 | Apache-2.0 |
| @cloudflare/workerd-linux-arm64 | 1.20261217.1 | Apache-2.0 |
| @cloudflare/workerd-windows-64 | 1.20261210.1 | Apache-2.0 |
| @cloudflare/workerd-windows-64 | 1.20261217.1 | Apache-2.0 |
| @cloudflare/workers-types | 5.20261210.1 | MIT OR Apache-2.0 |
| @cloudflare/workers-types | 5.20261217.1 | MIT OR Apache-2.0 |
| @cloudflare/workers-utils | 0.66.0 | MIT OR Apache-2.0 |
| @cloudflare/workers-utils | 0.67.1 | MIT OR Apache-2.0 |
| @cspotcode/source-map-support | 0.8.1 | MIT |
| @emnapi/runtime | 1.11.3 | MIT |
| @esbuild/aix-ppc64 | 0.25.12 | MIT |
| @esbuild/aix-ppc64 | 0.28.2 | MIT |
| @esbuild/android-arm | 0.25.12 | MIT |
| @esbuild/android-arm | 0.28.2 | MIT |
| @esbuild/android-arm64 | 0.25.12 | MIT |
| @esbuild/android-arm64 | 0.28.2 | MIT |
| @esbuild/android-x64 | 0.25.12 | MIT |
| @esbuild/android-x64 | 0.28.2 | MIT |
| @esbuild/darwin-arm64 | 0.25.12 | MIT |
| @esbuild/darwin-arm64 | 0.28.2 | MIT |
| @esbuild/darwin-x64 | 0.25.12 | MIT |
| @esbuild/darwin-x64 | 0.28.2 | MIT |
| @esbuild/freebsd-arm64 | 0.25.12 | MIT |
| @esbuild/freebsd-arm64 | 0.28.2 | MIT |
| @esbuild/freebsd-x64 | 0.25.12 | MIT |
| @esbuild/freebsd-x64 | 0.28.2 | MIT |
| @esbuild/linux-arm | 0.25.12 | MIT |
| @esbuild/linux-arm | 0.28.2 | MIT |
| @esbuild/linux-arm64 | 0.25.12 | MIT |
| @esbuild/linux-arm64 | 0.28.2 | MIT |
| @esbuild/linux-ia32 | 0.25.12 | MIT |
| @esbuild/linux-ia32 | 0.28.2 | MIT |
| @esbuild/linux-loong64 | 0.25.12 | MIT |
| @esbuild/linux-loong64 | 0.28.2 | MIT |
| @esbuild/linux-mips64el | 0.25.12 | MIT |
| @esbuild/linux-mips64el | 0.28.2 | MIT |
| @esbuild/linux-ppc64 | 0.25.12 | MIT |
| @esbuild/linux-ppc64 | 0.28.2 | MIT |
| @esbuild/linux-riscv64 | 0.25.12 | MIT |
| @esbuild/linux-riscv64 | 0.28.2 | MIT |
| @esbuild/linux-s390x | 0.25.12 | MIT |
| @esbuild/linux-s390x | 0.28.2 | MIT |
| @esbuild/linux-x64 | 0.25.12 | MIT |
| @esbuild/linux-x64 | 0.28.2 | MIT |
| @esbuild/netbsd-arm64 | 0.25.12 | MIT |
| @esbuild/netbsd-arm64 | 0.28.2 | MIT |
| @esbuild/netbsd-x64 | 0.25.12 | MIT |
| @esbuild/netbsd-x64 | 0.28.2 | MIT |
| @esbuild/openbsd-arm64 | 0.25.12 | MIT |
| @esbuild/openbsd-arm64 | 0.28.2 | MIT |
| @esbuild/openbsd-x64 | 0.25.12 | MIT |
| @esbuild/openbsd-x64 | 0.28.2 | MIT |
| @esbuild/openharmony-arm64 | 0.25.12 | MIT |
| @esbuild/openharmony-arm64 | 0.28.2 | MIT |
| @esbuild/sunos-x64 | 0.25.12 | MIT |
| @esbuild/sunos-x64 | 0.28.2 | MIT |
| @esbuild/win32-arm64 | 0.25.12 | MIT |
| @esbuild/win32-arm64 | 0.28.2 | MIT |
| @esbuild/win32-ia32 | 0.25.12 | MIT |
| @esbuild/win32-ia32 | 0.28.2 | MIT |
| @esbuild/win32-x64 | 0.25.12 | MIT |
| @esbuild/win32-x64 | 0.28.2 | MIT |
| @img/colour | 1.1.0 | MIT |
| @img/sharp-darwin-arm64 | 0.35.5 | Apache-2.0 |
| @img/sharp-darwin-x64 | 0.35.5 | Apache-2.0 |
| @img/sharp-freebsd-wasm32 | 0.35.5 | Apache-2.0 |
| @img/sharp-libvips-darwin-arm64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-darwin-x64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linux-arm | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linux-arm64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linux-ppc64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linux-riscv64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linux-s390x | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linux-x64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linuxmusl-arm64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-libvips-linuxmusl-x64 | 1.3.4 | LGPL-3.0-or-later |
| @img/sharp-linux-arm | 0.35.5 | Apache-2.0 |
| @img/sharp-linux-arm64 | 0.35.5 | Apache-2.0 |
| @img/sharp-linux-ppc64 | 0.35.5 | Apache-2.0 |
| @img/sharp-linux-riscv64 | 0.35.5 | Apache-2.0 |
| @img/sharp-linux-s390x | 0.35.5 | Apache-2.0 |
| @img/sharp-linux-x64 | 0.35.5 | Apache-2.0 |
| @img/sharp-linuxmusl-arm64 | 0.35.5 | Apache-2.0 |
| @img/sharp-linuxmusl-x64 | 0.35.5 | Apache-2.0 |
| @img/sharp-wasm32 | 0.35.5 | Apache-2.0 AND LGPL-3.0-or-later AND MIT |
| @img/sharp-webcontainers-wasm32 | 0.35.5 | Apache-2.0 |
| @img/sharp-win32-arm64 | 0.35.5 | Apache-2.0 AND LGPL-3.0-or-later |
| @img/sharp-win32-ia32 | 0.35.5 | Apache-2.0 AND LGPL-3.0-or-later |
| @img/sharp-win32-x64 | 0.35.5 | Apache-2.0 AND LGPL-3.0-or-later |
| @jridgewell/resolve-uri | 3.1.3 | MIT |
| @jridgewell/sourcemap-codec | 1.6.0 | MIT |
| @jridgewell/trace-mapping | 0.3.9 | MIT |
| @poppinss/colors | 4.1.6 | MIT |
| @poppinss/dumper | 0.6.5 | MIT |
| @poppinss/exception | 1.2.3 | MIT |
| @rollup/rollup-android-arm-eabi | 4.71.1 | MIT |
| @rollup/rollup-android-arm64 | 4.71.1 | MIT |
| @rollup/rollup-android-x64 | 4.71.1 | MIT |
| @rollup/rollup-darwin-arm64 | 4.71.1 | MIT |
| @rollup/rollup-darwin-x64 | 4.71.1 | MIT |
| @rollup/rollup-freebsd-arm64 | 4.71.1 | MIT |
| @rollup/rollup-freebsd-x64 | 4.71.1 | MIT |
| @rollup/rollup-linux-arm-gnueabihf | 4.71.1 | MIT |
| @rollup/rollup-linux-arm-musleabihf | 4.71.1 | MIT |
| @rollup/rollup-linux-arm64-gnu | 4.71.1 | MIT |
| @rollup/rollup-linux-arm64-musl | 4.71.1 | MIT |
| @rollup/rollup-linux-loong64-gnu | 4.71.1 | MIT |
| @rollup/rollup-linux-loong64-musl | 4.71.1 | MIT |
| @rollup/rollup-linux-ppc64-gnu | 4.71.1 | MIT |
| @rollup/rollup-linux-ppc64-musl | 4.71.1 | MIT |
| @rollup/rollup-linux-riscv64-gnu | 4.71.1 | MIT |
| @rollup/rollup-linux-riscv64-musl | 4.71.1 | MIT |
| @rollup/rollup-linux-s390x-gnu | 4.71.1 | MIT |
| @rollup/rollup-linux-x64-gnu | 4.71.1 | MIT |
| @rollup/rollup-linux-x64-musl | 4.71.1 | MIT |
| @rollup/rollup-openbsd-x64 | 4.71.1 | MIT |
| @rollup/rollup-openharmony-arm64 | 4.71.1 | MIT |
| @rollup/rollup-win32-arm64-msvc | 4.71.1 | MIT |
| @rollup/rollup-win32-ia32-msvc | 4.71.1 | MIT |
| @rollup/rollup-win32-x64-gnu | 4.71.1 | MIT |
| @rollup/rollup-win32-x64-msvc | 4.71.1 | MIT |
| @sindresorhus/is | 7.2.0 | MIT |
| @speed-highlight/core | 1.2.24 | CC0-1.0 |
| @types/estree | 1.0.11 | MIT |
| @types/node | 18.19.130 | MIT |
| @types/node | 26.6.12 | MIT |
| @types/node-fetch | 2.6.13 | MIT |
| @types/ws | 8.5.10 | MIT |
| @types/yargs | 17.0.24 | MIT |
| @types/yargs-parser | 21.0.3 | MIT |
| abort-controller | 3.0.0 | MIT |
| agentkeepalive | 4.6.0 | MIT |
| asynckit | 0.4.0 | MIT |
| call-bind-apply-helpers | 1.0.2 | MIT |
| chalk | 5.3.0 | MIT |
| cloudflare | 5.2.0 | Apache-2.0 |
| combined-stream | 1.0.8 | MIT |
| cookie | 1.1.1 | MIT |
| delayed-stream | 1.0.0 | MIT |
| detect-libc | 2.1.2 | Apache-2.0 |
| devtools-protocol | 0.0.1182435 | BSD-3-Clause |
| dotenv | 16.3.1 | BSD-2-Clause |
| dunder-proto | 1.0.1 | MIT |
| error-stack-parser-es | 1.0.5 | MIT |
| es-define-property | 1.0.1 | MIT |
| es-errors | 1.3.0 | MIT |
| es-object-atoms | 1.1.2 | MIT |
| es-set-tostringtag | 2.1.0 | MIT |
| esbuild | 0.25.12 | MIT |
| esbuild | 0.28.2 | MIT |
| event-target-shim | 5.0.1 | MIT |
| fdir | 6.5.0 | MIT |
| form-data | 4.0.7 | MIT |
| form-data-encoder | 1.7.2 | MIT |
| formdata-node | 4.4.1 | MIT |
| fsevents | 2.3.3 | MIT |
| function-bind | 1.1.2 | MIT |
| get-intrinsic | 1.3.0 | MIT |
| get-proto | 1.0.1 | MIT |
| gopd | 1.2.0 | MIT |
| has-symbols | 1.1.0 | MIT |
| has-tostringtag | 1.0.2 | MIT |
| hasown | 2.0.4 | MIT |
| humanize-ms | 1.2.1 | MIT |
| kleur | 4.1.5 | MIT |
| math-intrinsics | 1.1.0 | MIT |
| mime-db | 1.52.0 | MIT |
| mime-types | 2.1.35 | MIT |
| miniflare | 5.20261210.1 | MIT |
| miniflare | 5.20261217.0 | MIT |
| ms | 2.1.3 | MIT |
| nanoid | 3.3.20 | MIT |
| node-domexception | 1.0.0 | MIT |
| node-fetch | 2.7.0 | MIT |
| path-to-regexp | 6.3.0 | MIT |
| pathe | 2.0.3 | MIT |
| picocolors | 1.1.1 | ISC |
| picomatch | 4.0.7 | MIT |
| postcss | 8.5.35 | MIT |
| rollup | 4.71.1 | MIT |
| semver | 7.8.6 | ISC |
| sharp | 0.35.5 | Apache-2.0 |
| source-map-js | 1.3.0 | BSD-3-Clause |
| supports-color | 10.2.2 | MIT |
| tinyglobby | 0.2.17 | MIT |
| tr46 | 0.0.3 | MIT |
| tslib | 2.9.1 | 0BSD |
| undici | 8.13.1 | MIT |
| undici-types | 5.26.5 | MIT |
| undici-types | 8.9.0 | MIT |
| unenv | 2.0.0-rc.24 | MIT |
| vite | 6.4.6 | MIT |
| web-streams-polyfill | 4.0.0-beta.3 | MIT |
| webidl-conversions | 3.0.1 | BSD-2-Clause |
| whatwg-url | 5.0.0 | MIT |
| workerd | 1.20261210.1 | Apache-2.0 |
| workerd | 1.20261217.1 | Apache-2.0 |
| wrangler | 4.175.0 | MIT OR Apache-2.0 |
| wrangler | 4.176.1 | MIT OR Apache-2.0 |
| ws | 8.23.1 | MIT |
| youch | 4.1.0-beta.10 | MIT |
| youch-core | 0.3.3 | MIT |
| zod | 4.6.6 | MIT |

Full licence texts are available in each project's repository or installed package.
