import { execSync } from 'node:child_process';
import { defineConfig } from 'vite';

// build id shown in the app footer and prefilled into bug reports: short commit + date (labile has no versions yet)
function buildId(): string {
  try {
    const sha = execSync('git rev-parse --short HEAD', { stdio: ['ignore', 'pipe', 'ignore'] }).toString().trim();
    const date = execSync('git log -1 --format=%cs', { stdio: ['ignore', 'pipe', 'ignore'] }).toString().trim();
    return `${sha} (${date})`;
  } catch { return 'unknown'; }
}

// GitHub Pages serves the project at /labile/; override with LABILE_BASE (e.g. '/' for a local static host).
export default defineConfig({
  root: 'app',
  define: { __LABILE_BUILD__: JSON.stringify(buildId()) },
  base: process.env.LABILE_BASE ?? '/labile/',
  build: { outDir: '../dist', emptyOutDir: true, target: 'es2022', chunkSizeWarningLimit: 1500 },
  worker: { format: 'es' },
  assetsInclude: ['**/*.wasm'],
  // the emscripten glue is already an ES module; pre-bundling it would break its import.meta.url lookups
  optimizeDeps: { exclude: ['../src/vendor/tblite/tblite.mjs'] },
  server: { port: 8790, strictPort: true },
  preview: { port: 8790, strictPort: true },
});
