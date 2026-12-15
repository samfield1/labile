import { defineConfig } from 'vite';

// GitHub Pages serves the project at /labile/; override with LABILE_BASE (e.g. '/' for a local static host).
export default defineConfig({
  root: 'app',
  base: process.env.LABILE_BASE ?? '/labile/',
  build: { outDir: '../dist', emptyOutDir: true, target: 'es2022', chunkSizeWarningLimit: 1500 },
  worker: { format: 'es' },
  assetsInclude: ['**/*.wasm'],
  // the emscripten glue is already an ES module; pre-bundling it would break its import.meta.url lookups
  optimizeDeps: { exclude: ['../src/vendor/tblite/tblite.mjs'] },
  server: { port: 8790, strictPort: true },
  preview: { port: 8790, strictPort: true },
});
