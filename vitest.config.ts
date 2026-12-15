import { defineConfig } from 'vitest/config';

// Engine tests run in node against golden fixtures (tests/goldens) from the Python reference.
export default defineConfig({
  test: {
    include: ['tests/**/*.test.ts'],
    environment: 'node',
    testTimeout: 120_000,
    pool: 'forks',
    poolOptions: { forks: { maxForks: 2, minForks: 1 } }, // WSL: keep local CPU use modest
  },
});
