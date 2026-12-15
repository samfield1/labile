// Build id in the sign-off footer, and a bug-report link prefilled with it.
// labile has no version numbers yet; the commit is what a bug report needs.
declare const __LABILE_BUILD__: string;

export const BUILD: string = typeof __LABILE_BUILD__ === 'string' ? __LABILE_BUILD__ : 'unknown';

export function mountBuildInfo(): void {
  const id = document.getElementById('buildid');
  if (id) id.textContent = ` ${BUILD}`;
  const a = document.getElementById('reportbug') as HTMLAnchorElement | null;
  if (a) {
    const body = [
      '**What happened**', '', '',
      '**What you expected**', '', '',
      '**Steps to reproduce** (a SMILES or a saved xyz helps)', '', '',
      '---',
      `labile build: ${BUILD}`,
      `browser: ${navigator.userAgent}`,
    ].join('\n');
    a.href = `https://github.com/samfield1/labile/issues/new?body=${encodeURIComponent(body)}`;
  }
}
