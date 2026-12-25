/** Client-side SVG allowlist sanitizer, safe local deep-link validator, and deferred Blob downloader. */

const ALLOWED_SVG_TAGS = new Set([
  'svg',
  'g',
  'rect',
  'circle',
  'ellipse',
  'line',
  'polyline',
  'polygon',
  'path',
  'text',
  'tspan',
  'defs',
  'clippath',
  'title',
]);

const ALLOWED_SVG_ATTRS = new Set([
  'xmlns',
  'id',
  'class',
  'width',
  'height',
  'viewbox',
  'x',
  'y',
  'x1',
  'y1',
  'x2',
  'y2',
  'cx',
  'cy',
  'r',
  'rx',
  'ry',
  'd',
  'points',
  'fill',
  'fill-opacity',
  'stroke',
  'stroke-width',
  'stroke-linecap',
  'stroke-linejoin',
  'stroke-opacity',
  'stroke-dasharray',
  'opacity',
  'font-family',
  'font-size',
  'font-weight',
  'text-anchor',
  'dominant-baseline',
  'transform',
]);

export function sanitizeSvgMarkup(rawSvg: string): string {
  if (!rawSvg || typeof DOMParser === 'undefined') return '';
  try {
    const parser = new DOMParser();
    const doc = parser.parseFromString(rawSvg, 'image/svg+xml');
    if (doc.querySelector('parsererror')) return '';
    const root = doc.documentElement;
    if (!root || root.tagName.toLowerCase() !== 'svg') return '';

    const walk = (el: Element): void => {
      const children = Array.from(el.children);
      for (const child of children) {
        if (!ALLOWED_SVG_TAGS.has(child.tagName.toLowerCase())) {
          child.remove();
          continue;
        }
        walk(child);
      }
      for (const attr of Array.from(el.attributes)) {
        const name = attr.name.toLowerCase();
        const val = attr.value.trim();
        if (name.startsWith('on') || !ALLOWED_SVG_ATTRS.has(name)) {
          el.removeAttribute(attr.name);
          continue;
        }
        if (/javascript:|data:|expression\s*\(|url\s*\(/i.test(val)) {
          el.removeAttribute(attr.name);
        }
      }
    };

    walk(root);
    return new XMLSerializer().serializeToString(root);
  } catch {
    return '';
  }
}

export function safeLocalDeepLink(rawUrl: string | undefined | null): string | null {
  if (!rawUrl) return null;
  try {
    const parsed = new URL(rawUrl);
    if (parsed.protocol !== 'http:' && parsed.protocol !== 'https:') return null;
    if (parsed.hostname !== '127.0.0.1' && parsed.hostname !== 'localhost') return null;
    return parsed.toString();
  } catch {
    return null;
  }
}

export function safeDownloadBlob(filename: string, content: string, mime = 'text/plain;charset=utf-8'): void {
  const blob = new Blob([content], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  window.setTimeout(() => URL.revokeObjectURL(url), 4000);
}
