const TAB_SESSION_ID: string =
  typeof crypto !== 'undefined' && typeof crypto.randomUUID === 'function'
    ? crypto.randomUUID()
    : `tab_${Math.random().toString(36).slice(2, 12)}`;

function getToken(): string {
  const meta = document.querySelector('meta[name="seqclone-token"]');
  return meta?.getAttribute('content') ?? '';
}

function authHeaders(extra: Record<string, string> = {}): Record<string, string> {
  const tok = getToken();
  return {
    'X-SeqClone-Session': TAB_SESSION_ID,
    ...(tok ? { 'X-SeqClone-Token': tok } : {}),
    ...extra,
  };
}

async function apiJson<T>(url: string, init?: RequestInit): Promise<T> {
  const resp = await fetch(url, {
    ...init,
    headers: {
      'Content-Type': 'application/json',
      ...authHeaders(),
      ...(init?.headers as Record<string, string> | undefined),
    },
  });
  if (!resp.ok) {
    const body = await resp.text();
    let msg = body;
    try {
      msg = JSON.parse(body).detail || body;
    } catch {
      /* ignore */
    }
    throw new Error(msg || `HTTP ${resp.status}`);
  }
  return (await resp.json()) as T;
}

export const seqcloneApi = {
  getCatalog: () => apiJson<any>('/api/catalog'),
  getSample: async (name: string): Promise<string> => {
    const resp = await fetch(`/api/sample/${encodeURIComponent(name)}`, { headers: authHeaders() });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  analyzeMsa: (body: { text: string; fmt?: string; secondary_structure?: string | null; max_preview_sequences?: number }) =>
    apiJson<any>('/api/msa/analyze', { method: 'POST', body: JSON.stringify(body) }),
  benchmarkMsa: (num_sequences = 10000, length = 120) =>
    apiJson<any>('/api/msa/benchmark', { method: 'POST', body: JSON.stringify({ num_sequences, length }) }),
  renderEspriptSvg: (body: { title?: string; block_width?: number; max_sequences?: number; show_plm_tracks?: boolean }) =>
    apiJson<{ svg: string }>('/api/msa/espript-svg', { method: 'POST', body: JSON.stringify(body) }),
  figmolLink: (chain: string, residue_seq: number, structure_path?: string | null) =>
    apiJson<any>('/api/msa/figmol-link', { method: 'POST', body: JSON.stringify({ chain, residue_seq, structure_path: structure_path ?? null }) }),
  numberAntibody: (sequence: string, scheme: 'imgt' | 'chothia' | 'kabat' = 'imgt') =>
    apiJson<any>('/api/antibody/number', { method: 'POST', body: JSON.stringify({ sequence, scheme }) }),
  buildTree: (msa_text?: string | null, max_taxa = 60) =>
    apiJson<any>('/api/phylo/tree', { method: 'POST', body: JSON.stringify({ msa_text: msa_text ?? null, max_taxa }) }),
  evalPrimer: (sequence: string) =>
    apiJson<any>('/api/cloning/primer-eval', { method: 'POST', body: JSON.stringify({ sequence }) }),
  designPrimers: (insert_dna: string, target_tm = 60.0) =>
    apiJson<any>('/api/cloning/primers', { method: 'POST', body: JSON.stringify({ insert_dna, target_tm }) }),
  batchClone: (body: {
    fasta_text: string;
    host: string;
    vector_id: string;
    assembly_method: 'golden_gate_bsai' | 'golden_gate_bsmbi' | 'gibson';
    fusion_tag: string;
    target_tm?: number;
  }) => apiJson<any>('/api/cloning/batch', { method: 'POST', body: JSON.stringify(body) }),
  importSnapgene: async (file: File): Promise<any> => {
    const fd = new FormData();
    fd.append('file', file);
    const resp = await fetch('/api/cloning/import-dna', { method: 'POST', headers: authHeaders(), body: fd });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.json();
  },
  orderPlate: (body: { plate_format: 96 | 384; fill_order?: 'row' | 'col'; vendor: 'twist' | 'idt'; plate_name?: string }) =>
    apiJson<any>('/api/order/plate', { method: 'POST', body: JSON.stringify(body) }),
  vendorCheck: (body: { vendor: 'twist' | 'idt'; constructs: Array<{ id: string; sequence: string }>; oauth_token?: string; dry_run?: boolean }) =>
    apiJson<any>('/api/order/vendor-check', { method: 'POST', body: JSON.stringify(body) }),
};
