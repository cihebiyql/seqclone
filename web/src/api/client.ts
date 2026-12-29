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
      const parsed = JSON.parse(body);
      msg = typeof parsed.detail === 'string' ? parsed.detail : JSON.stringify(parsed.detail || body);
    } catch {
      /* ignore */
    }
    throw new Error(msg || `HTTP ${resp.status}`);
  }
  return (await resp.json()) as T;
}

export const seqcloneApi = {
  getCatalog: (signal?: AbortSignal) => apiJson<any>('/api/catalog', { signal }),
  getSample: async (name: string, signal?: AbortSignal): Promise<string> => {
    const resp = await fetch(`/api/sample/${encodeURIComponent(name)}`, { headers: authHeaders(), signal });
    if (!resp.ok) throw new Error(await resp.text());
    return await resp.text();
  },
  analyzeMsa: (
    body: {
      text: string;
      fmt?: string;
      secondary_structure?: string | null;
      similarity_threshold?: number;
      max_preview_sequences?: number;
    },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/msa/analyze', { method: 'POST', body: JSON.stringify(body), signal }),
  benchmarkMsa: (num_sequences = 10000, length = 120, signal?: AbortSignal) =>
    apiJson<any>('/api/msa/benchmark', { method: 'POST', body: JSON.stringify({ num_sequences, length }), signal }),
  renderEspriptSvg: (
    body: {
      title?: string;
      block_width?: number;
      max_sequences?: number;
      show_plm_tracks?: boolean;
      msa_text?: string | null;
      secondary_structure?: string | null;
      similarity_threshold?: number | null;
    },
    signal?: AbortSignal,
  ) => apiJson<{ svg: string }>('/api/msa/espript-svg', { method: 'POST', body: JSON.stringify(body), signal }),
  figmolLink: (chain: string, residue_seq: number, structure_path?: string | null, signal?: AbortSignal) =>
    apiJson<any>('/api/msa/figmol-link', {
      method: 'POST',
      body: JSON.stringify({ chain, residue_seq, structure_path: structure_path ?? null }),
      signal,
    }),
  numberAntibody: (sequence: string, scheme: 'imgt' | 'chothia' | 'kabat' = 'imgt', signal?: AbortSignal) =>
    apiJson<any>('/api/antibody/number', { method: 'POST', body: JSON.stringify({ sequence, scheme }), signal }),
  humanizeAntibody: (
    body: { sequence: string; name?: string; target_germline?: string | null; preserve_vhh_hallmarks?: boolean },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/antibody/humanize', { method: 'POST', body: JSON.stringify(body), signal }),
  buildTree: (
    msa_text?: string | null,
    max_taxa = 60,
    method: 'nj' | 'upgma' = 'nj',
    wetlab_text?: string | null,
    signal?: AbortSignal,
    bootstrap_replicates = 0,
  ) =>
    apiJson<any>('/api/phylo/tree', {
      method: 'POST',
      body: JSON.stringify({
        msa_text: msa_text ?? null,
        max_taxa,
        method,
        wetlab_text: wetlab_text ?? null,
        bootstrap_replicates,
      }),
      signal,
    }),
  exportFigmolAnnotations: (
    body: {
      chain?: string;
      auth_seq_offset?: number;
      construct_id?: string;
      sequence?: string | null;
      include_msa?: boolean;
      include_humanization?: boolean;
    },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/bridge/figmol-annotations', { method: 'POST', body: JSON.stringify(body), signal }),
  ingestWetlabOverlay: (
    body: { text: string; sequence_ids?: string[]; plate_map?: any },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/msa/wetlab-overlay', { method: 'POST', body: JSON.stringify(body), signal }),
  assembleMultipart: (
    body: {
      parts: Array<{ name: string; role: string; seq_type: 'dna' | 'protein'; sequence: string }>;
      method: 'golden_gate_bsai' | 'golden_gate_bsmbi' | 'gibson';
      host: string;
      assembly_name: string;
      gibson_overlap_bp?: number;
      target_tm?: number;
    },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/cloning/multipart', { method: 'POST', body: JSON.stringify(body), signal }),
  evalPrimer: (sequence: string, signal?: AbortSignal) =>
    apiJson<any>('/api/cloning/primer-eval', { method: 'POST', body: JSON.stringify({ sequence }), signal }),
  designPrimers: (insert_dna: string, target_tm = 60.0, signal?: AbortSignal) =>
    apiJson<any>('/api/cloning/primers', { method: 'POST', body: JSON.stringify({ insert_dna, target_tm }), signal }),
  batchClone: (
    body: {
      fasta_text: string;
      host: string;
      vector_id: string;
      assembly_method: 'golden_gate_bsai' | 'golden_gate_bsmbi' | 'gibson';
      fusion_tag: string;
      target_tm?: number;
    },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/cloning/batch', { method: 'POST', body: JSON.stringify(body), signal }),
  importSnapgene: async (file: File, signal?: AbortSignal): Promise<any> => {
    const fd = new FormData();
    fd.append('file', file);
    const resp = await fetch('/api/cloning/import-dna', { method: 'POST', headers: authHeaders(), body: fd, signal });
    if (!resp.ok) {
      const txt = await resp.text();
      try {
        throw new Error(JSON.parse(txt).detail || txt);
      } catch {
        throw new Error(txt || `HTTP ${resp.status}`);
      }
    }
    return await resp.json();
  },
  getSangerDemo: (signal?: AbortSignal) => apiJson<any>('/api/cloning/sanger-demo', { signal }),
  parseAb1: async (file: File, qCutoff = 20, signal?: AbortSignal): Promise<any> => {
    const fd = new FormData();
    fd.append('file', file);
    const resp = await fetch(`/api/cloning/parse-ab1?q_cutoff=${encodeURIComponent(String(qCutoff))}`, {
      method: 'POST',
      headers: authHeaders(),
      body: fd,
      signal,
    });
    if (!resp.ok) {
      const txt = await resp.text();
      try {
        throw new Error(JSON.parse(txt).detail || txt);
      } catch {
        throw new Error(txt || `HTTP ${resp.status}`);
      }
    }
    return await resp.json();
  },
  verifySanger: (
    body: {
      reads_text?: string | null;
      reads?: any[] | null;
      expected_constructs?: any[] | null;
      expected_text?: string | null;
      plate_format?: 96 | 384;
      plate_name?: string;
      q_cutoff?: number;
    },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/cloning/verify-sanger', { method: 'POST', body: JSON.stringify(body), signal }),
  orderPlate: (
    body: {
      plate_format: 96 | 384;
      fill_order?: 'row' | 'col';
      vendor: 'twist' | 'idt';
      plate_name?: string;
      strict?: boolean;
      constructs?: any[];
      vector_name?: string;
    },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/order/plate', { method: 'POST', body: JSON.stringify(body), signal }),
  vendorCheck: (
    body: { vendor: 'twist' | 'idt'; constructs: Array<{ id: string; sequence: string }>; oauth_token?: string; dry_run?: boolean },
    signal?: AbortSignal,
  ) => apiJson<any>('/api/order/vendor-check', { method: 'POST', body: JSON.stringify(body), signal }),
};
