import React, { useEffect, useMemo, useRef, useState } from 'react';
import { AlertTriangle, CheckCircle2, Dna, Download, Layers, Plus, Trash2, Upload } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob, sanitizeSvgMarkup } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  batchRes: any | null;
  relayFasta?: { text: string; vectorId: string; host: string; nonce: number } | null;
  multipartPreset: Array<{ name: string; role: string; seq_type: 'dna' | 'protein'; sequence: string }> | null;
  onBatchCompleted: (res: any) => void;
}

const VECTOR_DEFAULT_HOST: Record<string, string> = {
  pET28a_gg: 'e_coli',
  pcDNA34_gg: 'human_hek293',
  pFUSE_Fc: 'human_hek293',
};

const FALLBACK_PRESET: Array<{ name: string; role: string; seq_type: 'dna' | 'protein'; sequence: string }> = [
  {
    name: 'hEF1_Promoter',
    role: 'promoter',
    seq_type: 'dna',
    sequence: 'CGTCACGCTGCGCGTAACCACCACACCCGCCGCGCTTAATGCGCCGCTACAGGGCGCGTCCCATTCGCCAGCCACC',
  },
  { name: 'IL2_Signal', role: 'signal_peptide', seq_type: 'protein', sequence: 'MYRMQLLSCIALSLALVTNS' },
  {
    name: 'VHH1_AntiEGFR',
    role: 'coding',
    seq_type: 'protein',
    sequence:
      'QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTVSS',
  },
  { name: 'G4S3_Linker', role: 'linker', seq_type: 'protein', sequence: 'GGGGSGGGGSGGGGS' },
  {
    name: 'VHH2_hIgG1_Fc',
    role: 'fc_tag',
    seq_type: 'protein',
    sequence:
      'EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSSRSDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPE',
  },
];

export function BatchCloningPanel({ lang, batchRes, relayFasta, multipartPreset, onBatchCompleted }: Props) {
  const [mode, setMode] = useState<'batch' | 'multipart'>('batch');
  const [fasta, setFasta] = useState('');
  const [host, setHost] = useState('e_coli');
  const [vectorId, setVectorId] = useState('pET28a_gg');
  const [assembly, setAssembly] = useState<'golden_gate_bsai' | 'golden_gate_bsmbi' | 'gibson'>('golden_gate_bsai');
  const [fusionTag, setFusionTag] = useState('c_his6');
  const [selectedIdx, setSelectedIdx] = useState(0);
  const [snapgeneInfo, setSnapgeneInfo] = useState<any | null>(null);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);

  // Multi-Part Seamless Assembly state (3-6 parts)
  const [mpName, setMpName] = useState('Bispecific_VHH_Fc');
  const [mpMethod, setMpMethod] = useState<'golden_gate_bsai' | 'golden_gate_bsmbi' | 'gibson'>('golden_gate_bsai');
  const [mpHost, setMpHost] = useState('human_hek293');
  const [mpParts, setMpParts] = useState<Array<{ name: string; role: string; seq_type: 'dna' | 'protein'; sequence: string }>>(
    multipartPreset ?? FALLBACK_PRESET,
  );
  const [mpRes, setMpRes] = useState<any | null>(null);

  const reqIdRef = useRef(0);

  useEffect(() => {
    if (!relayFasta) return;
    setMode('batch');
    setFasta(relayFasta.text);
    setVectorId(relayFasta.vectorId);
    setHost(relayFasta.host);
    setFusionTag('none');
  }, [relayFasta]);

  const handleVectorChange = (nextVec: string) => {
    setVectorId(nextVec);
    const defaultHost = VECTOR_DEFAULT_HOST[nextVec];
    if (defaultHost) setHost(defaultHost);
    if (nextVec === 'pFUSE_Fc' && (fusionTag.includes('c_his6') || fusionTag.includes('signal') || fusionTag.includes('pelb'))) {
      setFusionTag('none');
    }
  };

  const runBatch = async (overrideFasta?: string) => {
    const txt = (overrideFasta ?? fasta).trim();
    if (!txt) return;
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.batchClone({
        fasta_text: txt,
        host,
        vector_id: vectorId,
        assembly_method: assembly,
        fusion_tag: fusionTag,
      });
      if (reqId !== reqIdRef.current) return;
      onBatchCompleted(res);
      setSelectedIdx(0);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Batch cloning failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const runMultipart = async (overrideParts?: typeof mpParts) => {
    const useParts = overrideParts ?? mpParts;
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.assembleMultipart({
        parts: useParts,
        method: mpMethod,
        host: mpHost,
        assembly_name: mpName,
      });
      if (reqId !== reqIdRef.current) return;
      setMpRes(res);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Multi-part assembly failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const activeConstruct = batchRes?.constructs?.[selectedIdx] ?? null;
  const safePlasmidSvg = useMemo(
    () => (activeConstruct?.plasmid_svg ? sanitizeSvgMarkup(activeConstruct.plasmid_svg) : ''),
    [activeConstruct],
  );
  const safeMpSvg = useMemo(() => (mpRes?.plasmid_svg ? sanitizeSvgMarkup(mpRes.plasmid_svg) : ''), [mpRes]);

  const downloadAllGenbank = () => {
    if (!batchRes?.constructs?.length) return;
    const bundle = batchRes.constructs.map((c: any) => String(c.genbank || '').trimEnd()).join('\n') + '\n';
    safeDownloadBlob(`seqclone_${batchRes.vector_id}_${batchRes.count}_constructs.gb`, bundle);
  };

  return (
    <div className="space-y-4">
      <div className="flex flex-wrap items-center gap-1.5">
        <button
          data-testid="subtab-batch"
          onClick={() => setMode('batch')}
          className={`px-3.5 py-1.5 rounded-xl text-xs font-bold border transition cursor-pointer inline-flex items-center gap-1.5 ${
            mode === 'batch'
              ? 'bg-[#141518] text-white border-[#141518]'
              : 'bg-white text-[#4B4F58] border-black/10 hover:bg-[#F1EFE9]'
          }`}
        >
          <Dna className="w-3.5 h-3.5" />
          {lang === 'zh' ? '96/384 批量单片段克隆' : '96/384 Batch Single-Insert'}
        </button>
        <button
          data-testid="subtab-multipart"
          onClick={() => setMode('multipart')}
          className={`px-3.5 py-1.5 rounded-xl text-xs font-bold border transition cursor-pointer inline-flex items-center gap-1.5 ${
            mode === 'multipart'
              ? 'bg-[#0B6BCB] text-white border-[#0B6BCB]'
              : 'bg-white text-[#4B4F58] border-black/10 hover:bg-[#F1EFE9]'
          }`}
        >
          <Layers className="w-3.5 h-3.5" />
          {lang === 'zh' ? '3–6 片段多片段无缝组装 (MoClo / Gibson 双抗)' : '3–6 Part MoClo / Gibson Bispecific'}
        </button>
      </div>

      {mode === 'batch' ? (
        <>
          <div className="sc-card p-4 space-y-3">
            <div className="flex flex-wrap items-center justify-between gap-2">
              <div className="flex items-center gap-2">
                <Dna className="w-4 h-4 text-[#0B6BCB]" />
                <h2 className="text-sm font-bold text-[#141518]">
                  {lang === 'zh'
                    ? '96/384 批量克隆 · 密码子排雷 · 净室 MIT SantaLucia 联合引物引擎（零 GPL）'
                    : '96/384 Batch Cloning, Junction De-Risking & Clean-Room MIT SantaLucia Primers'}
                </h2>
              </div>
              <div className="flex flex-wrap items-center gap-1.5">
                <button
                  onClick={async () => {
                    try {
                      const txt = await seqcloneApi.getSample('sample_binders_12.fasta');
                      setFasta(txt);
                      void runBatch(txt);
                    } catch (e: any) {
                      setErr(e?.message || 'Failed to load shortlist sample');
                    }
                  }}
                  className="px-2.5 py-1.5 rounded-lg bg-[#F1EFE9] hover:bg-[#E7E4DC] text-xs font-semibold text-[#141518] cursor-pointer transition"
                >
                  {lang === 'zh' ? '载入 FigMOL 优选 FASTA 示例' : 'Load FigMOL Shortlist Sample'}
                </button>
                <label className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-xs font-semibold text-[#141518] cursor-pointer transition">
                  <Upload className="w-3.5 h-3.5" /> .dna 只读导入
                  <input
                    type="file"
                    accept=".dna"
                    className="hidden"
                    onChange={async (e) => {
                      const f = e.target.files?.[0];
                      if (!f) return;
                      setErr(null);
                      try {
                        setSnapgeneInfo(await seqcloneApi.importSnapgene(f));
                      } catch (ex: any) {
                        setErr(ex?.message || 'SnapGene import failed');
                      }
                    }}
                  />
                </label>
              </div>
            </div>

            <textarea
              value={fasta}
              onChange={(e) => setFasta(e.target.value)}
              rows={4}
              placeholder="Paste up to 384 protein sequences in FASTA format (e.g. exported from FigMOL Studio Lightroom)..."
              className="w-full p-2.5 sc-input font-mono text-[11px]"
            />

            <div className="grid grid-cols-2 md:grid-cols-5 gap-2 text-xs">
              <select value={vectorId} onChange={(e) => handleVectorChange(e.target.value)} className="sc-select px-2.5 py-1.5 font-medium">
                <option value="pET28a_gg">pET-28a(+) (E. coli · KanR)</option>
                <option value="pcDNA34_gg">pcDNA3.4 (HEK/CHO · AmpR)</option>
                <option value="pFUSE_Fc">pFUSE-Fc (HEK/CHO · ZeoR)</option>
              </select>
              <select value={host} onChange={(e) => setHost(e.target.value)} className="sc-select px-2.5 py-1.5 font-medium">
                <option value="e_coli">E. coli K12</option>
                <option value="human_hek293">HEK293 (Human)</option>
                <option value="cho">CHO</option>
                <option value="yeast">S. cerevisiae</option>
              </select>
              <select value={assembly} onChange={(e) => setAssembly(e.target.value as any)} className="sc-select px-2.5 py-1.5 font-medium">
                <option value="golden_gate_bsai">Golden Gate (BsaI)</option>
                <option value="golden_gate_bsmbi">Golden Gate (BsmBI)</option>
                <option value="gibson">Gibson Assembly</option>
              </select>
              <select value={fusionTag} onChange={(e) => setFusionTag(e.target.value)} className="sc-select px-2.5 py-1.5 font-medium">
                <option value="c_his6">C-His6</option>
                <option value="n_his6_tev">N-His6-TEV</option>
                <option value="n_pelb_c_his6">PelB + C-His6</option>
                <option value="n_il2_signal_c_his6">IL2-Sig + C-His6</option>
                <option value="n_sumo_his6">N-His6-SUMO</option>
                <option value="none">No Tag</option>
              </select>
              <button
                data-testid="btn-run-batch-clone"
                disabled={busy}
                onClick={() => void runBatch()}
                className="px-3.5 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white font-semibold cursor-pointer transition"
              >
                {busy ? (lang === 'zh' ? '组装中…' : 'Cloning…') : lang === 'zh' ? '一键批量克隆' : 'Run Batch Clone'}
              </button>
            </div>

            {err && <p className="text-xs text-[#C21E43] font-semibold">{err}</p>}
            {snapgeneInfo && (
              <div className="p-2.5 rounded-xl bg-sky-50 border border-sky-200 text-xs text-[#084E96]">
                SnapGene `.dna` Read-Only Import: <b>{snapgeneInfo.name}</b> ({snapgeneInfo.length_bp} bp,{' '}
                {snapgeneInfo.features?.length ?? 0} features, backend: {snapgeneInfo.backend})
              </div>
            )}
          </div>

          {batchRes && (
            <div className="grid grid-cols-1 lg:grid-cols-12 gap-4">
              <div className="lg:col-span-7 sc-card p-4 space-y-2.5">
                <div className="flex flex-wrap items-center justify-between gap-2 text-xs">
                  <div className="font-bold text-[#141518] flex items-center gap-1.5">
                    <CheckCircle2 className={`w-4 h-4 ${batchRes.all_orf_verified ? 'text-[#0B7A56]' : 'text-[#C21E43]'}`} />
                    {lang === 'zh'
                      ? `已完成 ${batchRes.count} 个构体组装 · ORF 100% 校验: ${batchRes.all_orf_verified ? 'PASS' : 'FAIL'}`
                      : `Cloned ${batchRes.count} constructs · All ORF Verified: ${batchRes.all_orf_verified ? 'PASS' : 'FAIL'}`}
                  </div>
                  <div className="flex items-center gap-2">
                    <span className="text-[11px] text-[#767A86]">{batchRes.vector_name}</span>
                    <button
                      onClick={downloadAllGenbank}
                      className="inline-flex items-center gap-1 px-2 py-1 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-[11px] font-semibold cursor-pointer"
                    >
                      <Download className="w-3 h-3" /> {lang === 'zh' ? '全部 .gb' : 'All .gb'}
                    </button>
                  </div>
                </div>
                <div className="overflow-x-auto max-h-[410px]">
                  <table className="w-full text-left text-[11px] tabular-nums">
                    <thead className="bg-[#FAF9F5] text-[#4B4F58] border-b border-black/10 sticky top-0">
                      <tr>
                        <th className="p-2">#</th>
                        <th className="p-2">Construct</th>
                        <th className="p-2">CDS bp</th>
                        <th className="p-2">GC%</th>
                        <th className="p-2">CAI</th>
                        <th className="p-2">Sites</th>
                        <th className="p-2">Anneal Tm (°C)</th>
                        <th className="p-2">ORF</th>
                      </tr>
                    </thead>
                    <tbody>
                      {batchRes.constructs.map((c: any, idx: number) => (
                        <tr
                          key={c.index ?? idx}
                          tabIndex={0}
                          onClick={() => setSelectedIdx(idx)}
                          onKeyDown={(e) => {
                            if (e.key === 'Enter' || e.key === ' ') {
                              e.preventDefault();
                              setSelectedIdx(idx);
                            }
                          }}
                          className={`border-b border-black/5 cursor-pointer transition ${
                            idx === selectedIdx ? 'bg-sky-50/90 font-semibold' : 'hover:bg-[#FAF9F5]'
                          }`}
                        >
                          <td className="p-2 font-mono">{c.index}</td>
                          <td className="p-2 max-w-[165px] truncate">{c.id}</td>
                          <td className="p-2 font-mono">{c.cds_bp}</td>
                          <td className="p-2 font-mono">{c.gc_pct}%</td>
                          <td className="p-2 font-mono">{c.cai_score ?? '-'}</td>
                          <td className="p-2 font-mono">
                            {c.residual_forbidden_sites?.length ? (
                              <span className="text-[#C21E43] font-bold">{c.residual_forbidden_sites.length}</span>
                            ) : (
                              <span className="text-[#0B7A56]">0</span>
                            )}
                          </td>
                          <td className="p-2 font-mono">
                            {c.primers.forward.annealing_tm_c} / {c.primers.reverse.annealing_tm_c}
                          </td>
                          <td className="p-2">
                            <span
                              className={`px-1.5 py-0.5 rounded font-bold ${
                                c.orf_verified ? 'bg-emerald-50 text-[#0B7A56]' : 'bg-rose-100 text-[#C21E43]'
                              }`}
                            >
                              {c.orf_verified ? 'PASS' : 'FAIL'}
                            </span>
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>

              {activeConstruct && (
                <div className="lg:col-span-5 sc-card p-4 space-y-3">
                  <div className="flex items-center justify-between gap-2">
                    <h3 className="text-xs font-bold text-[#141518] truncate">{activeConstruct.id}</h3>
                    <button
                      onClick={() => safeDownloadBlob(`${activeConstruct.id}.gb`, activeConstruct.genbank)}
                      className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white text-[11px] font-semibold cursor-pointer transition whitespace-nowrap shrink-0"
                    >
                      <Download className="w-3 h-3" /> GenBank (.gb)
                    </button>
                  </div>
                  {safePlasmidSvg && (
                    <div
                      className="border border-black/8 rounded-xl p-1 flex justify-center bg-white"
                      dangerouslySetInnerHTML={{ __html: safePlasmidSvg }}
                    />
                  )}
                  <div className="space-y-1.5 text-[11px] bg-[#FAF9F5] p-3 rounded-xl border border-black/8 tabular-nums">
                    <div className="font-bold text-[#141518] flex flex-wrap items-center justify-between gap-1">
                      <span>SantaLucia (2004) MIT Joint Primers</span>
                      <span
                        className={`px-1.5 py-0.5 rounded text-[10px] ${
                          activeConstruct.primers.pair_qc_passed
                            ? 'bg-emerald-50 text-[#0B7A56]'
                            : 'bg-amber-50 text-[#A65209]'
                        }`}
                      >
                        ΔTm {activeConstruct.primers.tm_diff_c}°C · 3′ Het ΔG {activeConstruct.primers.hetero_dimer_3prime_dg}
                      </span>
                    </div>
                    <div className="font-mono text-[10px] break-all text-[#141518]">
                      <b>Fwd (Anneal {activeConstruct.primers.forward.annealing_tm_c}°C · 3′ΔG {activeConstruct.primers.forward.end_3prime_stability_dg}):</b>{' '}
                      {activeConstruct.primers.forward.full_sequence}
                    </div>
                    <div className="font-mono text-[10px] break-all text-[#141518]">
                      <b>Rev (Anneal {activeConstruct.primers.reverse.annealing_tm_c}°C · 3′ΔG {activeConstruct.primers.reverse.end_3prime_stability_dg}):</b>{' '}
                      {activeConstruct.primers.reverse.full_sequence}
                    </div>
                  </div>
                </div>
              )}
            </div>
          )}
        </>
      ) : (
        /* Multi-Part Seamless Assembly Studio (3-6 parts: MoClo Potapov 4-nt Fidelity + Gibson Cross-Annealing QC) */
        <div className="space-y-4">
          <div className="sc-card p-4 space-y-3">
            <div className="flex flex-wrap items-center justify-between gap-2">
              <div className="flex items-center gap-2">
                <Layers className="w-4 h-4 text-[#0B6BCB]" />
                <h2 className="text-sm font-bold text-[#141518]">
                  {lang === 'zh'
                    ? '单锅 3–6 片段无缝组装 · Potapov (2018) 4-nt 保真度矩阵 & Gibson 交叉退火校验'
                    : 'Single-Pot 3–6 Part Seamless Assembly · Potapov (2018) 4-nt Fidelity & Gibson QC'}
                </h2>
              </div>
              <div className="flex flex-wrap items-center gap-1.5">
                <button
                  onClick={() => {
                    const preset = multipartPreset ?? FALLBACK_PRESET;
                    setMpParts(preset);
                    void runMultipart(preset);
                  }}
                  className="px-2.5 py-1.5 rounded-lg bg-[#F1EFE9] hover:bg-[#E7E4DC] text-xs font-semibold text-[#141518] cursor-pointer transition"
                >
                  {lang === 'zh' ? '载入双抗 5 片段示例' : 'Load Bispecific 5-Part Preset'}
                </button>
                <button
                  disabled={mpParts.length >= 6}
                  onClick={() =>
                    setMpParts((prev) => [
                      ...prev,
                      { name: `Part_${prev.length + 1}`, role: 'coding', seq_type: 'protein', sequence: 'GGGGSGGGGS' },
                    ])
                  }
                  className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-xs font-semibold disabled:opacity-40 cursor-pointer"
                >
                  <Plus className="w-3.5 h-3.5" /> {lang === 'zh' ? '添加片段' : 'Add Part'}
                </button>
              </div>
            </div>

            <div className="grid grid-cols-1 md:grid-cols-4 gap-2 text-xs">
              <input value={mpName} onChange={(e) => setMpName(e.target.value)} className="sc-input px-2.5 py-1.5 font-semibold" />
              <select value={mpMethod} onChange={(e) => setMpMethod(e.target.value as any)} className="sc-select px-2.5 py-1.5 font-medium">
                <option value="golden_gate_bsai">Golden Gate BsaI (Potapov 4-nt)</option>
                <option value="golden_gate_bsmbi">Golden Gate BsmBI (Potapov 4-nt)</option>
                <option value="gibson">Gibson Assembly (Cross-Anneal QC)</option>
              </select>
              <select value={mpHost} onChange={(e) => setMpHost(e.target.value)} className="sc-select px-2.5 py-1.5 font-medium">
                <option value="human_hek293">HEK293 (Human)</option>
                <option value="cho">CHO</option>
                <option value="e_coli">E. coli K12</option>
                <option value="yeast">S. cerevisiae</option>
              </select>
              <button
                data-testid="btn-run-multipart"
                disabled={busy}
                onClick={() => void runMultipart()}
                className="px-3.5 py-1.5 rounded-lg bg-[#0B6BCB] hover:bg-[#0958A8] text-white font-semibold cursor-pointer transition"
              >
                {busy ? (lang === 'zh' ? '规划中…' : 'Planning…') : lang === 'zh' ? '规划多片段无缝组装' : 'Plan Multi-Part Assembly'}
              </button>
            </div>

            <div className="space-y-2">
              {mpParts.map((pt, i) => (
                <div key={i} className="grid grid-cols-12 gap-2 items-center p-2 rounded-xl bg-[#FAF9F5] border border-black/8 text-xs">
                  <input
                    value={pt.name}
                    onChange={(e) => setMpParts((arr) => arr.map((x, idx) => (idx === i ? { ...x, name: e.target.value } : x)))}
                    className="col-span-3 sc-input px-2 py-1 font-semibold bg-white"
                  />
                  <select
                    value={pt.role}
                    onChange={(e) => setMpParts((arr) => arr.map((x, idx) => (idx === i ? { ...x, role: e.target.value } : x)))}
                    className="col-span-2 sc-select px-1.5 py-1"
                  >
                    <option value="promoter">promoter</option>
                    <option value="signal_peptide">signal_peptide</option>
                    <option value="coding">coding</option>
                    <option value="linker">linker</option>
                    <option value="fc_tag">fc_tag</option>
                    <option value="terminator">terminator</option>
                  </select>
                  <select
                    value={pt.seq_type}
                    onChange={(e) =>
                      setMpParts((arr) => arr.map((x, idx) => (idx === i ? { ...x, seq_type: e.target.value as any } : x)))
                    }
                    className="col-span-2 sc-select px-1.5 py-1"
                  >
                    <option value="protein">Protein AA</option>
                    <option value="dna">DNA bp</option>
                  </select>
                  <input
                    value={pt.sequence}
                    onChange={(e) => setMpParts((arr) => arr.map((x, idx) => (idx === i ? { ...x, sequence: e.target.value } : x)))}
                    className="col-span-4 sc-input px-2 py-1 font-mono text-[10.5px] bg-white"
                  />
                  <button
                    disabled={mpParts.length <= 3}
                    onClick={() => setMpParts((arr) => arr.filter((_, idx) => idx !== i))}
                    className="col-span-1 p-1 text-[#767A86] hover:text-[#C21E43] disabled:opacity-30 cursor-pointer justify-self-center"
                  >
                    <Trash2 className="w-3.5 h-3.5" />
                  </button>
                </div>
              ))}
            </div>
            {err && <p className="text-xs text-[#C21E43] font-semibold">{err}</p>}
          </div>

          {mpRes && (
            <div className="grid grid-cols-1 lg:grid-cols-12 gap-4">
              <div className="lg:col-span-7 sc-card p-4 space-y-3">
                <div className="flex flex-wrap items-center justify-between gap-2 text-xs tabular-nums">
                  <div className="flex flex-wrap items-center gap-2">
                    <span
                      className={`px-2.5 py-0.5 rounded-full font-bold border ${
                        mpRes.expected_assembly_fidelity_pct >= 95
                          ? 'bg-emerald-50 text-[#0B7A56] border-emerald-200'
                          : 'bg-amber-50 text-[#A65209] border-amber-200'
                      }`}
                    >
                      Fidelity: {mpRes.expected_assembly_fidelity_pct}%
                    </span>
                    <span
                      className={`px-2.5 py-0.5 rounded-full font-bold ${
                        mpRes.orf_verified ? 'bg-emerald-50 text-[#0B7A56]' : 'bg-rose-100 text-[#C21E43]'
                      }`}
                    >
                      ORF ({mpRes.expected_protein_length} aa): {mpRes.orf_verified ? 'PASS' : 'FAIL'}
                    </span>
                    <span className="px-2 py-0.5 rounded-full bg-[#F1EFE9] text-[#4B4F58] font-mono">
                      {mpRes.assembled_bp.toLocaleString()} bp · {mpRes.part_count} parts
                    </span>
                  </div>
                  <button
                    onClick={() => safeDownloadBlob(`${mpRes.assembly_name}.gb`, mpRes.genbank)}
                    className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg bg-[#141518] text-white text-[11px] font-semibold cursor-pointer whitespace-nowrap"
                  >
                    <Download className="w-3 h-3" /> GenBank (.gb)
                  </button>
                </div>

                <div className="overflow-x-auto">
                  <table className="w-full text-left text-[11px] tabular-nums">
                    <thead className="bg-[#FAF9F5] text-[#4B4F58] border-b border-black/10">
                      <tr>
                        <th className="p-2">#</th>
                        <th className="p-2">Part</th>
                        <th className="p-2">Role</th>
                        <th className="p-2">5′ Overhang</th>
                        <th className="p-2">3′ Overhang</th>
                        <th className="p-2">Order bp</th>
                      </tr>
                    </thead>
                    <tbody>
                      {mpRes.parts.map((po: any) => (
                        <tr key={po.index} className="border-b border-black/5">
                          <td className="p-2 font-mono">{po.index}</td>
                          <td className="p-2 font-semibold">{po.name}</td>
                          <td className="p-2 font-mono text-[#767A86]">{po.role}</td>
                          <td className="p-2 font-mono font-bold text-[#0B6BCB]">{po.left_overhang || '-'}</td>
                          <td className="p-2 font-mono font-bold text-[#6638CC]">{po.right_overhang || '-'}</td>
                          <td className="p-2 font-mono">{po.order_fragment_bp}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>

                {(mpRes.golden_gate_fidelity?.hazards?.length > 0 || mpRes.gibson_qc?.hazards?.length > 0) && (
                  <div className="p-2.5 rounded-xl bg-amber-50 border border-amber-200 text-[11px] text-[#A65209] space-y-1">
                    <div className="font-bold flex items-center gap-1">
                      <AlertTriangle className="w-3.5 h-3.5" /> Junction / Cross-Annealing Hazards:
                    </div>
                    {[...(mpRes.golden_gate_fidelity?.hazards ?? []), ...(mpRes.gibson_qc?.hazards ?? [])].map((h: any, i: number) => (
                      <div key={i}>• {h.detail}</div>
                    ))}
                  </div>
                )}
              </div>

              <div className="lg:col-span-5 sc-card p-4 flex flex-col items-center justify-center">
                {safeMpSvg && (
                  <div
                    className="border border-black/8 rounded-xl p-1 bg-white"
                    dangerouslySetInnerHTML={{ __html: safeMpSvg }}
                  />
                )}
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
}
