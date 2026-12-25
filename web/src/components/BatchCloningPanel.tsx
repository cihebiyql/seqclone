import React, { useMemo, useRef, useState } from 'react';
import { AlertTriangle, CheckCircle2, Dna, Download, Upload } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob, sanitizeSvgMarkup } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  batchRes: any | null;
  onBatchCompleted: (res: any) => void;
}

const VECTOR_DEFAULT_HOST: Record<string, string> = {
  pET28a_gg: 'e_coli',
  pcDNA34_gg: 'human_hek293',
  pFUSE_Fc: 'human_hek293',
};

export function BatchCloningPanel({ lang, batchRes, onBatchCompleted }: Props) {
  const [fasta, setFasta] = useState('');
  const [host, setHost] = useState('e_coli');
  const [vectorId, setVectorId] = useState('pET28a_gg');
  const [assembly, setAssembly] = useState<'golden_gate_bsai' | 'golden_gate_bsmbi' | 'gibson'>('golden_gate_bsai');
  const [fusionTag, setFusionTag] = useState('c_his6');
  const [selectedIdx, setSelectedIdx] = useState(0);
  const [snapgeneInfo, setSnapgeneInfo] = useState<any | null>(null);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const reqIdRef = useRef(0);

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

  const activeConstruct = batchRes?.constructs?.[selectedIdx] ?? null;
  const safePlasmidSvg = useMemo(
    () => (activeConstruct?.plasmid_svg ? sanitizeSvgMarkup(activeConstruct.plasmid_svg) : ''),
    [activeConstruct],
  );

  const downloadAllGenbank = () => {
    if (!batchRes?.constructs?.length) return;
    const bundle = batchRes.constructs.map((c: any) => String(c.genbank || '').trimEnd()).join('\n') + '\n';
    safeDownloadBlob(`seqclone_${batchRes.vector_id}_${batchRes.count}_constructs.gb`, bundle);
  };

  return (
    <div className="space-y-4">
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
                {(activeConstruct.primers.pair_warnings?.length > 0 ||
                  activeConstruct.primers.forward.warnings?.length > 0 ||
                  activeConstruct.primers.reverse.warnings?.length > 0) && (
                  <div className="pt-1 flex items-start gap-1 text-[10px] text-[#A65209]">
                    <AlertTriangle className="w-3.5 h-3.5 shrink-0 mt-0.5" />
                    <span>
                      {[
                        ...(activeConstruct.primers.pair_warnings || []),
                        ...(activeConstruct.primers.forward.warnings || []),
                        ...(activeConstruct.primers.reverse.warnings || []),
                      ].join(' · ')}
                    </span>
                  </div>
                )}
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
}
