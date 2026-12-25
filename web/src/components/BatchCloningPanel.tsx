import React, { useState } from 'react';
import { CheckCircle2, Dna, Download, Upload } from 'lucide-react';
import { seqcloneApi } from '../api/client';

interface Props {
  lang: 'zh' | 'en';
  batchRes: any | null;
  onBatchCompleted: (res: any) => void;
}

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

  const runBatch = async (overrideFasta?: string) => {
    const txt = (overrideFasta ?? fasta).trim();
    if (!txt) return;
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
      onBatchCompleted(res);
      setSelectedIdx(0);
    } catch (e: any) {
      setErr(e?.message || 'Batch cloning failed');
    } finally {
      setBusy(false);
    }
  };

  const downloadFile = (name: string, content: string, mime = 'text/plain;charset=utf-8') => {
    const blob = new Blob([content], { type: mime });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    URL.revokeObjectURL(a.href);
  };

  const activeConstruct = batchRes?.constructs?.[selectedIdx] ?? null;

  return (
    <div className="space-y-4">
      <div className="bg-white rounded-2xl border border-slate-200 p-4 space-y-3 shadow-2xs">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <Dna className="w-4 h-4 text-sky-600" />
            <h2 className="text-sm font-bold text-slate-900">
              {lang === 'zh'
                ? '96/384 批量克隆 · 密码子排雷 · 净室 MIT SantaLucia 引物引擎（零 GPL primer3）'
                : '96/384 Batch Cloning, De-Risking & Clean-Room MIT SantaLucia Primers'}
            </h2>
          </div>
          <div className="flex flex-wrap items-center gap-1.5">
            <button
              onClick={async () => {
                const txt = await seqcloneApi.getSample('sample_binders_12.fasta');
                setFasta(txt);
                void runBatch(txt);
              }}
              className="px-2.5 py-1 rounded-lg bg-slate-100 hover:bg-slate-200 text-xs font-semibold text-slate-700 cursor-pointer"
            >
              {lang === 'zh' ? '载入 FigMOL 优选 FASTA 示例' : 'Load FigMOL Shortlist Sample'}
            </button>
            <label className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg border border-slate-200 hover:bg-slate-50 text-xs font-semibold text-slate-700 cursor-pointer">
              <Upload className="w-3.5 h-3.5" /> .dna 只读导入
              <input
                type="file"
                accept=".dna"
                className="hidden"
                onChange={async (e) => {
                  const f = e.target.files?.[0];
                  if (!f) return;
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
          className="w-full p-2.5 rounded-xl border border-slate-200 font-mono text-[11px] bg-slate-50/70 focus:bg-white focus:outline-none focus:ring-2 ring-sky-500"
        />

        <div className="grid grid-cols-2 md:grid-cols-5 gap-2 text-xs">
          <select value={host} onChange={(e) => setHost(e.target.value)} className="px-2 py-1.5 rounded-lg border border-slate-200 bg-white">
            <option value="e_coli">E. coli K12</option>
            <option value="human_hek293">HEK293 (Human)</option>
            <option value="cho">CHO</option>
            <option value="yeast">S. cerevisiae</option>
          </select>
          <select value={vectorId} onChange={(e) => setVectorId(e.target.value)} className="px-2 py-1.5 rounded-lg border border-slate-200 bg-white">
            <option value="pET28a_gg">pET-28a(+) (KanR)</option>
            <option value="pcDNA34_gg">pcDNA3.4 (AmpR)</option>
            <option value="pFUSE_Fc">pFUSE-Fc (ZeoR)</option>
          </select>
          <select value={assembly} onChange={(e) => setAssembly(e.target.value as any)} className="px-2 py-1.5 rounded-lg border border-slate-200 bg-white">
            <option value="golden_gate_bsai">Golden Gate (BsaI)</option>
            <option value="golden_gate_bsmbi">Golden Gate (BsmBI)</option>
            <option value="gibson">Gibson Assembly</option>
          </select>
          <select value={fusionTag} onChange={(e) => setFusionTag(e.target.value)} className="px-2 py-1.5 rounded-lg border border-slate-200 bg-white">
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
            className="px-3 py-1.5 rounded-lg bg-slate-900 hover:bg-slate-800 text-white font-semibold cursor-pointer"
          >
            {busy ? (lang === 'zh' ? '组装中…' : 'Cloning…') : lang === 'zh' ? '一键批量克隆' : 'Run Batch Clone'}
          </button>
        </div>

        {err && <p className="text-xs text-rose-600 font-semibold">{err}</p>}
        {snapgeneInfo && (
          <div className="p-2.5 rounded-xl bg-sky-50 border border-sky-200 text-xs text-sky-900">
            SnapGene `.dna` Read-Only Import: <b>{snapgeneInfo.name}</b> ({snapgeneInfo.length_bp} bp,{' '}
            {snapgeneInfo.features?.length ?? 0} features, backend: {snapgeneInfo.backend})
          </div>
        )}
      </div>

      {batchRes && (
        <div className="grid grid-cols-1 lg:grid-cols-12 gap-4">
          <div className="lg:col-span-7 bg-white rounded-2xl border border-slate-200 p-4 space-y-2 shadow-2xs">
            <div className="flex items-center justify-between text-xs">
              <div className="font-bold text-slate-900 flex items-center gap-1.5">
                <CheckCircle2 className={`w-4 h-4 ${batchRes.all_orf_verified ? 'text-emerald-600' : 'text-rose-600'}`} />
                {lang === 'zh'
                  ? `已完成 ${batchRes.count} 个构体组装 · ORF 100% 校验通过: ${batchRes.all_orf_verified ? 'YES' : 'NO'}`
                  : `Cloned ${batchRes.count} constructs · All ORF Verified: ${batchRes.all_orf_verified ? 'YES' : 'NO'}`}
              </div>
              <span className="text-[11px] text-slate-500">{batchRes.vector_name}</span>
            </div>
            <div className="overflow-x-auto max-h-[380px]">
              <table className="w-full text-left text-[11px]">
                <thead className="bg-slate-50 text-slate-600 border-b border-slate-200 sticky top-0">
                  <tr>
                    <th className="p-2">#</th>
                    <th className="p-2">Construct</th>
                    <th className="p-2">CDS bp</th>
                    <th className="p-2">GC%</th>
                    <th className="p-2">CAI</th>
                    <th className="p-2">Sites</th>
                    <th className="p-2">Fwd/Rev Tm (°C)</th>
                    <th className="p-2">ORF</th>
                  </tr>
                </thead>
                <tbody>
                  {batchRes.constructs.map((c: any, idx: number) => (
                    <tr
                      key={c.id}
                      onClick={() => setSelectedIdx(idx)}
                      className={`border-b border-slate-100 cursor-pointer ${
                        idx === selectedIdx ? 'bg-sky-50 font-semibold' : 'hover:bg-slate-50'
                      }`}
                    >
                      <td className="p-2 font-mono">{c.index}</td>
                      <td className="p-2 max-w-[160px] truncate">{c.id}</td>
                      <td className="p-2 font-mono">{c.cds_bp}</td>
                      <td className="p-2 font-mono">{c.gc_pct}%</td>
                      <td className="p-2 font-mono">{c.cai_score ?? '-'}</td>
                      <td className="p-2 font-mono">
                        {c.residual_forbidden_sites?.length ? (
                          <span className="text-rose-700 font-bold">{c.residual_forbidden_sites.length}</span>
                        ) : (
                          <span className="text-emerald-700">0</span>
                        )}
                      </td>
                      <td className="p-2 font-mono">
                        {c.primers.forward.annealing_tm_c} / {c.primers.reverse.annealing_tm_c}
                      </td>
                      <td className="p-2">
                        <span
                          className={`px-1.5 py-0.5 rounded font-bold ${
                            c.orf_verified ? 'bg-emerald-50 text-emerald-700' : 'bg-rose-100 text-rose-700'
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
            <div className="lg:col-span-5 bg-white rounded-2xl border border-slate-200 p-4 space-y-3 shadow-2xs">
              <div className="flex items-center justify-between">
                <h3 className="text-xs font-bold text-slate-900 truncate">{activeConstruct.id}</h3>
                <button
                  onClick={() => downloadFile(`${activeConstruct.id}.gb`, activeConstruct.genbank)}
                  className="inline-flex items-center gap-1 px-2 py-1 rounded-lg bg-slate-900 text-white text-[11px] font-semibold cursor-pointer"
                >
                  <Download className="w-3 h-3" /> GenBank (.gb)
                </button>
              </div>
              {activeConstruct.plasmid_svg && (
                <div
                  className="border border-slate-100 rounded-xl p-1 flex justify-center"
                  dangerouslySetInnerHTML={{ __html: activeConstruct.plasmid_svg }}
                />
              )}
              <div className="space-y-1.5 text-[11px] bg-slate-50 p-2.5 rounded-xl border border-slate-200">
                <div className="font-bold text-slate-800">
                  SantaLucia (2004) MIT Primers · ΔTm {activeConstruct.primers.tm_diff_c} °C · Hetero ΔG{' '}
                  {activeConstruct.primers.hetero_dimer_dg} kcal/mol
                </div>
                <div className="font-mono text-[10px] break-all">
                  <b>Fwd ({activeConstruct.primers.forward.annealing_tm_c}°C):</b> {activeConstruct.primers.forward.full_sequence}
                </div>
                <div className="font-mono text-[10px] break-all">
                  <b>Rev ({activeConstruct.primers.reverse.annealing_tm_c}°C):</b> {activeConstruct.primers.reverse.full_sequence}
                </div>
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
}
