import React, { useState } from 'react';
import { Download, GitBranch, ShieldCheck } from 'lucide-react';
import { seqcloneApi } from '../api/client';

interface Props {
  lang: 'zh' | 'en';
  msaText: string;
}

const REGION_STYLE: Record<string, string> = {
  FR1: 'bg-slate-100 text-slate-700',
  CDR1: 'bg-sky-100 text-sky-900 border border-sky-300 font-bold',
  FR2: 'bg-slate-100 text-slate-700',
  CDR2: 'bg-teal-100 text-teal-900 border border-teal-300 font-bold',
  FR3: 'bg-slate-100 text-slate-700',
  CDR3: 'bg-violet-100 text-violet-900 border border-violet-300 font-bold',
  FR4: 'bg-slate-100 text-slate-700',
};

export function AntibodyPhyloPanel({ lang, msaText }: Props) {
  const [abSeq, setAbSeq] = useState(
    'QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRRGYYGSGSYDYWGQGTQVTVSS',
  );
  const [scheme, setScheme] = useState<'imgt' | 'chothia' | 'kabat'>('imgt');
  const [abRes, setAbRes] = useState<any | null>(null);
  const [treeRes, setTreeRes] = useState<any | null>(null);
  const [err, setErr] = useState<string | null>(null);

  const runNumbering = async () => {
    setErr(null);
    try {
      setAbRes(await seqcloneApi.numberAntibody(abSeq, scheme));
    } catch (e: any) {
      setErr(e?.message || 'Numbering failed');
    }
  };

  const runTree = async () => {
    setErr(null);
    try {
      setTreeRes(await seqcloneApi.buildTree(msaText || null, 60));
    } catch (e: any) {
      setErr(e?.message || 'Tree failed');
    }
  };

  return (
    <div className="space-y-4">
      <div className="bg-white rounded-2xl border border-slate-200 p-4 space-y-3 shadow-2xs">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <ShieldCheck className="w-4 h-4 text-emerald-600" />
            <h2 className="text-sm font-bold text-slate-900">
              {lang === 'zh' ? '商用合规抗体 / VHH 编号（IMGT CC-BY-4.0 + ANARCI BSD-3，零 AntPack/RIOT）' : 'Commercial-Safe Antibody / VHH Numbering (IMGT CC-BY-4.0)'}
            </h2>
          </div>
          <div className="flex items-center gap-1.5">
            <select
              value={scheme}
              onChange={(e) => setScheme(e.target.value as any)}
              className="px-2 py-1 rounded-lg border border-slate-200 text-xs bg-white font-semibold"
            >
              <option value="imgt">IMGT</option>
              <option value="chothia">Chothia</option>
              <option value="kabat">Kabat</option>
            </select>
            <button
              data-testid="btn-number-ab"
              onClick={runNumbering}
              className="px-3 py-1 rounded-lg bg-slate-900 text-white text-xs font-semibold cursor-pointer"
            >
              {lang === 'zh' ? '识别编号与 CDR' : 'Number & Annotate'}
            </button>
          </div>
        </div>
        <textarea
          value={abSeq}
          onChange={(e) => setAbSeq(e.target.value.toUpperCase())}
          rows={2}
          className="w-full p-2.5 rounded-xl border border-slate-200 font-mono text-xs bg-slate-50"
        />
        {err && <p className="text-xs text-rose-600 font-semibold">{err}</p>}

        {abRes && (
          <div className="space-y-3 pt-1">
            <div className="flex flex-wrap items-center gap-2 text-xs">
              <span className="px-2 py-0.5 rounded-full bg-emerald-50 text-emerald-800 border border-emerald-200 font-bold">
                {abRes.is_antibody ? `${abRes.chain_type} · ${abRes.scheme.toUpperCase()}` : 'Non-Antibody'}
              </span>
              <span className="text-slate-500 text-[11px]">{abRes.backend}</span>
            </div>
            {abRes.cdrs?.length > 0 && (
              <div className="grid grid-cols-1 md:grid-cols-3 gap-2">
                {abRes.cdrs.map((c: any) => (
                  <div key={c.name} className="p-2.5 rounded-xl border border-slate-200 bg-slate-50">
                    <div className="text-[11px] font-bold text-slate-600">
                      {c.name} ({c.start}–{c.end}, {c.length} aa)
                    </div>
                    <div className="font-mono text-xs font-bold text-slate-900 mt-1 break-all">{c.sequence}</div>
                  </div>
                ))}
              </div>
            )}
            {abRes.numbering?.length > 0 && (
              <div className="flex flex-wrap gap-0.5 p-2 rounded-xl border border-slate-200 bg-white">
                {abRes.numbering.map((n: any) => (
                  <div key={n.seq_pos} className={`px-1 py-0.5 rounded text-center ${REGION_STYLE[n.region] ?? ''}`}>
                    <div className="text-[8px] opacity-65 font-mono">{n.number}</div>
                    <div className="text-[11px] font-mono">{n.aa}</div>
                  </div>
                ))}
              </div>
            )}
          </div>
        )}
      </div>

      <div className="bg-white rounded-2xl border border-slate-200 p-4 space-y-3 shadow-2xs">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-2">
            <GitBranch className="w-4 h-4 text-sky-600" />
            <h3 className="text-sm font-bold text-slate-900">
              {lang === 'zh' ? '轻量进化树（Neighbor-Joining (NJ) · Newick 兼容，零 GPL）' : 'Lightweight Neighbor-Joining (NJ) Phylogram (Newick)'}
            </h3>
          </div>
          <div className="flex items-center gap-1.5">
            <button
              onClick={runTree}
              className="px-3 py-1 rounded-lg bg-slate-900 text-white text-xs font-semibold cursor-pointer"
            >
              {lang === 'zh' ? '从当前 MSA 建树' : 'Build Tree from MSA'}
            </button>
            {treeRes && (
              <button
                onClick={() => {
                  const blob = new Blob([treeRes.newick], { type: 'text/plain' });
                  const a = document.createElement('a');
                  a.href = URL.createObjectURL(blob);
                  a.download = 'seqclone_tree.nwk';
                  a.click();
                  URL.revokeObjectURL(a.href);
                }}
                className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg border border-slate-200 text-xs font-semibold cursor-pointer"
              >
                <Download className="w-3.5 h-3.5" /> Newick
              </button>
            )}
          </div>
        </div>
        {treeRes && (
          <div className="overflow-x-auto border border-slate-100 rounded-xl p-2" dangerouslySetInnerHTML={{ __html: treeRes.svg }} />
        )}
      </div>
    </div>
  );
}
