import React, { useMemo, useRef, useState } from 'react';
import { Download, GitBranch, ShieldCheck } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob, sanitizeSvgMarkup } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  msaText: string;
}

const REGION_STYLE: Record<string, string> = {
  LEADER_OR_NTAG: 'bg-amber-50 text-amber-800 border border-amber-200/80',
  FR1: 'bg-[#F1EFE9] text-[#4B4F58]',
  CDR1: 'bg-sky-100 text-[#084E96] border border-sky-300 font-bold',
  FR2: 'bg-[#F1EFE9] text-[#4B4F58]',
  CDR2: 'bg-emerald-100 text-[#0B7A56] border border-emerald-300 font-bold',
  FR3: 'bg-[#F1EFE9] text-[#4B4F58]',
  CDR3: 'bg-violet-100 text-[#6638CC] border border-violet-300 font-bold',
  FR4: 'bg-[#F1EFE9] text-[#4B4F58]',
  C_REGION_OR_TAG: 'bg-slate-50 text-slate-400 border border-slate-200/70',
};

const CLINICAL_PRESETS: Array<{ label: string; seq: string }> = [
  {
    label: 'Caplacizumab VHH',
    seq: 'EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS',
  },
  {
    label: 'Trastuzumab VH',
    seq: 'EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS',
  },
  {
    label: 'Avelumab VL (λ)',
    seq: 'QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYDVSNRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCSSYTSSSTRVFGTGTKVTVL',
  },
  {
    label: 'Ty1 VHH (RGQG)',
    seq: 'MAQVQLVETGGGLVQPGGSLRLSCAASGFTFSSVYMNWVRQAPGKGPEWVSRISPNSGNIGYTDSVKGRFTISRDNAKNTLYLQMNNLKPEDTALYYCAIGLNLSSSSVRGQGTQVTVSS',
  },
  {
    label: 'PGT145 (33aa CDR3)',
    seq: 'QASTMDWIWRILFLVAAATSAHSQVQLVQSGAEVKKPGSSVKVSCKASGNSFSNHDVHWVRQATGQGLEWMGWMSHEGDKTGLAQKFQGRVTITRDSGASTVYMELRGLTADDTAIYYCLTGSKHRLRDYFLYNEYGPNYEEWGDYLATLDVWGHGTAVTVSS',
  },
];

export function AntibodyPhyloPanel({ lang, msaText }: Props) {
  const [abSeq, setAbSeq] = useState(CLINICAL_PRESETS[0].seq);
  const [scheme, setScheme] = useState<'imgt' | 'chothia' | 'kabat'>('imgt');
  const [treeMethod, setTreeMethod] = useState<'nj' | 'upgma'>('nj');
  const [abRes, setAbRes] = useState<any | null>(null);
  const [treeRes, setTreeRes] = useState<any | null>(null);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const reqIdRef = useRef(0);

  const safeTreeSvg = useMemo(() => (treeRes?.svg ? sanitizeSvgMarkup(treeRes.svg) : ''), [treeRes]);

  const runNumbering = async (seqOverride?: string, schemeOverride?: 'imgt' | 'chothia' | 'kabat') => {
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.numberAntibody(seqOverride ?? abSeq, schemeOverride ?? scheme);
      if (reqId === reqIdRef.current) setAbRes(res);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Numbering failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const runTree = async () => {
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.buildTree(msaText || null, 60, treeMethod);
      if (reqId === reqIdRef.current) setTreeRes(res);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Tree failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  return (
    <div className="space-y-4">
      <div className="sc-card p-4 space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <ShieldCheck className="w-4 h-4 text-[#0B7A56]" />
            <h2 className="text-sm font-bold text-[#141518]">
              {lang === 'zh'
                ? '商用合规抗体 / VHH 编号（IMGT 对称插码 · Kabat · Chothia，零 AntPack/RIOT）'
                : 'Commercial-Safe Antibody / VHH Numbering (IMGT Symmetrical · Kabat · Chothia)'}
            </h2>
          </div>
          <div className="flex items-center gap-1.5">
            <select
              value={scheme}
              onChange={(e) => setScheme(e.target.value as any)}
              className="sc-select px-2.5 py-1.5 text-xs font-semibold"
            >
              <option value="imgt">IMGT</option>
              <option value="chothia">Chothia</option>
              <option value="kabat">Kabat</option>
            </select>
            <button
              data-testid="btn-number-ab"
              disabled={busy}
              onClick={() => void runNumbering()}
              className="px-3.5 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white text-xs font-semibold cursor-pointer transition"
            >
              {lang === 'zh' ? '识别编号与 CDR' : 'Number & Annotate'}
            </button>
          </div>
        </div>

        <div className="flex flex-wrap items-center gap-1.5">
          <span className="text-[11px] font-semibold text-[#767A86]">
            {lang === 'zh' ? '临床/VHH 基准序列:' : 'Clinical/VHH Presets:'}
          </span>
          {CLINICAL_PRESETS.map((p) => (
            <button
              key={p.label}
              onClick={() => {
                setAbSeq(p.seq);
                void runNumbering(p.seq, scheme);
              }}
              className="px-2 py-1 rounded-lg bg-[#F1EFE9] hover:bg-[#E7E4DC] text-[11px] font-semibold text-[#141518] cursor-pointer transition"
            >
              {p.label}
            </button>
          ))}
        </div>

        <textarea
          value={abSeq}
          onChange={(e) => setAbSeq(e.target.value.toUpperCase())}
          rows={2}
          className="w-full p-2.5 sc-input font-mono text-xs"
        />
        {err && <p className="text-xs text-[#C21E43] font-semibold">{err}</p>}

        {abRes && (
          <div className="space-y-3 pt-1">
            <div className="flex flex-wrap items-center gap-2 text-xs">
              <span
                className={`px-2.5 py-0.5 rounded-full border font-bold ${
                  abRes.is_antibody
                    ? 'bg-emerald-50 text-[#0B7A56] border-emerald-200'
                    : 'bg-rose-50 text-[#C21E43] border-rose-200'
                }`}
              >
                {abRes.is_antibody ? `${abRes.chain_type} · ${abRes.scheme.toUpperCase()}` : 'Non-Antibody'}
              </span>
              {abRes.fr4_truncated && (
                <span className="px-2 py-0.5 rounded-full bg-amber-50 text-[#A65209] border border-amber-200 font-semibold text-[11px]">
                  FR4 Truncated (Recovered)
                </span>
              )}
              {abRes.ig_validation && (
                <span className="px-2 py-0.5 rounded-full bg-[#F1EFE9] text-[#4B4F58] text-[11px] font-mono">
                  Ig-fold {abRes.ig_validation.score}/{abRes.ig_validation.max_score}
                </span>
              )}
              <span className="text-[#767A86] text-[11px]">{abRes.numbering_policy || abRes.backend}</span>
            </div>
            {abRes.reason && !abRes.is_antibody && (
              <p className="text-xs text-[#C21E43] font-medium">{abRes.reason}</p>
            )}
            {abRes.cdrs?.length > 0 && (
              <div className="grid grid-cols-1 md:grid-cols-3 gap-2.5">
                {abRes.cdrs.map((c: any) => (
                  <div key={c.name} className="p-3 rounded-xl border border-black/8 bg-[#FAF9F5]">
                    <div className="text-[11px] font-bold text-[#4B4F58] tabular-nums">
                      {c.name} ({c.start}–{c.end}, {c.length} aa)
                    </div>
                    <div className="font-mono text-xs font-bold text-[#141518] mt-1 break-all">{c.sequence}</div>
                  </div>
                ))}
              </div>
            )}
            {abRes.numbering?.length > 0 && (
              <div className="flex flex-wrap gap-0.5 p-2.5 rounded-xl border border-black/8 bg-white">
                {abRes.numbering.map((n: any) => (
                  <div
                    key={n.seq_pos}
                    title={`${n.region} · ${abRes.scheme.toUpperCase()} ${n.number} (seq #${n.seq_pos})`}
                    className={`px-1 py-0.5 rounded text-center min-w-[22px] ${REGION_STYLE[n.region] ?? ''}`}
                  >
                    <div className="text-[8px] opacity-70 font-mono leading-tight">{n.number}</div>
                    <div className="text-[11px] font-mono leading-tight">{n.aa}</div>
                  </div>
                ))}
              </div>
            )}
          </div>
        )}
      </div>

      <div className="sc-card p-4 space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <GitBranch className="w-4 h-4 text-[#0B6BCB]" />
            <h3 className="text-sm font-bold text-[#141518]">
              {lang === 'zh'
                ? '轻量进化树（Neighbor-Joining / UPGMA · 标准引用 Newick，零 GPL）'
                : 'Lightweight Phylogram (Neighbor-Joining / UPGMA · Standard Quoted Newick)'}
            </h3>
          </div>
          <div className="flex items-center gap-1.5">
            <select
              value={treeMethod}
              onChange={(e) => setTreeMethod(e.target.value as 'nj' | 'upgma')}
              className="sc-select px-2 py-1.5 text-xs font-semibold"
            >
              <option value="nj">Neighbor-Joining (NJ)</option>
              <option value="upgma">UPGMA</option>
            </select>
            <button
              disabled={busy}
              onClick={() => void runTree()}
              className="px-3 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white text-xs font-semibold cursor-pointer transition"
            >
              {lang === 'zh' ? '从当前 MSA 建树' : 'Build Tree from MSA'}
            </button>
            {treeRes && (
              <button
                onClick={() => safeDownloadBlob('seqclone_tree.nwk', treeRes.newick, 'text/plain;charset=utf-8')}
                className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-xs font-semibold cursor-pointer transition"
              >
                <Download className="w-3.5 h-3.5" /> Newick
              </button>
            )}
          </div>
        </div>
        {safeTreeSvg && (
          <div
            className="overflow-x-auto border border-black/8 rounded-xl p-3 bg-white"
            dangerouslySetInnerHTML={{ __html: safeTreeSvg }}
          />
        )}
      </div>
    </div>
  );
}
