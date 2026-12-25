import React, { useMemo, useRef, useState } from 'react';
import { AlertTriangle, Download, FlaskConical, GitBranch, ShieldCheck } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob, sanitizeSvgMarkup } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  msaText: string;
  wetlabText: string;
  wetlabOverlay: any | null;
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

export function AntibodyPhyloPanel({ lang, msaText, wetlabText, wetlabOverlay }: Props) {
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
      const res = await seqcloneApi.buildTree(msaText || null, 60, treeMethod, wetlabText || null);
      if (reqId === reqIdRef.current) setTreeRes(res);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Tree failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const ga = abRes?.germline_analysis;

  return (
    <div className="space-y-4">
      <div className="sc-card p-4 space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <ShieldCheck className="w-4 h-4 text-[#0B7A56]" />
            <h2 className="text-sm font-bold text-[#141518]">
              {lang === 'zh'
                ? '抗体 IMGT 编号 · 纯 MIT 胚系 PSSM 人源化评分与可开发性扫描'
                : 'Antibody IMGT/Kabat/Chothia · Pure-MIT Germline PSSM & Humanness'}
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
              {lang === 'zh' ? '识别编号与人源化评估' : 'Number & Humanness'}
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
            <div className="flex flex-wrap items-center gap-2 text-xs tabular-nums">
              <span
                className={`px-2.5 py-0.5 rounded-full border font-bold ${
                  abRes.is_antibody
                    ? 'bg-emerald-50 text-[#0B7A56] border-emerald-200'
                    : 'bg-rose-50 text-[#C21E43] border-rose-200'
                }`}
              >
                {abRes.is_antibody ? `${abRes.chain_type} · ${abRes.scheme.toUpperCase()}` : 'Non-Antibody'}
              </span>
              {ga && abRes.is_antibody && (
                <>
                  <span className="px-2.5 py-0.5 rounded-full bg-sky-50 text-[#084E96] border border-sky-200 font-semibold">
                    Human Germline: {ga.closest_human_germline} ({ga.humanness_pct}%)
                  </span>
                  <span className="px-2.5 py-0.5 rounded-full bg-emerald-50 text-[#0B7A56] border border-emerald-200 font-semibold">
                    {ga.humanization_tier}
                  </span>
                  <span className="px-2 py-0.5 rounded-full bg-[#F1EFE9] text-[#4B4F58] font-mono text-[11px]">
                    PSSM +{ga.pssm_bits_per_pos} bits/pos
                  </span>
                </>
              )}
              {abRes.fr4_truncated && (
                <span className="px-2 py-0.5 rounded-full bg-amber-50 text-[#A65209] border border-amber-200 font-semibold text-[11px]">
                  FR4 Truncated
                </span>
              )}
            </div>

            {abRes.reason && !abRes.is_antibody && (
              <p className="text-xs text-[#C21E43] font-medium">{abRes.reason}</p>
            )}

            {ga && abRes.is_antibody && (
              <div className="grid grid-cols-1 md:grid-cols-2 gap-2.5 text-xs">
                <div className="p-3 rounded-xl border border-black/8 bg-[#FAF9F5] space-y-1.5">
                  <div className="flex items-center justify-between font-bold text-[#141518]">
                    <span>{lang === 'zh' ? '人源化框架差异位点 (vs 最近人源胚系)' : 'Framework Diffs vs Closest Human Germline'}</span>
                    <span className="font-mono text-[11px] text-[#0B6BCB]">{ga.framework_diff_count} diffs</span>
                  </div>
                  <div className="w-full h-1.5 rounded-full bg-black/8 overflow-hidden">
                    <div
                      className="h-full rounded-full"
                      style={{
                        width: `${Math.min(100, ga.humanness_pct)}%`,
                        background: ga.humanness_pct >= 85 ? '#0B7A56' : ga.humanness_pct >= 75 ? '#0B6BCB' : '#D97706',
                      }}
                    />
                  </div>
                  <div className="flex flex-wrap gap-1 pt-0.5">
                    {(ga.framework_diffs ?? []).slice(0, 14).map((d: any) => (
                      <span
                        key={d.imgt_pos}
                        className={`px-1.5 py-0.5 rounded font-mono text-[10px] border ${
                          d.is_vhh_hallmark
                            ? 'bg-violet-50 text-[#6638CC] border-violet-200 font-bold'
                            : 'bg-white text-[#4B4F58] border-black/10'
                        }`}
                      >
                        {d.region} {d.imgt_pos}: {d.human_germline_aa}→{d.query_aa}
                        {d.is_vhh_hallmark ? ' ★VHH' : ''}
                      </span>
                    ))}
                    {(ga.framework_diffs?.length ?? 0) > 14 && (
                      <span className="text-[10px] text-[#767A86] self-center">+{ga.framework_diffs.length - 14} more</span>
                    )}
                  </div>
                </div>

                <div className="p-3 rounded-xl border border-black/8 bg-[#FAF9F5] space-y-1.5">
                  <div className="flex items-center justify-between font-bold text-[#141518]">
                    <span>{lang === 'zh' ? 'CDR / 框架可开发性序列风险扫描' : 'Sequence Developability Liability Scan'}</span>
                    <span className="font-mono text-[11px] text-[#4B4F58]">{ga.developability_liabilities?.length ?? 0} hits</span>
                  </div>
                  {ga.developability_liabilities?.length ? (
                    <div className="flex flex-wrap gap-1">
                      {ga.developability_liabilities.map((lb: any, i: number) => (
                        <span
                          key={i}
                          className={`inline-flex items-center gap-1 px-1.5 py-0.5 rounded font-mono text-[10px] border ${
                            lb.severity === 'HIGH'
                              ? 'bg-rose-50 text-[#C21E43] border-rose-200 font-bold'
                              : lb.severity === 'MEDIUM'
                              ? 'bg-amber-50 text-[#A65209] border-amber-200'
                              : 'bg-white text-[#4B4F58] border-black/10'
                          }`}
                        >
                          <AlertTriangle className="w-2.5 h-2.5" />
                          {lb.region} #{lb.seq_pos} {lb.type} ({lb.motif})
                        </span>
                      ))}
                    </div>
                  ) : (
                    <p className="text-[11px] text-[#0B7A56] font-semibold">
                      {lang === 'zh' ? '未检出 N-糖基化、脱酰胺、异构化或未配对半胱氨酸风险。' : 'No N-glyc, deamidation, isomerization, or unpaired Cys flags.'}
                    </p>
                  )}
                </div>
              </div>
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
                ? '轻量进化树 + AssayLink 湿实验活性热图叠加（NJ / UPGMA · 零 GPL）'
                : 'Lightweight Phylogram + AssayLink Wet-Lab Heatmap Overlay (NJ / UPGMA)'}
            </h3>
            {wetlabOverlay?.matched_count > 0 && (
              <span className="inline-flex items-center gap-1 px-2 py-0.5 rounded-full bg-emerald-50 text-[#0B7A56] border border-emerald-200 text-[10.5px] font-semibold">
                <FlaskConical className="w-3 h-3" /> {wetlabOverlay.matched_count} wet-lab matched
              </span>
            )}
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
              data-testid="btn-build-tree"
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
