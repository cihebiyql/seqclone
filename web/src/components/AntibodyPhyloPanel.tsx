import React, { useMemo, useRef, useState } from 'react';
import { AlertTriangle, ArrowRightCircle, Download, FlaskConical, GitBranch, ShieldCheck, Sparkles } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob, sanitizeSvgMarkup } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  msaText: string;
  wetlabText: string;
  wetlabOverlay: any | null;
  onSendToBatchCloning?: (fastaText: string, vectorId: string, host: string) => void;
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

const CLINICAL_PRESETS: Array<{ label: string; name: string; seq: string }> = [
  {
    label: 'Cetuximab VH (Chimeric)',
    name: 'Cetuximab_VH',
    seq: 'QVQLKQSGPGLVQPSQSLSITCTVSGFSLTNYGVHWVRQSPGKGLEWLGVIWSGGNTDYNTPFTSRLSINKDNSKSQVFFKMNSLQSNDTAIYYCARALTYYDYEFAYWGQGTLVTVSA',
  },
  {
    label: 'Rituximab VH (Chimeric)',
    name: 'Rituximab_VH',
    seq: 'QVQLQQPGAELVKPGASVKMSCKASGYTFTSYNMHWVKQTPGRGLEWIGAIYPGNGDTSYNQKFKGKATLTADKSSSTAYMQLSSLTSEDSAVYYCARSTYYGGDWYFNVWGAGTTVTVSA',
  },
  {
    label: 'Caplacizumab VHH',
    name: 'Caplacizumab_VHH',
    seq: 'EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS',
  },
  {
    label: 'Trastuzumab VH',
    name: 'Trastuzumab_VH',
    seq: 'EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS',
  },
  {
    label: 'Avelumab VL (λ)',
    name: 'Avelumab_VL',
    seq: 'QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYDVSNRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCSSYTSSSTRVFGTGTKVTVL',
  },
  {
    label: 'PGT145 (33aa CDR3)',
    name: 'PGT145_VH',
    seq: 'QASTMDWIWRILFLVAAATSAHSQVQLVQSGAEVKKPGSSVKVSCKASGNSFSNHDVHWVRQATGQGLEWMGWMSHEGDKTGLAQKFQGRVTITRDSGASTVYMELRGLTADDTAIYYCLTGSKHRLRDYFLYNEYGPNYEEWGDYLATLDVWGHGTAVTVSS',
  },
];

const RISK_BADGE: Record<string, string> = {
  CRITICAL_VHH_HALLMARK: 'bg-violet-50 text-[#6638CC] border-violet-200 font-bold',
  HIGH_VERNIER: 'bg-rose-50 text-[#C21E43] border-rose-200 font-bold',
  HIGH_INTERFACE: 'bg-rose-50 text-[#C21E43] border-rose-200 font-bold',
  MEDIUM_VERNIER_CONSERVATIVE: 'bg-amber-50 text-[#A65209] border-amber-200 font-semibold',
  MEDIUM_INTERFACE_CONSERVATIVE: 'bg-amber-50 text-[#A65209] border-amber-200 font-semibold',
  LOW_SURFACE: 'bg-emerald-50 text-[#0B7A56] border-emerald-200',
};

export function AntibodyPhyloPanel({ lang, msaText, wetlabText, wetlabOverlay, onSendToBatchCloning }: Props) {
  const [abName, setAbName] = useState(CLINICAL_PRESETS[0].name);
  const [abSeq, setAbSeq] = useState(CLINICAL_PRESETS[0].seq);
  const [scheme, setScheme] = useState<'imgt' | 'chothia' | 'kabat'>('imgt');
  const [targetGermline, setTargetGermline] = useState<string>('');
  const [preserveVhh, setPreserveVhh] = useState(true);
  const [treeMethod, setTreeMethod] = useState<'nj' | 'upgma'>('nj');
  const [bootstrapReps, setBootstrapReps] = useState<number>(50);
  const [abRes, setAbRes] = useState<any | null>(null);
  const [humPlan, setHumPlan] = useState<any | null>(null);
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

  const runHumanize = async (seqOverride?: string, nameOverride?: string, germlineOverride?: string | null) => {
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const seqVal = seqOverride ?? abSeq;
      const [numSettled, planSettled] = await Promise.allSettled([
        seqcloneApi.numberAntibody(seqVal, scheme),
        seqcloneApi.humanizeAntibody({
          sequence: seqVal,
          name: nameOverride ?? abName,
          target_germline: (germlineOverride !== undefined ? germlineOverride : targetGermline) || null,
          preserve_vhh_hallmarks: preserveVhh,
        }),
      ]);
      if (reqId !== reqIdRef.current) return;
      if (numSettled.status === 'fulfilled') {
        setAbRes(numSettled.value);
      }
      if (planSettled.status === 'fulfilled') {
        setHumPlan(planSettled.value);
      } else {
        setHumPlan(null);
        setErr(planSettled.reason?.message || 'Humanization plan failed');
      }
      if (numSettled.status === 'rejected' && planSettled.status === 'fulfilled') {
        setErr(numSettled.reason?.message || 'Numbering failed');
      }
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const runExportFigmol = async (format: 'json' | 'csv') => {
    setErr(null);
    try {
      const bundle = await seqcloneApi.exportFigmolAnnotations({
        chain: abRes?.chain_type === 'VL' ? 'L' : 'H',
        construct_id: abName || 'SeqClone_Ab',
        sequence: abSeq,
        include_msa: false,
        include_humanization: true,
      });
      if (format === 'csv') {
        safeDownloadBlob(`${abName || 'seqclone'}_figmol_annotations.csv`, bundle.annotations_csv, 'text/csv;charset=utf-8');
      } else {
        const { annotations_csv: _drop, ...jsonPayload } = bundle;
        safeDownloadBlob(
          `${abName || 'seqclone'}_figmol_annotations.json`,
          JSON.stringify(jsonPayload, null, 2),
          'application/json;charset=utf-8',
        );
      }
    } catch (e: any) {
      setErr(e?.message || 'FigMOL annotation export failed');
    }
  };

  const runTree = async () => {
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.buildTree(msaText || null, 60, treeMethod, wetlabText || null, undefined, bootstrapReps);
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
                ? '抗体 IMGT 编号 · 纯 MIT 胚系 PSSM 人源化顾问（Foote-Winter Vernier 回突变分析）'
                : 'Antibody IMGT Numbering · Pure-MIT Germline PSSM & Humanization Advisor'}
            </h2>
          </div>
          <div className="flex flex-wrap items-center gap-1.5">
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
              className="px-3 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white text-xs font-semibold cursor-pointer transition"
            >
              {lang === 'zh' ? '识别编号' : 'Number'}
            </button>
            <button
              data-testid="btn-humanize-ab"
              disabled={busy}
              onClick={() => void runHumanize()}
              className="px-3.5 py-1.5 rounded-lg bg-[#0B6BCB] hover:bg-[#0958A8] text-white text-xs font-semibold cursor-pointer inline-flex items-center gap-1 transition"
            >
              <Sparkles className="w-3.5 h-3.5" />
              {lang === 'zh' ? '生成人源化方案' : 'Advise Humanization'}
            </button>
          </div>
        </div>

        <div className="flex flex-wrap items-center gap-1.5">
          <span className="text-[11px] font-semibold text-[#767A86]">
            {lang === 'zh' ? '临床/嵌合/VHH 基准:' : 'Clinical Presets:'}
          </span>
          {CLINICAL_PRESETS.map((p) => (
            <button
              key={p.label}
              onClick={() => {
                setAbName(p.name);
                setAbSeq(p.seq);
                setTargetGermline('');
                void runHumanize(p.seq, p.name, '');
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
            <div className="flex flex-wrap items-center justify-between gap-2 text-xs tabular-nums">
              <div className="flex flex-wrap items-center gap-2">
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
              </div>
              {abRes.is_antibody && (
                <div className="flex items-center gap-1.5">
                  <button
                    onClick={() => void runExportFigmol('json')}
                    className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-[11px] font-semibold cursor-pointer"
                  >
                    <Download className="w-3 h-3" /> FigMOL 3D JSON
                  </button>
                  <button
                    onClick={() => void runExportFigmol('csv')}
                    className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-[11px] font-semibold cursor-pointer"
                  >
                    <Download className="w-3 h-3" /> FigMOL CSV
                  </button>
                </div>
              )}
            </div>

            {abRes.reason && !abRes.is_antibody && (
              <p className="text-xs text-[#C21E43] font-medium">{abRes.reason}</p>
            )}

            {abRes.cdrs?.length > 0 && (
              <div className="grid grid-cols-1 md:grid-cols-3 gap-2.5">
                {abRes.cdrs.map((c: any) => (
                  <div key={c.name} className="p-2.5 rounded-xl border border-black/8 bg-[#FAF9F5]">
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

      {/* Round 3: Humanization & Vernier Back-Mutation Advisor + 96-Well Cloning Relay */}
      {humPlan && (
        <div className="sc-card p-4 space-y-3.5">
          <div className="flex flex-wrap items-center justify-between gap-2">
            <div className="flex flex-wrap items-center gap-2">
              <Sparkles className="w-4 h-4 text-[#0B6BCB]" />
              <h3 className="text-sm font-bold text-[#141518]">
                {lang === 'zh'
                  ? `人源化突变顾问 · 目标人胚系 ${humPlan.target_human_germline}（Vernier 关键风险位点: ${humPlan.vernier_risk_count}）`
                  : `Humanization Advisor · Target ${humPlan.target_human_germline} (${humPlan.vernier_risk_count} Vernier sites)`}
              </h3>
            </div>
            <div className="flex flex-wrap items-center gap-1.5 text-xs">
              {humPlan.top_human_germlines?.length > 0 && (
                <select
                  value={targetGermline || humPlan.target_human_germline}
                  onChange={(e) => {
                    const nextG = e.target.value;
                    setTargetGermline(nextG);
                    void runHumanize(abSeq, abName, nextG);
                  }}
                  className="sc-select px-2 py-1 text-xs font-semibold"
                >
                  {humPlan.top_human_germlines.map((g: any) => (
                    <option key={g.allele} value={g.allele}>
                      {g.allele} (WT {g.wt_identity_pct}%)
                    </option>
                  ))}
                </select>
              )}
              {humPlan.chain_type === 'VHH' && (
                <label className="inline-flex items-center gap-1 text-[11px] font-semibold text-[#4B4F58] px-2 py-1 rounded-lg bg-[#FAF9F5] border border-black/8">
                  <input
                    type="checkbox"
                    checked={preserveVhh}
                    onChange={(e) => setPreserveVhh(e.target.checked)}
                  />
                  Preserve VHH 42/49/50/52
                </label>
              )}
              {onSendToBatchCloning && (
                <button
                  data-testid="btn-relay-humanization-cloning"
                  onClick={() => onSendToBatchCloning(humPlan.cloning_fasta, 'pcDNA34_gg', 'human_hek293')}
                  className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg bg-[#0B7A56] hover:bg-[#086244] text-white font-semibold cursor-pointer transition"
                >
                  <ArrowRightCircle className="w-3.5 h-3.5" />
                  {lang === 'zh' ? '一键送入 96 孔板克隆与引物设计' : 'Relay Panel to 96-Well Cloning'}
                </button>
              )}
            </div>
          </div>

          {/* 3-Tier Humanization Candidate Cards */}
          <div className="grid grid-cols-1 md:grid-cols-3 gap-3 tabular-nums">
            {humPlan.variants.map((v: any) => (
              <div
                key={v.tier}
                className={`p-3 rounded-xl border space-y-2 ${
                  v.tier === 'balanced'
                    ? 'bg-sky-50/50 border-sky-300'
                    : 'bg-[#FAF9F5] border-black/8'
                }`}
              >
                <div className="flex items-center justify-between gap-1">
                  <span className="text-xs font-bold text-[#141518]">{v.label}</span>
                  <span className="px-2 py-0.5 rounded-full bg-emerald-50 text-[#0B7A56] border border-emerald-200 text-[11px] font-bold">
                    {v.humanness_pct}% (+{v.delta_humanness_pct}%)
                  </span>
                </div>
                <p className="text-[11px] text-[#4B4F58] leading-snug">{v.summary}</p>
                <div className="flex flex-wrap items-center gap-2 text-[11px] font-mono text-[#141518]">
                  <span>Muts: <b>{v.mutation_count}</b></span>
                  <span>PSSM: <b>+{v.pssm_bits_per_pos}</b></span>
                  <span>CDR: <b className="text-[#0B7A56]">{v.cdr_100pct_preserved ? '100% Kept' : 'WARN'}</b></span>
                  <span>Liab: <b>{v.liability_count}</b></span>
                </div>
                {v.warnings?.length > 0 && (
                  <div className="flex items-start gap-1 text-[10.5px] text-[#A65209]">
                    <AlertTriangle className="w-3 h-3 shrink-0 mt-0.5" />
                    <span>{v.warnings.join(' · ')}</span>
                  </div>
                )}
              </div>
            ))}
          </div>

          {/* Vernier & Framework Diff Table */}
          {humPlan.framework_sites?.length > 0 && (
            <div className="overflow-x-auto max-h-[210px] border border-black/8 rounded-xl">
              <table className="w-full text-left text-[11px] tabular-nums">
                <thead className="bg-[#FAF9F5] text-[#4B4F58] border-b border-black/10 sticky top-0">
                  <tr>
                    <th className="p-2">IMGT</th>
                    <th className="p-2">Kabat</th>
                    <th className="p-2">Region</th>
                    <th className="p-2">WT → Human</th>
                    <th className="p-2">Risk Class</th>
                    <th className="p-2">Rationale (Foote-Winter / Vincke)</th>
                  </tr>
                </thead>
                <tbody>
                  {humPlan.framework_sites.map((s: any) => (
                    <tr key={s.imgt_pos} className="border-b border-black/5">
                      <td className="p-2 font-mono font-bold">{s.imgt_pos}</td>
                      <td className="p-2 font-mono text-[#767A86]">{s.kabat_equiv || '-'}</td>
                      <td className="p-2 font-mono">{s.region}</td>
                      <td className="p-2 font-mono font-bold text-[#0B6BCB]">
                        {s.query_aa} → {s.human_germline_aa}
                      </td>
                      <td className="p-2">
                        <span className={`px-1.5 py-0.5 rounded border text-[10px] font-mono ${RISK_BADGE[s.risk_level] ?? ''}`}>
                          {s.risk_level}
                        </span>
                      </td>
                      <td className="p-2 text-[#4B4F58]">{s.rationale}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </div>
      )}

      {/* Phylogram Card with Vectorized Bootstrap Support + Wet-Lab Heatmap SVG Export */}
      <div className="sc-card p-4 space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex flex-wrap items-center gap-2">
            <GitBranch className="w-4 h-4 text-[#0B6BCB]" />
            <h3 className="text-sm font-bold text-[#141518]">
              {lang === 'zh'
                ? '高速向量化进化树 · Bootstrap 支持率 + AssayLink 湿实验热图导出'
                : 'Vectorized Phylogram · Bootstrap Support & AssayLink Wet-Lab Heatmap'}
            </h3>
            {wetlabOverlay?.matched_count > 0 && (
              <span className="inline-flex items-center gap-1 px-2 py-0.5 rounded-full bg-emerald-50 text-[#0B7A56] border border-emerald-200 text-[10.5px] font-semibold">
                <FlaskConical className="w-3 h-3" /> {wetlabOverlay.matched_count} wet-lab matched
              </span>
            )}
          </div>
          <div className="flex flex-wrap items-center gap-1.5">
            <select
              value={treeMethod}
              onChange={(e) => setTreeMethod(e.target.value as 'nj' | 'upgma')}
              className="sc-select px-2 py-1.5 text-xs font-semibold"
            >
              <option value="nj">Neighbor-Joining (NJ)</option>
              <option value="upgma">UPGMA</option>
            </select>
            <select
              value={bootstrapReps}
              onChange={(e) => setBootstrapReps(Number(e.target.value))}
              className="sc-select px-2 py-1.5 text-xs font-semibold"
              title="Felsenstein column-resampling bootstrap replicates"
            >
              <option value={0}>Bootstrap: Off</option>
              <option value={25}>25× Bootstrap</option>
              <option value={50}>50× Bootstrap</option>
              <option value={100}>100× Bootstrap</option>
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
              <>
                <button
                  onClick={() => safeDownloadBlob('seqclone_tree.nwk', treeRes.newick, 'text/plain;charset=utf-8')}
                  className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-xs font-semibold cursor-pointer transition"
                >
                  <Download className="w-3.5 h-3.5" /> Newick
                </button>
                <button
                  onClick={() => safeDownloadBlob('seqclone_tree.svg', treeRes.svg, 'image/svg+xml;charset=utf-8')}
                  className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-xs font-semibold cursor-pointer transition"
                >
                  <Download className="w-3.5 h-3.5" /> SVG
                </button>
              </>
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
