import React, { useEffect, useMemo, useRef, useState } from 'react';
import { Download, ExternalLink, FileCode2, FlaskConical, Layers, Sparkles, Upload, X } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob, safeLocalDeepLink, sanitizeSvgMarkup } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  msaData: any | null;
  msaText: string;
  wetlabOverlay: any | null;
  demoWetlabCsv: string;
  onMsaTextChange: (txt: string) => void;
  onMsaLoaded: (res: any) => void;
  onWetlabLoaded: (rawText: string, mapped: any | null) => void;
}

const CLUSTAL_COLORS: Record<string, string> = {
  A: '#80A0F0', I: '#80A0F0', L: '#80A0F0', M: '#80A0F0', F: '#80A0F0', W: '#80A0F0', V: '#80A0F0',
  K: '#F01505', R: '#F01505',
  E: '#C048C0', D: '#C048C0',
  N: '#15C015', Q: '#15C015', S: '#15C015', T: '#15C015',
  C: '#F08080',
  G: '#F09048',
  P: '#C0C000',
  H: '#15A4A4', Y: '#15A4A4',
};

const STANDARD_AA = new Set('ACDEFGHIKLMNPQRSTVWY'.split(''));

function formatCanvasAffinity(wrec: any): string {
  const rawAffLbl = String(wrec?.labels?.affinity ?? 'n/a').trim();
  if (!rawAffLbl || rawAffLbl.toLowerCase() === 'n/a') return '-';
  // Never slice or truncate numeric digits/exponents; keep full metric + operator + value (compactly dropping trailing " nM")
  return rawAffLbl.replace(/\s*nM$/i, '');
}

const DEMO_VHH_SS =
  'CCEEEECCCTTEEEEEECCCEEEEEEEECCCTTTCCEEEEEECCCTTEEEEEEECCCTTTCCCEEEEECCCTTEEEEEEECCHHHEEEEEEECCCTTEEEEEEECCCTTCCCCCEEEEEECC';

export function MsaCanvasViewer({
  lang,
  msaData,
  msaText,
  wetlabOverlay,
  demoWetlabCsv,
  onMsaTextChange,
  onMsaLoaded,
  onWetlabLoaded,
}: Props) {
  const [scheme, setScheme] = useState<'espript' | 'clustal'>('espript');
  const [ssTrack, setSsTrack] = useState('');
  const [blockWidth, setBlockWidth] = useState(60);
  const [maxSvgSeqs, setMaxSvgSeqs] = useState(20);
  const [figmolChain, setFigmolChain] = useState('A');
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const [espriptSvg, setEspriptSvg] = useState<string | null>(null);
  const [scrollRow, setScrollRow] = useState(0);
  const [scrollCol, setScrollCol] = useState(0);
  const [selectedLink, setSelectedLink] = useState<any | null>(null);
  const [hoveredWetlab, setHoveredWetlab] = useState<{ seqId: string; rec: any } | null>(null);
  const [canvasWidth, setCanvasWidth] = useState(960);

  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const stageRef = useRef<HTMLDivElement | null>(null);
  const reqIdRef = useRef(0);

  const safeSvg = useMemo(() => (espriptSvg ? sanitizeSvgMarkup(espriptSvg) : ''), [espriptSvg]);
  const safeDeepUrl = useMemo(() => safeLocalDeepLink(selectedLink?.deep_link_url), [selectedLink]);
  const hasWetlab = Boolean(wetlabOverlay && wetlabOverlay.matched_count > 0);
  const affColW = useMemo(() => {
    if (!hasWetlab) return 56;
    const recs = Object.values((wetlabOverlay?.by_sequence_id ?? {}) as Record<string, any>);
    let maxChars = 8;
    for (const r of recs) {
      const len = formatCanvasAffinity(r).length;
      if (len > maxChars) maxChars = len;
    }
    return Math.max(58, Math.min(116, Math.ceil(maxChars * 5.2) + 8));
  }, [hasWetlab, wetlabOverlay]);
  const tmColX = 164 + affColW + 3;
  const monoColX = tmColX + 35;
  const wetlabStripW = hasWetlab ? monoColX + 38 - 148 : 0;
  const labelW = 148 + wetlabStripW;

  useEffect(() => {
    const el = stageRef.current;
    if (!el || typeof ResizeObserver === 'undefined') return;
    const update = () => {
      const w = Math.max(480, Math.floor(el.clientWidth));
      setCanvasWidth(w);
    };
    update();
    const ro = new ResizeObserver(update);
    ro.observe(el);
    return () => ro.disconnect();
  }, [msaData]);

  const loadWetlabText = async (rawTxt: string) => {
    const trimmed = rawTxt.trim();
    if (!trimmed) return;
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const seqIds = (msaData?.sequences ?? []).map((s: any) => String(s.id));
      const res = await seqcloneApi.ingestWetlabOverlay({ text: trimmed, sequence_ids: seqIds });
      if (reqId !== reqIdRef.current) return;
      onWetlabLoaded(trimmed, res);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Wet-lab overlay import failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const runAnalyze = async (overrideText?: string, overrideSs?: string) => {
    const txt = (overrideText ?? msaText).trim();
    if (!txt) return;
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    setEspriptSvg(null);
    try {
      const ssVal = (overrideSs ?? ssTrack).trim();
      const res = await seqcloneApi.analyzeMsa({
        text: txt,
        secondary_structure: ssVal || null,
        max_preview_sequences: 10000,
      });
      if (reqId !== reqIdRef.current) return;
      onMsaLoaded(res);
      setScrollRow(0);
      setScrollCol(0);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'MSA parse failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const run10kBenchmark = async () => {
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    setEspriptSvg(null);
    try {
      const res = await seqcloneApi.benchmarkMsa(10000, 120);
      if (reqId !== reqIdRef.current) return;
      onMsaLoaded(res);
      setScrollRow(0);
      setScrollCol(0);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Benchmark failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const generateEspript = async () => {
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.renderEspriptSvg({
        title: 'SeqClone ESPript Publication Alignment',
        block_width: blockWidth,
        max_sequences: maxSvgSeqs,
        show_plm_tracks: true,
        msa_text: msaData?.num_sequences > 200 ? null : msaText.trim() || null,
        secondary_structure: ssTrack.trim() || null,
        similarity_threshold: msaData?.similarity_threshold ?? null,
      });
      if (reqId !== reqIdRef.current) return;
      setEspriptSvg(res.svg);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'ESPript SVG failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const dynamicCanvasH = useMemo(() => {
    const nRows = msaData?.sequences?.length ?? 6;
    return Math.min(376, Math.max(176, 46 + nRows * 18 + 14));
  }, [msaData]);

  const visCols = useMemo(() => Math.max(1, Math.floor((canvasWidth - labelW) / 14)), [canvasWidth, labelW]);
  const visRows = useMemo(() => Math.max(1, Math.floor((dynamicCanvasH - 46) / 18)), [dynamicCanvasH]);
  const maxScrollRow = useMemo(
    () => Math.max(0, (msaData?.sequences?.length ?? 1) - visRows),
    [msaData, visRows],
  );
  const maxScrollCol = useMemo(
    () => Math.max(0, (msaData?.alignment_length ?? 0) - visCols),
    [msaData, visCols],
  );
  const cdrByMaster = useMemo(() => {
    const m = new Map<number, string>();
    const cdrs = msaData?.tracks?.cdrs ?? [];
    for (const c of cdrs) {
      for (let p = c.start; p <= c.end; p++) m.set(p, c.name);
    }
    return m;
  }, [msaData]);

  useEffect(() => {
    setScrollRow((r) => Math.min(r, maxScrollRow));
    setScrollCol((c) => Math.min(c, maxScrollCol));
  }, [maxScrollRow, maxScrollCol]);

  // Virtualized 60fps HTML5 Canvas MSA renderer + Wet-Lab AssayLink heatmap sidebar
  // Avoids reallocating the GPU backing store on scroll frames (only resizes when W/H/dpr changes).
  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || !msaData) return;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const dpr = window.devicePixelRatio || 1;
    const W = canvasWidth;
    const H = dynamicCanvasH;
    const targetW = Math.round(W * dpr);
    const targetH = Math.round(H * dpr);
    if (canvas.width !== targetW || canvas.height !== targetH) {
      canvas.width = targetW;
      canvas.height = targetH;
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    ctx.fillStyle = '#FFFFFF';
    ctx.fillRect(0, 0, W, H);

    const cellW = 14;
    const rowH = 18;
    const topBarH = 46;
    const seqs = msaData.sequences ?? [];
    const espCls = msaData.espript_class ?? [];
    const esmc = msaData.tracks?.esmc_conservation ?? [];
    const masterPos = msaData.master_seq_positions ?? [];
    const wlMap: Record<string, any> = wetlabOverlay?.by_sequence_id ?? {};

    ctx.fillStyle = '#FAF9F5';
    ctx.fillRect(0, 0, W, topBarH);
    ctx.strokeStyle = '#E2E4E9';
    ctx.beginPath();
    ctx.moveTo(0, topBarH);
    ctx.lineTo(W, topBarH);
    ctx.stroke();

    ctx.font = 'bold 10px Arial, sans-serif';
    ctx.fillStyle = '#4B4F58';
    ctx.fillText(
      `Rows ${scrollRow + 1}–${Math.min(seqs.length, scrollRow + visRows)} / ${msaData.num_sequences.toLocaleString()}`,
      10,
      18,
    );
    ctx.fillStyle = '#0B7A56';
    const esmcSrc = msaData.tracks_provenance?.esmc_conservation === 'user_esmc_track' ? 'ESMC' : 'MSA Cons.';
    ctx.fillText(`${esmcSrc} / IMGT CDR`, 10, 36);

    if (hasWetlab) {
      ctx.font = 'bold 8.5px Arial, sans-serif';
      ctx.fillStyle = '#767A86';
      ctx.fillText('QC', 148, 36);
      ctx.fillText('Affin. (nM)', 166, 36);
      ctx.fillText('Tm', tmColX + 2, 36);
      ctx.fillText('Mono', monoColX + 2, 36);
    }

    const alnLen = msaData.alignment_length ?? 0;
    const endCol = Math.min(alnLen, scrollCol + visCols);
    for (let c = scrollCol; c < endCol; c++) {
      const x = labelW + (c - scrollCol) * cellW;
      if ((c + 1) % 10 === 0 || c === 0) {
        ctx.fillStyle = '#4B4F58';
        ctx.font = 'bold 9px Arial, sans-serif';
        ctx.fillText(String(c + 1), x + 1, 14);
      }
      const ev = esmc[c] ?? 0;
      if (ev > 0) {
        ctx.fillStyle = '#0D9488';
        ctx.fillRect(x + 2, 34 - ev * 12, cellW - 4, ev * 12);
      }
      const mp = masterPos[c];
      if (mp && cdrByMaster.has(mp)) {
        const cn = cdrByMaster.get(mp)!;
        ctx.fillStyle = cn.includes('3') ? '#6638CC' : cn.includes('2') ? '#0B7A56' : '#0B6BCB';
        ctx.fillRect(x, 37, cellW, 5);
      }
    }

    const endRow = Math.min(seqs.length, scrollRow + visRows);
    for (let r = scrollRow; r < endRow; r++) {
      const y = topBarH + (r - scrollRow) * rowH;
      const rec = seqs[r];
      ctx.fillStyle = r % 2 === 1 ? '#FAF9F5' : '#FFFFFF';
      ctx.fillRect(0, y, labelW, rowH);
      ctx.fillStyle = r === 0 ? '#141518' : '#4B4F58';
      ctx.font = r === 0 ? 'bold 10.5px Arial, sans-serif' : '10px Arial, sans-serif';
      ctx.fillText(String(rec.id).slice(0, 18), 10, y + 13);

      // Render aligned wet-lab AssayLink heatmap pills beside sequence name
      if (hasWetlab) {
        const wrec = wlMap[rec.id];
        if (wrec) {
          ctx.fillStyle = wrec.colors.qc;
          ctx.beginPath();
          ctx.arc(154, y + 9, 4, 0, Math.PI * 2);
          ctx.fill();

          const drawCell = (x: number, w: number, col: string, txt: string, dashed = false) => {
            ctx.fillStyle = col;
            ctx.fillRect(x, y + 2, w, rowH - 4);
            if (dashed) {
              ctx.save();
              ctx.strokeStyle = '#FFFFFF';
              ctx.setLineDash([2, 2]);
              ctx.strokeRect(x + 0.5, y + 2.5, w - 1, rowH - 5);
              ctx.restore();
            }
            ctx.fillStyle = '#FFFFFF';
            ctx.font = 'bold 8px Consolas, monospace';
            // Use maxWidth scaling instead of string slicing so numeric digits/exponents are NEVER truncated
            ctx.fillText(txt, x + 3, y + 12, w - 6);
          };
          const affTxt = formatCanvasAffinity(wrec);
          const isCensored = wrec.styles?.affinity === 'censored_dashed';
          const tmTxt = wrec.tm_c != null ? `${wrec.tm_c.toFixed(0)}°` : '-';
          const moTxt = wrec.monomer_pct != null ? `${wrec.monomer_pct.toFixed(0)}%` : '-';
          drawCell(164, affColW, wrec.colors.affinity, affTxt, isCensored);
          drawCell(tmColX, 32, wrec.colors.tm, tmTxt);
          drawCell(monoColX, 34, wrec.colors.monomer, moTxt);
        }
      }

      const seq = rec.sequence;
      ctx.font = 'bold 11px Consolas, monospace';
      for (let c = scrollCol; c < endCol; c++) {
        const ch = seq[c] || '-';
        const isGap = ch === '-' || ch === '.';
        const isStandardAa = STANDARD_AA.has(ch);
        const x = labelW + (c - scrollCol) * cellW;
        if (scheme === 'espript') {
          const cls = espCls[c];
          if (isGap) {
            ctx.fillStyle = '#FFFFFF';
            ctx.fillRect(x, y, cellW, rowH);
            ctx.fillStyle = '#94A3B8';
          } else if (!isStandardAa) {
            ctx.fillStyle = '#FFFFFF';
            ctx.fillRect(x, y, cellW, rowH);
            ctx.fillStyle = '#64748B';
          } else if (cls === 'strict') {
            ctx.fillStyle = '#C81E1E';
            ctx.fillRect(x, y, cellW, rowH);
            ctx.fillStyle = '#FFFFFF';
          } else if (cls === 'similar') {
            ctx.fillStyle = '#FFF1F2';
            ctx.fillRect(x, y, cellW, rowH);
            ctx.fillStyle = '#B91C1C';
          } else {
            ctx.fillStyle = '#1E293B';
          }
        } else {
          const bg = isGap ? '#FFFFFF' : (CLUSTAL_COLORS[ch] ?? '#F1F5F9');
          ctx.fillStyle = bg;
          ctx.fillRect(x, y, cellW, rowH);
          ctx.fillStyle = isGap ? '#94A3B8' : '#141518';
        }
        ctx.fillText(ch, x + 3, y + 13);
      }
    }
  }, [msaData, scheme, scrollRow, scrollCol, canvasWidth, dynamicCanvasH, wetlabOverlay, hasWetlab, affColW, tmColX, monoColX, labelW, visCols, visRows, cdrByMaster]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || !msaData) return;
    const onWheel = (e: WheelEvent) => {
      e.preventDefault();
      if (e.shiftKey) {
        setScrollCol((c) => Math.max(0, Math.min(maxScrollCol, c + (e.deltaY > 0 ? 6 : -6))));
      } else {
        setScrollRow((r) => Math.max(0, Math.min(maxScrollRow, r + (e.deltaY > 0 ? 15 : -15))));
      }
    };
    canvas.addEventListener('wheel', onWheel, { passive: false });
    return () => canvas.removeEventListener('wheel', onWheel);
  }, [msaData, maxScrollCol, maxScrollRow]);

  const handleCanvasMove = (e: React.MouseEvent<HTMLCanvasElement>) => {
    if (!hasWetlab || !msaData || !canvasRef.current) return;
    const rect = canvasRef.current.getBoundingClientRect();
    const y = ((e.clientY - rect.top) / Math.max(1, rect.height)) * dynamicCanvasH;
    if (y < 46) {
      setHoveredWetlab(null);
      return;
    }
    const rowIdx = scrollRow + Math.floor((y - 46) / 18);
    const seqRec = msaData.sequences?.[rowIdx];
    const wl = seqRec ? wetlabOverlay?.by_sequence_id?.[seqRec.id] : null;
    if (seqRec && wl) {
      setHoveredWetlab({ seqId: seqRec.id, rec: wl });
    } else {
      setHoveredWetlab(null);
    }
  };

  const handleCanvasClick = async (e: React.MouseEvent<HTMLCanvasElement>) => {
    if (!msaData || !canvasRef.current) return;
    const rect = canvasRef.current.getBoundingClientRect();
    const clickX = ((e.clientX - rect.left) / Math.max(1, rect.width)) * canvasWidth;
    if (clickX < labelW) return;
    const col = scrollCol + Math.floor((clickX - labelW) / 14);
    if (col < 0 || col >= (msaData.alignment_length ?? 0)) return;
    const mp = msaData.master_seq_positions?.[col];
    if (mp) {
      try {
        const link = await seqcloneApi.figmolLink(figmolChain, mp);
        setSelectedLink(link);
      } catch (ex: any) {
        setErr(ex?.message || 'Failed to create FigMOL 3D link');
      }
    }
  };

  return (
    <div className="space-y-4">
      <div className="sc-card p-4 space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <Layers className="w-4 h-4 text-[#0B6BCB]" />
            <h2 className="text-sm font-bold text-[#141518]">
              {lang === 'zh'
                ? '现代 Web Canvas 万序列 MSA + AssayLink 湿实验热图 + ESPript 矢量引擎'
                : 'HiDPI Canvas 10k-Seq MSA + AssayLink Wet-Lab Heatmap & ESPript Engine'}
            </h2>
          </div>
          <div className="flex flex-wrap items-center gap-1.5">
            <button
              onClick={async () => {
                try {
                  const txt = await seqcloneApi.getSample('sample_msa_vhh.fasta');
                  onMsaTextChange(txt);
                  void runAnalyze(txt);
                } catch (e: any) {
                  setErr(e?.message || 'Sample load failed');
                }
              }}
              className="px-2.5 py-1.5 rounded-lg bg-[#F1EFE9] hover:bg-[#E7E4DC] text-xs font-semibold text-[#141518] cursor-pointer transition"
            >
              {lang === 'zh' ? '加载 VHH 算例' : 'Load VHH Sample'}
            </button>
            <button
              onClick={() => {
                setSsTrack(DEMO_VHH_SS);
                void runAnalyze(msaText, DEMO_VHH_SS);
              }}
              className="px-2.5 py-1.5 rounded-lg bg-sky-50 hover:bg-sky-100 text-[#084E96] border border-sky-200/80 text-xs font-semibold cursor-pointer transition"
            >
              {lang === 'zh' ? '载入示例 2° 结构' : 'Demo 2° Struct'}
            </button>
            <button
              data-testid="btn-demo-wetlab"
              disabled={busy || !demoWetlabCsv}
              onClick={() => void loadWetlabText(demoWetlabCsv)}
              className="px-2.5 py-1.5 rounded-lg bg-emerald-50 hover:bg-emerald-100 text-[#0B7A56] border border-emerald-200/80 text-xs font-semibold cursor-pointer inline-flex items-center gap-1 transition"
            >
              <FlaskConical className="w-3.5 h-3.5" />
              {lang === 'zh' ? '载入湿实验回流示例' : 'Load AssayLink Demo'}
            </button>
            <label className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] text-xs font-semibold text-[#141518] cursor-pointer transition">
              <Upload className="w-3.5 h-3.5" /> AssayLink CSV/JSON
              <input
                type="file"
                accept=".csv,.tsv,.json"
                className="hidden"
                onChange={async (e) => {
                  const f = e.target.files?.[0];
                  if (!f) return;
                  void loadWetlabText(await f.text());
                }}
              />
            </label>
            <button
              data-testid="btn-benchmark-10k"
              disabled={busy}
              onClick={run10kBenchmark}
              className="px-2.5 py-1.5 rounded-lg bg-violet-50 hover:bg-violet-100 text-[#6638CC] border border-violet-200/80 text-xs font-semibold cursor-pointer inline-flex items-center gap-1 transition"
            >
              <Sparkles className="w-3.5 h-3.5" />
              {lang === 'zh' ? '压测 10,000 条秒开' : '10k Stress'}
            </button>
            <button
              data-testid="btn-analyze-msa"
              disabled={busy}
              onClick={() => void runAnalyze()}
              className="px-3.5 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white text-xs font-semibold cursor-pointer transition"
            >
              {busy ? (lang === 'zh' ? '解析中…' : 'Running…') : lang === 'zh' ? '解析比对' : 'Analyze MSA'}
            </button>
          </div>
        </div>

        <textarea
          data-testid="msa-textarea"
          value={msaText}
          onChange={(e) => onMsaTextChange(e.target.value)}
          rows={4}
          placeholder="Paste FASTA / A3M / Stockholm / Clustal alignment..."
          className="w-full p-2.5 sc-input font-mono text-[11px]"
        />
        <div className="flex flex-wrap items-center gap-2 text-xs">
          <span className="font-semibold text-[#4B4F58]">{lang === 'zh' ? '2° 结构轨道 (H/E/T/C):' : '2° Struct track:'}</span>
          <input
            value={ssTrack}
            onChange={(e) => setSsTrack(e.target.value.toUpperCase())}
            placeholder="Optional DSSP track (H=α-helix, E=β-strand, T=turn, C=coil)"
            className="flex-1 min-w-[220px] px-2.5 py-1 sc-input font-mono text-[11px]"
          />
          <label className="inline-flex items-center gap-1 text-[11px] font-semibold text-[#4B4F58]">
            FigMOL Chain:
            <select value={figmolChain} onChange={(e) => setFigmolChain(e.target.value)} className="sc-select px-1.5 py-1 text-[11px]">
              {['A', 'B', 'H', 'L', 'C', 'D'].map((ch) => (
                <option key={ch} value={ch}>
                  {ch}
                </option>
              ))}
            </select>
          </label>
        </div>
        {err && <p className="text-xs text-[#C21E43] font-semibold">{err}</p>}
      </div>

      {msaData && (
        <div className="sc-card p-4 space-y-3">
          <div className="flex flex-wrap items-center justify-between gap-2 text-xs">
            <div className="flex flex-wrap items-center gap-2 tabular-nums">
              <span className="px-2.5 py-0.5 rounded-full bg-[#141518] text-white font-bold">
                {msaData.num_sequences.toLocaleString()} seqs × {msaData.alignment_length} cols
              </span>
              <span className="px-2.5 py-0.5 rounded-full bg-rose-50 text-[#C81E1E] border border-rose-200 font-semibold">
                Strict: {msaData.strict_conserved_columns}
              </span>
              <span className="px-2.5 py-0.5 rounded-full bg-sky-50 text-[#084E96] border border-sky-200 font-semibold">
                Mean ID: {msaData.mean_identity_to_master_pct}%
              </span>
              {msaData.tracks?.cdrs?.length > 0 && (
                <span className="px-2.5 py-0.5 rounded-full bg-violet-50 text-[#6638CC] border border-violet-200 font-semibold">
                  IMGT CDRs: {msaData.tracks.cdrs.map((c: any) => `${c.name}(${c.length})`).join(' · ')}
                </span>
              )}
              {hasWetlab && (
                <span className="inline-flex items-center gap-1 px-2.5 py-0.5 rounded-full bg-emerald-50 text-[#0B7A56] border border-emerald-200 font-semibold">
                  <FlaskConical className="w-3 h-3" />
                  Wet-Lab: {wetlabOverlay.matched_count}/{msaData.num_sequences}
                  <button
                    type="button"
                    onClick={() => onWetlabLoaded('', null)}
                    className="ml-0.5 hover:text-[#C21E43] cursor-pointer"
                    title="Clear wet-lab overlay"
                  >
                    <X className="w-3 h-3" />
                  </button>
                </span>
              )}
            </div>
            <div className="flex flex-wrap items-center gap-1.5">
              {(['espript', 'clustal'] as const).map((sc) => (
                <button
                  key={sc}
                  onClick={() => setScheme(sc)}
                  className={`px-2.5 py-1 rounded-lg border text-[11px] font-semibold cursor-pointer transition ${
                    scheme === sc
                      ? 'bg-[#141518] text-white border-[#141518]'
                      : 'bg-white text-[#4B4F58] border-black/10 hover:bg-[#F1EFE9]'
                  }`}
                >
                  {sc === 'espript' ? 'ESPript Red' : 'ClustalX'}
                </button>
              ))}
              <select
                value={blockWidth}
                onChange={(e) => setBlockWidth(Number(e.target.value))}
                className="sc-select px-2 py-1 text-[11px] font-semibold"
              >
                <option value={40}>40 cols/row</option>
                <option value={60}>60 cols/row</option>
                <option value={80}>80 cols/row</option>
              </select>
              <select
                value={maxSvgSeqs}
                onChange={(e) => setMaxSvgSeqs(Number(e.target.value))}
                className="sc-select px-2 py-1 text-[11px] font-semibold"
              >
                <option value={12}>Top 12</option>
                <option value={20}>Top 20</option>
                <option value={40}>Top 40</option>
              </select>
              <button
                data-testid="btn-espript-svg"
                disabled={busy}
                onClick={generateEspript}
                className="px-3 py-1 rounded-lg bg-[#C81E1E] hover:bg-[#A61717] text-white text-[11px] font-semibold cursor-pointer inline-flex items-center gap-1 transition"
              >
                <FileCode2 className="w-3.5 h-3.5" />
                {lang === 'zh' ? '一键 ESPript 矢量 SVG' : 'ESPript Vector SVG'}
              </button>
            </div>
          </div>

          <div ref={stageRef} className="w-full">
            <canvas
              data-testid="msa-canvas"
              ref={canvasRef}
              onClick={handleCanvasClick}
              onMouseMove={handleCanvasMove}
              onMouseLeave={() => setHoveredWetlab(null)}
              style={{ width: '100%', height: dynamicCanvasH }}
              className="rounded-xl border border-black/10 cursor-crosshair block"
            />
          </div>

          {hoveredWetlab && (
            <div className="px-3 py-2 rounded-xl bg-[#FAF9F5] border border-black/10 flex flex-wrap items-center gap-3 text-xs tabular-nums">
              <span className="font-bold text-[#141518]">{hoveredWetlab.seqId}</span>
              {hoveredWetlab.rec.well && <span className="font-mono text-[#767A86]">Well {hoveredWetlab.rec.well}</span>}
              <span className="font-semibold" style={{ color: hoveredWetlab.rec.colors.qc }}>
                QC: {hoveredWetlab.rec.qc_status}
                {hoveredWetlab.rec.qc_status_raw && hoveredWetlab.rec.qc_status === 'UNRECOGNIZED'
                  ? ` (${hoveredWetlab.rec.qc_status_raw})`
                  : hoveredWetlab.rec.qc_status_source === 'inferred_from_metrics'
                    ? ' (inferred)'
                    : ''}
              </span>
              <span>
                Affinity:{' '}
                <b>
                  {Object.keys(hoveredWetlab.rec.affinity_metrics ?? {}).length > 1
                    ? Object.values(hoveredWetlab.rec.affinity_metrics)
                        .map((m: any) => m.label)
                        .join(' · ')
                    : hoveredWetlab.rec.labels.affinity}
                </b>
              </span>
              <span>Tm: <b>{hoveredWetlab.rec.labels.tm}</b></span>
              <span>Monomer: <b>{hoveredWetlab.rec.labels.monomer}</b></span>
              {hoveredWetlab.rec.expression_mg_l != null && <span>Titer: <b>{hoveredWetlab.rec.expression_mg_l} mg/L</b></span>}
              {hoveredWetlab.rec.qc_alarms?.length > 0 && (
                <span className="text-[#C21E43] font-mono text-[11px]">{hoveredWetlab.rec.qc_alarms.join(' · ')}</span>
              )}
            </div>
          )}

          <div className="flex flex-wrap items-center justify-between gap-2 text-[11px] text-[#767A86]">
            <span>
              {lang === 'zh'
                ? '滚轮上下滚动万条序列 · Shift+滚轮左右滑动 · 悬停查看湿实验数值 · 点击任意列生成 FigMOL 3D 深链'
                : 'Scroll rows · Shift+Scroll columns · Hover for wet-lab assay details · Click column for FigMOL 3D link'}
            </span>
            <div className="flex items-center gap-3 tabular-nums">
              <label className="flex items-center gap-1.5">
                Row:
                <input
                  data-testid="msa-scroll-row"
                  type="range"
                  min={0}
                  max={maxScrollRow}
                  value={Math.min(scrollRow, maxScrollRow)}
                  onChange={(e) => setScrollRow(Number(e.target.value))}
                />
              </label>
              <label className="flex items-center gap-1.5">
                Col:
                <input
                  data-testid="msa-scroll-col"
                  type="range"
                  min={0}
                  max={maxScrollCol}
                  value={Math.min(scrollCol, maxScrollCol)}
                  onChange={(e) => setScrollCol(Number(e.target.value))}
                />
              </label>
            </div>
          </div>

          {selectedLink && (
            <div className="p-2.5 rounded-xl bg-sky-50/90 border border-sky-200 flex flex-wrap items-center justify-between gap-2 text-xs">
              <div>
                <span className="font-bold text-[#084E96]">
                  {lang === 'zh' ? 'FigMOL 3D 联动' : 'FigMOL 3D Link'} · Chain {selectedLink.chain}:{selectedLink.auth_seq_id}
                </span>
                <span className="ml-2 font-mono text-[11px] text-[#0B6BCB]">
                  {lang === 'zh'
                    ? selectedLink.figmol_nl_command
                    : selectedLink.figmol_mcp_call?.arguments?.instruction ||
                      `highlight residue ${selectedLink.chain}:${selectedLink.auth_seq_id}`}
                </span>
              </div>
              {safeDeepUrl && (
                <a
                  href={safeDeepUrl}
                  target="_blank"
                  rel="noreferrer"
                  className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg bg-[#0B6BCB] text-white font-semibold hover:bg-[#0958A8]"
                >
                  <ExternalLink className="w-3.5 h-3.5" /> {lang === 'zh' ? '在 FigMOL 中高亮 3D' : 'Focus in FigMOL 3D'}
                </a>
              )}
            </div>
          )}
        </div>
      )}

      {safeSvg && (
        <div className="sc-card p-4 space-y-2.5">
          <div className="flex items-center justify-between">
            <div>
              <h3 className="text-xs font-bold text-[#141518]">
                {lang === 'zh'
                  ? 'ESPript 出版级分层矢量 SVG（支持 Illustrator / Inkscape 图层独立编辑）'
                  : 'Publication Layered ESPript Vector SVG (Illustrator / Inkscape Editable)'}
              </h3>
              <p className="text-[11px] text-[#767A86]">
                {lang === 'zh'
                  ? '红底白字严格保守位点 · 合并相似性蓝框 · 零重叠 CDR 标注 · 共识行与 PLM 保守性轨道'
                  : 'Strict crimson-white identity · Merged similarity frames · Non-clipping CDR callouts · Consensus & PLM tracks'}
              </p>
            </div>
            <button
              onClick={() => safeDownloadBlob('seqclone_espript.svg', espriptSvg || safeSvg, 'image/svg+xml;charset=utf-8')}
              className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white text-xs font-semibold cursor-pointer transition"
            >
              <Download className="w-3.5 h-3.5" /> {lang === 'zh' ? '下载矢量 SVG' : 'Download SVG'}
            </button>
          </div>
          <div
            className="overflow-x-auto border border-black/8 rounded-xl p-3 bg-white"
            dangerouslySetInnerHTML={{ __html: safeSvg }}
          />
        </div>
      )}
    </div>
  );
}
