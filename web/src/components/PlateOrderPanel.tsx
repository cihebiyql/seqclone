import React, { useMemo, useRef, useState } from 'react';
import { Download, Grid3X3, ShieldCheck } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { safeDownloadBlob } from '../utils/safeSvg';

interface Props {
  lang: 'zh' | 'en';
  batchRes: any | null;
}

export function PlateOrderPanel({ lang, batchRes }: Props) {
  const [plateFormat, setPlateFormat] = useState<96 | 384>(96);
  const [fillOrder, setFillOrder] = useState<'row' | 'col'>('row');
  const [vendor, setVendor] = useState<'twist' | 'idt'>('twist');
  const [plateName, setPlateName] = useState('Plate_01');
  const [plateRes, setPlateRes] = useState<any | null>(null);
  const [activePlateName, setActivePlateName] = useState<string>('');
  const [selectedWell, setSelectedWell] = useState<any | null>(null);
  const [vendorPreview, setVendorPreview] = useState<any | null>(null);
  const [oauthToken, setOauthToken] = useState('');
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState<string | null>(null);
  const reqIdRef = useRef(0);

  const generatePlate = async () => {
    if (!batchRes?.constructs?.length) return;
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    setVendorPreview(null);
    try {
      const res = await seqcloneApi.orderPlate({
        plate_format: plateFormat,
        fill_order: fillOrder,
        vendor,
        plate_name: plateName,
        strict: true,
        constructs: batchRes.constructs,
        vector_name: batchRes.vector_name,
      });
      if (reqId !== reqIdRef.current) return;
      setPlateRes(res);
      const firstPlate = res.plate_names?.[0] || res.plate_name;
      setActivePlateName(firstPlate);
      setSelectedWell(res.wells?.[0] ?? null);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Plate generation failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  const runVendorPrecheck = async (dryRun: boolean) => {
    if (!plateRes) return;
    const reqId = ++reqIdRef.current;
    setBusy(true);
    setErr(null);
    try {
      const res = await seqcloneApi.vendorCheck({
        vendor: plateRes.vendor || vendor,
        constructs: plateRes.wells.map((w: any) => ({ id: w.construct_id, sequence: w.sequence })),
        oauth_token: dryRun ? undefined : oauthToken,
        dry_run: dryRun,
      });
      if (reqId === reqIdRef.current) setVendorPreview(res);
    } catch (e: any) {
      if (reqId === reqIdRef.current) setErr(e?.message || 'Vendor check failed');
    } finally {
      if (reqId === reqIdRef.current) setBusy(false);
    }
  };

  // Use the generated plate's ACTUAL format & active plate filter (zero multi-plate A1 collision!)
  const renderedFormat: 96 | 384 = plateRes?.plate_format === 384 ? 384 : 96;
  const currentPlate = activePlateName || plateRes?.plate_names?.[0] || plateRes?.plate_name || '';

  const wellMap = useMemo(() => {
    const m = new Map<string, any>();
    for (const w of plateRes?.wells ?? []) {
      if (!currentPlate || w.plate === currentPlate) {
        m.set(w.well, w);
      }
    }
    return m;
  }, [plateRes, currentPlate]);

  const rows = renderedFormat === 96 ? 'ABCDEFGH'.split('') : 'ABCDEFGHIJKLMNOP'.split('');
  const cols = Array.from({ length: renderedFormat === 96 ? 12 : 24 }, (_, i) => i + 1);

  return (
    <div className="space-y-4">
      <div className="sc-card p-4 space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <Grid3X3 className="w-4 h-4 text-[#0B6BCB]" />
            <h2 className="text-sm font-bold text-[#141518]">
              {lang === 'zh'
                ? '96 / 384 多板排布 · Twist / IDT 合规下单 CSV 与 AssayLink 映射'
                : '96/384 Multi-Plate Layout & Twist/IDT Compliant Order Engine'}
            </h2>
          </div>
          <div className="flex flex-wrap items-center gap-1.5 text-xs">
            <select value={plateFormat} onChange={(e) => setPlateFormat(Number(e.target.value) as 96 | 384)} className="sc-select px-2 py-1.5 font-medium">
              <option value={96}>96-Well Plate</option>
              <option value={384}>384-Well Plate</option>
            </select>
            <select value={fillOrder} onChange={(e) => setFillOrder(e.target.value as 'row' | 'col')} className="sc-select px-2 py-1.5 font-medium">
              <option value="row">{lang === 'zh' ? '按行排布 (A1→A12)' : 'Row-major (A1→A12)'}</option>
              <option value="col">{lang === 'zh' ? '按列排布 (A1→H1)' : 'Col-major (A1→H1)'}</option>
            </select>
            <select value={vendor} onChange={(e) => setVendor(e.target.value as any)} className="sc-select px-2 py-1.5 font-medium">
              <option value="twist">Twist Bioscience CSV</option>
              <option value="idt">IDT eBlocks/gBlocks CSV</option>
            </select>
            <input value={plateName} onChange={(e) => setPlateName(e.target.value)} className="w-28 px-2.5 py-1.5 sc-input text-xs" />
            <button
              data-testid="btn-build-plate"
              disabled={!batchRes || busy}
              onClick={generatePlate}
              className="px-3.5 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white font-semibold disabled:opacity-40 cursor-pointer transition"
            >
              {busy ? (lang === 'zh' ? '排板中…' : 'Plating…') : lang === 'zh' ? '生成孔板与下单表' : 'Build Plate & CSV'}
            </button>
          </div>
        </div>
        {!batchRes && (
          <p className="text-xs text-[#767A86]">
            {lang === 'zh' ? '请先在「96/384 批量克隆」标签页完成至少 1 批序列组装。' : 'Run Batch Cloning first to populate the plate.'}
          </p>
        )}
        {err && <p className="text-xs text-[#C21E43] font-semibold">{err}</p>}
      </div>

      {plateRes && (
        <div className="sc-card p-4 space-y-3.5">
          <div className="flex flex-wrap items-center justify-between gap-2 text-xs tabular-nums">
            <div className="flex flex-wrap items-center gap-2">
              <span className="px-2.5 py-0.5 rounded-full bg-emerald-50 text-[#0B7A56] border border-emerald-200 font-bold">
                STANDARD: {plateRes.tier_counts.STANDARD}
              </span>
              <span className="px-2.5 py-0.5 rounded-full bg-amber-50 text-[#A65209] border border-amber-200 font-bold">
                COMPLEX: {plateRes.tier_counts.COMPLEX}
              </span>
              <span className="px-2.5 py-0.5 rounded-full bg-rose-50 text-[#C21E43] border border-rose-200 font-bold">
                RISK: {plateRes.tier_counts.NOT_ACCEPTED_RISK}
              </span>
              {plateRes.rejected_count > 0 && (
                <span className="px-2.5 py-0.5 rounded-full bg-[#C21E43] text-white font-bold">
                  {lang === 'zh' ? `已拦截未入板: ${plateRes.rejected_count}` : `Rejected: ${plateRes.rejected_count}`}
                </span>
              )}
              {plateRes.plate_names?.length > 1 && (
                <select
                  value={currentPlate}
                  onChange={(e) => setActivePlateName(e.target.value)}
                  className="sc-select px-2 py-0.5 text-xs font-bold"
                >
                  {plateRes.plate_names.map((pn: string) => (
                    <option key={pn} value={pn}>
                      {pn}
                    </option>
                  ))}
                </select>
              )}
            </div>
            <div className="flex items-center gap-1.5">
              <button
                onClick={() => safeDownloadBlob(`${plateRes.plate_name}_${plateRes.vendor}.csv`, plateRes.order_csv, 'text/csv;charset=utf-8')}
                className="inline-flex items-center gap-1 px-3 py-1.5 rounded-lg bg-[#141518] hover:bg-[#2A2D34] text-white font-semibold cursor-pointer transition"
              >
                <Download className="w-3.5 h-3.5" /> {plateRes.vendor.toUpperCase()} CSV
              </button>
              <button
                onClick={() =>
                  safeDownloadBlob(
                    `${plateRes.plate_name}_assaylink_map.json`,
                    JSON.stringify(plateRes.assaylink_plate_map, null, 2),
                    'application/json;charset=utf-8',
                  )
                }
                className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] font-semibold cursor-pointer transition"
              >
                <Download className="w-3.5 h-3.5" /> AssayLink Plate Map JSON
              </button>
            </div>
          </div>

          {plateRes.rejected && plateRes.rejected.length > 0 && (
            <div className="p-2.5 rounded-xl bg-rose-50 border border-rose-200 text-xs text-rose-900 space-y-1">
              <div className="font-bold">
                {lang === 'zh'
                  ? `严格门禁已拦截 ${plateRes.rejected.length} 个不合规构体（未写入下单 CSV）：`
                  : `Strict mode rejected ${plateRes.rejected.length} construct(s) from plate & order CSV:`}
              </div>
              <ul className="list-disc pl-4 space-y-0.5 text-[11px]">
                {plateRes.rejected.slice(0, 12).map((r: any, i: number) => (
                  <li key={i}>
                    <span className="font-mono font-semibold">{r.construct_id}</span> — {r.reason}
                  </li>
                ))}
              </ul>
            </div>
          )}

          <div className="grid grid-cols-1 xl:grid-cols-12 gap-4 items-start">
            <div className="xl:col-span-8 overflow-x-auto">
              <table className="border-collapse text-[10px]">
                <thead>
                  <tr>
                    <th className="p-1 text-[#767A86]"></th>
                    {cols.map((c) => (
                      <th key={c} className="p-1 text-center font-mono text-[#767A86]">
                        {c}
                      </th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {rows.map((r) => (
                    <tr key={r}>
                      <td className="p-1 font-mono font-bold text-[#4B4F58]">{r}</td>
                      {cols.map((c) => {
                        const wid = `${r}${c}`;
                        const w = wellMap.get(wid);
                        const isSelected = selectedWell && selectedWell.well === wid && selectedWell.plate === currentPlate;
                        const bg = !w
                          ? 'bg-[#F1EFE9] border-black/10 text-transparent'
                          : w.complexity.tier === 'STANDARD'
                          ? 'bg-[#0B7A56] border-emerald-700 text-white'
                          : w.complexity.tier === 'COMPLEX'
                          ? 'bg-amber-400 border-amber-500 text-[#141518]'
                          : 'bg-[#C21E43] border-rose-700 text-white';
                        return (
                          <td key={wid} className="p-0.5">
                            <button
                              type="button"
                              disabled={!w}
                              onClick={() => w && setSelectedWell(w)}
                              title={w ? `${w.plate}:${wid} · ${w.construct_id} (${w.order_fragment_bp} bp · ${w.complexity.tier})` : `${wid}: empty`}
                              className={`w-7 h-7 rounded-full border flex items-center justify-center font-mono text-[8.5px] font-bold transition ${bg} ${
                                w ? 'cursor-pointer hover:scale-105' : 'cursor-default'
                              } ${isSelected ? 'ring-2 ring-[#0B6BCB] ring-offset-1' : ''}`}
                            >
                              {w ? w.well : ''}
                            </button>
                          </td>
                        );
                      })}
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>

            {selectedWell && (
              <div className="xl:col-span-4 p-3 rounded-xl bg-[#FAF9F5] border border-black/8 space-y-1.5 text-xs tabular-nums">
                <div className="flex items-center justify-between">
                  <span className="font-bold text-[#141518]">
                    {selectedWell.plate} · Well {selectedWell.well}
                  </span>
                  <span className="px-2 py-0.5 rounded-full bg-white border border-black/10 text-[10px] font-bold">
                    {selectedWell.complexity.tier}
                  </span>
                </div>
                <div className="font-mono text-[11px] font-semibold text-[#0B6BCB] break-all">{selectedWell.construct_id}</div>
                <div className="grid grid-cols-2 gap-1 text-[11px] text-[#4B4F58]">
                  <span>CDS: {selectedWell.cds_bp} bp</span>
                  <span>Order: {selectedWell.order_fragment_bp} bp</span>
                  <span>GC%: {selectedWell.gc_pct}%</span>
                  <span>CAI: {selectedWell.cai_score ?? '-'}</span>
                </div>
                {selectedWell.complexity.flags?.length > 0 && (
                  <div className="text-[10.5px] text-[#A65209]">{selectedWell.complexity.flags.join(' · ')}</div>
                )}
              </div>
            )}
          </div>

          <div className="pt-3 border-t border-black/8 flex flex-wrap items-center gap-2 text-xs">
            <ShieldCheck className="w-4 h-4 text-[#0B7A56] shrink-0" />
            <input
              type="password"
              autoComplete="off"
              value={oauthToken}
              onChange={(e) => setOauthToken(e.target.value)}
              placeholder={lang === 'zh' ? '可选：输入您自己的 Twist/IDT OAuth Token（绝不落盘）' : 'Optional: your Twist/IDT OAuth token (never stored)'}
              className="flex-1 min-w-[220px] px-2.5 py-1.5 sc-input text-xs"
            />
            <button
              disabled={busy}
              onClick={() => void runVendorPrecheck(true)}
              className="px-2.5 py-1.5 rounded-lg border border-black/10 bg-white hover:bg-[#F1EFE9] font-semibold cursor-pointer transition"
            >
              {lang === 'zh' ? '生成 API Dry-Run 载荷' : 'API Dry-Run'}
            </button>
            <button
              disabled={busy || !oauthToken.trim()}
              onClick={() => void runVendorPrecheck(false)}
              className="px-3 py-1.5 rounded-lg bg-[#0B6BCB] hover:bg-[#0958A8] text-white font-semibold disabled:opacity-40 cursor-pointer transition"
            >
              {lang === 'zh' ? '直连官方 API 预检' : 'Live OAuth Pre-Check'}
            </button>
          </div>

          {vendorPreview && (
            <pre className="p-3 rounded-xl bg-[#161922] text-[#D8E6F8] text-[10.5px] max-h-40 overflow-auto">
              {JSON.stringify(vendorPreview, null, 2)}
            </pre>
          )}
        </div>
      )}
    </div>
  );
}
